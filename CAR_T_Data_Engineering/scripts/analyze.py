"""Build sparse expression, sample-local clonotypes and QC exports."""
import argparse
import gzip
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import sqlite3
import tempfile
from datetime import datetime, timezone

# Keep caches writable on managed hosts and bound worker pools on laptops.
os.environ.setdefault("NUMBA_CACHE_DIR", str(Path(tempfile.gettempdir()) / "cart-numba"))
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "cart-matplotlib"))
os.environ.setdefault("MPLBACKEND", "Agg")
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(variable, "4")

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scirpy as ir
from pynndescent import PyNNDescentTransformer
from scipy import sparse
from scipy.io import mmread
from scipy.special import entr
from threadpoolctl import threadpool_limits

from ingest import SUFFIXES, TCR_SUFFIX, sha256

SAMPLE_FIELDS = ["sample_id", "patient_id", "timepoint", "car_status", "rna_gsm", "tcr_gsm",
                 "rna_title", "tcr_title", "cell_type_source", "cell_ontology_id"]
CELL_FIELDS = ["cell_id", "sample_id", "barcode", "leiden", "total_counts", "n_genes_by_counts",
               "pct_counts_mt", "tcr_matched", "chain_pairing", "clone_id"]
TCR_FIELDS = ["receptor_type", "receptor_subtype", "chain_pairing", "clone_id"]


def read_rna(root, sample):
    features = pd.read_csv(root / sample[SUFFIXES[1]], sep="\t", header=None, dtype=str,
                           names=["feature_id", "gene_symbol", "feature_type"])
    barcodes = pd.read_csv(root / sample[SUFFIXES[2]], sep="\t", header=None, dtype=str)[0]
    with gzip.open(root / sample[SUFFIXES[0]], "rb") as stream, threadpool_limits(limits=4):
        matrix = mmread(stream).T.tocsr()
    if matrix.shape != (len(barcodes), len(features)) or not barcodes.is_unique:
        raise ValueError(f"Unexpected matrix dimensions or barcodes in {sample['sample_id']}")
    if (features.isna().any().any() or barcodes.isna().any()
            or not np.issubdtype(matrix.dtype, np.integer)
            or np.any(matrix.data < 0) or np.any(matrix.data > np.iinfo(np.int32).max)):
        raise ValueError(f"Invalid feature, barcode or count values in {sample['sample_id']}")
    matrix.eliminate_zeros()
    genes = features["feature_type"].eq("Gene Expression").to_numpy()
    var = features.loc[genes].set_index("feature_id", verify_integrity=True)
    obs = pd.DataFrame({"barcode": barcodes.to_numpy()},
                       index=pd.Index(sample["sample_id"] + ":" + barcodes, name="cell_id"))
    for key in SAMPLE_FIELDS:
        obs[key] = sample[key]
    return ad.AnnData(matrix[:, genes].astype(np.int32), obs=obs, var=var)


def attach_tcr(rna, tcr, sample_id, airr_dir):
    matched = rna.obs_names.intersection(tcr.obs_names)
    rna.obs["tcr_matched"] = rna.obs_names.isin(matched)
    for column in TCR_FIELDS:
        rna.obs[column] = pd.Series(index=rna.obs_names, dtype="object")
    if matched.empty:
        return
    airr = tcr[matched].copy()
    ir.pp.index_chains(airr)
    ir.tl.chain_qc(airr)
    if airr.obs["receptor_type"].eq("TCR").any():
        ir.tl.define_clonotypes(airr, receptor_arms="all", dual_ir="primary_only",
                               within_group="receptor_subtype", n_jobs=1)
    else:
        airr.obs["clone_id"] = None
    for column in TCR_FIELDS:
        rna.obs[column] = airr.obs[column].astype("object").reindex(rna.obs_names)
    airr.write_h5ad(airr_dir / f"{sample_id}.h5ad", compression="gzip")


def process_sample(root, sample, cfg, airr_dir):
    rna = read_rna(root, sample)
    tcr = ir.io.read_10x_vdj(root / sample[TCR_SUFFIX])
    sample_id = sample["sample_id"]
    tcr.obs_names = sample_id + ":" + tcr.obs_names
    rna.var["mt"] = rna.var["gene_symbol"].str.startswith("MT-")
    sc.pp.calculate_qc_metrics(rna, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    keep = ((rna.obs.n_genes_by_counts >= cfg["min_genes"])
            & (rna.obs.pct_counts_mt <= cfg["max_mito_pct"]))
    metrics = {"sample_id": sample_id, "rna_input_cells": rna.n_obs, "tcr_input_cells": tcr.n_obs,
               "matched_before_qc": int(rna.obs_names.isin(tcr.obs_names).sum()),
               "retained_cells": int(keep.sum())}
    rna = rna[keep].copy()
    # Gene-level QC summaries are sample-specific, so keep only shared feature annotations.
    rna.var = rna.var[["gene_symbol", "feature_type", "mt"]].copy()
    attach_tcr(rna, tcr, sample_id, airr_dir)
    return rna, metrics


class CSRNeighbors(PyNNDescentTransformer):
    """Provide fixed-width, distance-ordered CSR rows for Scanpy and UMAP."""

    def fit_transform(self, X, y=None, **fit_params):
        self.fit(X, compress_index=False)
        indices, distances = self.index_.neighbor_graph
        n_obs = X.shape[0]
        width = self.n_neighbors
        row_ids = np.arange(n_obs, dtype=indices.dtype)[:, None]
        # Keep the explicit self edge first and exclude it from the other neighbors.
        ranking = np.where(indices == row_ids, np.inf, distances)
        order = np.argsort(ranking, axis=1, kind="stable")[:, :width - 1]
        indices = np.concatenate((row_ids, np.take_along_axis(indices, order, axis=1)), axis=1)
        distances = np.concatenate((np.zeros((n_obs, 1), dtype=distances.dtype),
                                    np.take_along_axis(distances, order, axis=1)), axis=1)
        if np.any(indices < 0) or not np.isfinite(distances).all():
            raise ValueError("Approximate neighbor search returned invalid edges")
        return sparse.csr_matrix(
            (distances.ravel(), indices.ravel(), np.arange(0, (n_obs + 1) * width, width)),
            shape=(n_obs, n_obs),
        )


def cluster(rna, cfg):
    if rna.n_obs < 4 or rna.n_vars < 3:
        raise ValueError("Too few retained cells or features for PCA and graph clustering")
    seed = cfg["random_seed"]
    rna.layers["counts"] = rna.X.copy()
    rna.X = rna.X.astype(np.float32)
    sc.pp.normalize_total(rna, target_sum=cfg["normalization_target"])
    sc.pp.log1p(rna)
    batch = "sample_id" if rna.obs["sample_id"].nunique() > 1 else None
    sc.pp.highly_variable_genes(rna, n_top_genes=cfg["hvg_count"], flavor="seurat", batch_key=batch)
    n_pcs = min(cfg["n_pcs"], rna.n_obs - 1, int(rna.var.highly_variable.sum()) - 1)
    sc.tl.pca(rna, n_comps=n_pcs, mask_var="highly_variable", svd_solver="arpack", random_state=seed)
    n_neighbors = min(cfg["n_neighbors"], rna.n_obs - 1)
    transformer = None
    if rna.n_obs >= 8192:
        transformer = CSRNeighbors(n_neighbors=n_neighbors, random_state=seed, n_jobs=4,
                                   n_trees=min(64, 5 + round(np.sqrt(rna.n_obs) / 20)),
                                   n_iters=max(5, round(np.log2(rna.n_obs))))
    sc.pp.neighbors(rna, n_neighbors=n_neighbors, random_state=seed, transformer=transformer)
    sc.tl.leiden(rna, resolution=cfg["leiden_resolution"], random_state=seed,
                 flavor="igraph", directed=False, n_iterations=2)
    sc.tl.umap(rna, random_state=seed)


def sample_metrics(summary, cells, clones):
    for item in summary:
        sid = item["sample_id"]
        subset = cells[cells.sample_id == sid]
        sizes = clones.loc[clones.sample_id == sid, "cell_count"]
        item.update(
            tcr_matched_cells=int(subset.tcr_matched.sum()),
            paired_ab_cells=int((subset.receptor_subtype.eq("TRA+TRB") &
                                 subset.chain_pairing.eq("single pair")).sum()),
            clonal_cells=int(sizes.sum()),
            clonotypes=len(sizes),
            expanded_clonotypes=int(sizes.ge(2).sum()),
            largest_clone=int(sizes.max()) if len(sizes) else 0,
            shannon_nats=float(entr(sizes / sizes.sum()).sum()) if len(sizes) else None,
            median_genes=float(subset.n_genes_by_counts.median()) if len(subset) else None,
            median_mito_pct=float(subset.pct_counts_mt.median()) if len(subset) else None,
        )
    return pd.DataFrame(summary)


def write_sqlite(path, schema, term, samples, cells, clones):
    with sqlite3.connect(path) as db:
        db.executescript(schema.read_text())
        db.execute("INSERT INTO ontology VALUES (?, ?, ?, ?)",
                   (term["id"], term["label"], term["version"], term["iri"]))
        for table, frame in (("sample", samples), ("clonotype", clones), ("cell", cells[CELL_FIELDS])):
            columns = ", ".join(frame.columns)
            placeholders = ", ".join("?" for _ in frame.columns)
            db.executemany(f"INSERT INTO {table} ({columns}) VALUES ({placeholders})",
                           frame.astype(object).where(frame.notna(), None).itertuples(index=False, name=None))
        if db.execute("PRAGMA integrity_check").fetchone() != ("ok",) or db.execute(
                "PRAGMA foreign_key_check").fetchone():
            raise ValueError("SQLite integrity checks failed")


def figures(rna, qc, directory):
    figure, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    sc.pl.umap(rna, color="leiden", ax=axes[0], show=False, title="Leiden clusters", size=5)
    sc.pl.umap(rna, color="car_status", ax=axes[1], show=False, title="Deposited CAR fraction", size=5)
    figure.savefig(directory / "umap.png", dpi=160)
    plt.close(figure)
    figure, ax = plt.subplots(figsize=(9, max(3, len(qc) * 0.31)), layout="constrained")
    ax.barh(qc.sample_id, qc.rna_input_cells, label="Deposited RNA", color="#c6d4e1")
    ax.barh(qc.sample_id, qc.retained_cells, label="RNA after QC", color="#3982b5")
    ax.barh(qc.sample_id, qc.tcr_matched_cells, label="Retained RNA with TCR", color="#006661")
    ax.invert_yaxis()
    ax.set_xlabel("Cells")
    ax.legend()
    figure.savefig(directory / "sample_qc.png", dpi=160)
    plt.close(figure)


def run(root, verified_path, config_path, sample_id, out):
    verified = json.loads(verified_path.read_text())
    cfg = json.loads(config_path.read_text())
    samples = [sample for sample in verified["samples"] if sample_id in ("all", sample["sample_id"])]
    if not samples:
        raise ValueError(f"Unknown sample {sample_id}")
    term = verified["ontology"]
    (out / "airr").mkdir()
    parts, summary = [], []
    for sample in samples:
        print(f"Processing {sample['sample_id']}", flush=True)
        rna, metrics = process_sample(root, sample, cfg, out / "airr")
        if parts:
            reference = parts[0].var
            if not reference.index.difference(rna.var_names).empty or rna.n_vars != len(reference):
                raise ValueError(f"Feature ID set differs for {sample['sample_id']}")
            if not rna.var_names.equals(reference.index):
                rna = rna[:, reference.index].copy()
            if not rna.var.equals(reference):
                raise ValueError(f"Feature annotations differ for {sample['sample_id']}")
        parts.append(rna)
        summary.append(metrics)
    rna = ad.concat(parts, merge="same") if len(parts) > 1 else parts[0]
    del parts
    cluster(rna, cfg)
    rna.obs["cell_type"] = term["label"]
    rna.obs["cell_type_annotation_method"] = "GEO depositor label, ontology mapped"
    rna.uns["source_accession"] = verified["accession"]
    rna.uns["processing_config"] = cfg
    rna.uns["cell_ontology"] = term
    cells = rna.obs.reset_index()
    cells[["umap_1", "umap_2"]] = rna.obsm["X_umap"]
    for index, values in enumerate(rna.obsm["X_pca"].T, start=1):
        cells[f"pc_{index}"] = values
    clones = cells.dropna(subset=["clone_id"]).groupby(
        ["sample_id", "clone_id"], observed=True).size().rename("cell_count").reset_index()
    samples_df = pd.DataFrame(samples)[SAMPLE_FIELDS]
    qc = sample_metrics(summary, cells, clones)
    metrics = {"samples": len(qc), "patients": int(samples_df.patient_id.nunique()),
               "features": rna.n_vars, "clusters": int(cells.leiden.nunique()),
               "counts_nnz": rna.layers["counts"].nnz,
               "counts_sum": int(rna.layers["counts"].sum())}
    for key in ("rna_input_cells", "tcr_input_cells", "matched_before_qc", "retained_cells",
                "tcr_matched_cells", "paired_ab_cells", "clonal_cells", "clonotypes", "expanded_clonotypes"):
        metrics[key] = int(qc[key].sum())
    metrics["largest_sample_local_clone"] = int(qc.largest_clone.max())
    for name, frame in (("cells", cells), ("samples", samples_df), ("clonotypes", clones),
                        ("features", rna.var.reset_index())):
        frame.to_parquet(out / f"{name}.parquet", index=False)
    qc.to_csv(out / "sample_qc.csv", index=False)
    rna.write_h5ad(out / "expression.h5ad", compression="gzip")
    write_sqlite(out / "metadata.sqlite", root / "database/schema.sql", term, samples_df, cells, clones)
    figures(rna, qc, out)
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    shutil.copyfile(verified_path, out / "verified_inputs.json")
    code_paths = ["scripts/ingest.py", "scripts/analyze.py", "database/schema.sql",
                  "workflows/main.nf", "workflows/nextflow.config"]
    packages = ("scanpy", "scirpy", "anndata", "pandas", "scipy", "numpy", "pyarrow", "igraph")
    manifest = {
        "schema_version": 1, "completed_utc": datetime.now(timezone.utc).isoformat(),
        "source": verified["source"], "ontology": term, "selected_samples": list(samples_df.sample_id),
        "config": cfg, "python": platform.python_version(), "platform": platform.platform(),
        "packages": {name: importlib.metadata.version(name) for name in packages},
        "code_sha256": {name: sha256(root / name) for name in code_paths if (root / name).is_file()},
        "artifacts_sha256": {str(path.relative_to(out)): sha256(path)
                             for path in sorted(out.rglob("*")) if path.is_file()},
        "lineage": [
            {"stage": "verify", "input": "GEO archive, GEO SOFT, extracted files, Cell Ontology",
             "output": "verified_inputs.json"},
            {"stage": "qc", "input": "deposited count matrix and verified GEO sample pairs",
             "output": "retained integer counts and sample_qc.csv"},
            {"stage": "integrate", "input": "retained RNA cells and deposited contigs by sample",
             "output": "airr/*.h5ad and sample-local clonotypes"},
            {"stage": "cluster and export", "input": "QC-filtered counts, annotations and clonotypes",
             "output": "expression.h5ad, Parquet, SQLite, metrics and figures"},
        ],
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(metrics, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--verified", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--sample", default="all")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        parser.error(f"Output already exists: {args.output}")
    with tempfile.TemporaryDirectory(dir=args.output.parent, prefix=".cart-") as temporary:
        staging = Path(temporary) / "outputs"
        staging.mkdir()
        run(args.root, args.verified, args.config, args.sample, staging)
        staging.rename(args.output)
