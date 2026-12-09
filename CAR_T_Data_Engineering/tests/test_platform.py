"""Unit checks and opt-in validation against generated real-data artifacts."""
import json
import os
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from analyze import read_rna
from ingest import SUFFIXES, TCR_SUFFIX, parse_samples, sha256, verify

RESULTS = os.environ.get("CART_RESULTS")
REPEAT = os.environ.get("CART_PILOT_REPEAT")


def pair_lines():
    for gsm, title, suffixes in (
        ("GSM1", "Patient1,IP,neg", SUFFIXES),
        ("GSM2", "Patient1,IP,neg_TCR", (TCR_SUFFIX,)),
    ):
        yield f"^SAMPLE = {gsm}"
        yield f"!Sample_title = {title}"
        yield "!Sample_characteristics_ch1 = cell type: T cell"
        for i, suffix in enumerate(suffixes, 1):
            yield f"!Sample_supplementary_file_{i} = ftp://geo/{gsm}_sample_{suffix}"


def test_metadata_pairing_is_order_independent():
    lines = list(pair_lines())
    assert parse_samples(lines) == parse_samples(lines[6:] + lines[:6])
    assert parse_samples(lines)[0]["rna_gsm"] == "GSM1"
    assert parse_samples(lines)[0]["tcr_gsm"] == "GSM2"


def test_missing_modality_rejected():
    with pytest.raises(ValueError, match="incomplete"):
        parse_samples(list(pair_lines())[:6])


def test_duplicate_accession_rejected():
    with pytest.raises(ValueError, match="Duplicate GEO accession"):
        parse_samples([*pair_lines(), *pair_lines()])


def test_invalid_checksum_rejected(tmp_path):
    (tmp_path / "data/raw").mkdir(parents=True)
    (tmp_path / "data/raw/GSE235760_RAW.tar").write_bytes(b"changed")
    (tmp_path / "provenance").mkdir()
    (tmp_path / "provenance/download_checksums.sha256").write_text(
        "0" * 64 + "  data/raw/GSE235760_RAW.tar\n"
    )
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        verify(tmp_path)


@pytest.fixture(scope="module")
def run():
    if not RESULTS:
        pytest.skip("Set CART_RESULTS to validate real-data exports")
    return Path(RESULTS)


@pytest.fixture(scope="module")
def expression(run):
    import anndata
    data = anndata.read_h5ad(run / "expression.h5ad", backed="r")
    try:
        yield data
    finally:
        data.file.close()


def test_manifest_hashes_and_inventory(run):
    manifest = json.loads((run / "manifest.json").read_text())
    verified = json.loads((run / "verified_inputs.json").read_text())
    assert verified == verify(ROOT)
    assert len(verified["inputs_sha256"]) == 4 * len(verified["samples"]) + 3
    for name, expected in manifest["artifacts_sha256"].items():
        assert sha256(run / name) == expected, name


def test_counts_roundtrip_for_each_sample(run, expression):
    config = json.loads((run / "manifest.json").read_text())["config"]
    inputs = json.loads((run / "verified_inputs.json").read_text())["samples"]
    counts = expression.layers["counts"]
    assert sparse.isspmatrix_csr(counts)
    assert np.issubdtype(counts.dtype, np.integer)
    assert sparse.issparse(expression.X[:5, :])
    assert (counts.data > 0).all()
    observed_samples = set(expression.obs.sample_id)
    for sample in inputs:
        sid = sample["sample_id"]
        if sid not in observed_samples:
            continue
        mask = expression.obs.sample_id.eq(sid).to_numpy()
        deposited = read_rna(ROOT, sample)
        source = deposited[expression.obs_names[mask], expression.var_names].X
        assert (source != counts[mask]).nnz == 0, sid
        assert (expression.obs.loc[mask, "n_genes_by_counts"] >= config["min_genes"]).all()
        assert (expression.obs.loc[mask, "pct_counts_mt"] <= config["max_mito_pct"]).all()
    metrics = json.loads((run / "metrics.json").read_text())
    assert counts.nnz == metrics["counts_nnz"]
    assert counts.sum() == metrics["counts_sum"]


def test_parquet_airr_sqlite_and_queries(run, expression):
    import anndata

    cells = pd.read_parquet(run / "cells.parquet")
    clones = pd.read_parquet(run / "clonotypes.parquet")
    samples = pd.read_parquet(run / "samples.parquet")
    qc = pd.read_csv(run / "sample_qc.csv").set_index("sample_id")
    assert expression.obs_names.equals(pd.Index(cells.cell_id))
    np.testing.assert_allclose(expression.obsm["X_umap"], cells[["umap_1", "umap_2"]])
    assert set(cells.cell_ontology_id) == {"CL:0000084"}
    assert set(samples.sample_id) == set(qc.index)
    actual_sizes = cells.dropna(subset=["clone_id"]).groupby(
        ["sample_id", "clone_id"], observed=True).size()
    pd.testing.assert_series_equal(actual_sizes, clones.set_index(["sample_id", "clone_id"]).cell_count,
                                   check_names=False, check_index_type=False)
    for sid, group in cells.groupby("sample_id", observed=True):
        matched = group[group.tcr_matched].set_index("cell_id")
        if len(matched):
            airr = anndata.read_h5ad(run / "airr" / f"{sid}.h5ad")
            assert set(airr.obs_names) == set(matched.index)
            assert set(airr.obsm) >= {"airr", "chain_indices"}
            pd.testing.assert_series_equal(airr.obs.clone_id.reindex(matched.index),
                                           matched.clone_id, check_dtype=False, check_categorical=False)
    with sqlite3.connect(run / "metadata.sqlite") as db:
        assert db.execute("PRAGMA integrity_check").fetchone() == ("ok",)
        assert db.execute("PRAGMA foreign_key_check").fetchall() == []
        for i, query in enumerate((ROOT / "database/queries.sql").read_text().split(";")):
            if "SELECT" not in query:
                continue
            records = db.execute(query).fetchall()
            if i == 0:
                for sid, _, _, kept, matched, clonal in records:
                    assert (kept, matched, clonal) == tuple(
                        qc.loc[sid, ["retained_cells", "tcr_matched_cells", "clonal_cells"]])
            elif i == 1:
                assert len(records) == min(20, len(clones))
            else:
                assert sum(record[-1] for record in records) == len(cells)


def test_pilot_reproducibility():
    if not REPEAT:
        pytest.skip("Set CART_PILOT_REPEAT to compare two independent pilot runs")
    pilot = ROOT / "results/pilot/outputs"
    repeat = Path(REPEAT)
    assert json.loads((pilot / "metrics.json").read_text()) == json.loads((repeat / "metrics.json").read_text())
    a = pd.read_parquet(pilot / "cells.parquet")
    b = pd.read_parquet(repeat / "cells.parquet")
    pd.testing.assert_frame_equal(a, b, rtol=1e-6, atol=1e-6)


def test_dashboard_renders(run, monkeypatch):
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("CART_RESULTS", str(run))
    app = AppTest.from_file(ROOT / "dashboard/app.py", default_timeout=45).run()
    assert not app.exception
    assert len(app.metric) == 4
    sample = app.selectbox[0].options[1]
    app.selectbox[0].select(sample).run()
    assert not app.exception
    expected = pd.read_csv(run / "sample_qc.csv").set_index("sample_id").loc[sample, "retained_cells"]
    assert app.metric[1].value == f"{expected:,}"
