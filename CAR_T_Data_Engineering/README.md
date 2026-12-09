# CAR-T Single-Cell and TCR Data Engineering

Single-cell RNA sequencing profiles transcriptional variation in T cells. Sequencing the T-cell receptor (TCR) from the same cell enables analysis of clonal expansion alongside expression. This workflow integrates the two modalities from five patients with B-cell acute lymphoblastic leukemia who received CD19-directed CAR-T cells. The deposited libraries represent CAR-positive and CAR-negative T-cell fractions from the infusion product and the expansion peak.

The analysis uses 20 matched RNA–TCR sample pairs across 40 GEO accessions. Guerrero-Murillo M et al. reported the original study in *Cell Reports Medicine* 5(11), 101803 (2024). [GEO GSE235760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235760) · [Original publication](https://doi.org/10.1016/j.xcrm.2024.101803)

## Validated execution

| Metric | Native pilot | Native full cohort |
| --- | ---: | ---: |
| RNA–TCR sample pairs | 1 | 20 |
| Deposited RNA cells | 3,019 | 52,499 |
| RNA cells retained | 2,738 | 48,796 |
| Retained cells with a TCR barcode match | 2,528 | 38,316 |
| Retained cells with one productive TRA/TRB pair | 1,810 | 26,184 |
| Sample-local clonotypes | 2,405 | 32,259 |
| Clonotypes in at least two retained cells | 33 | 1,344 |
| Leiden clusters | 7 | 14 |

All nine pytest checks passed, including the independent pilot comparison, complete raw-count round trip, manifest verification, SQL reconciliation, and dashboard sample selection.

Across the full cohort, 92.9% of deposited RNA cells passed QC. Of the retained cells, 78.5% matched a TCR barcode. Before QC, 38,671 barcodes matched, representing 73.7% of deposited RNA cells and 96.3% of the 40,143 barcodes read from the filtered TCR contigs. The largest sample-local clonotype contained 165 retained cells.

All 20 sample rows were complete across the 10 metadata fields in the sample schema. All 48,796 retained cells had patient, visit, CAR fraction, both GEO accessions, and the depositor-derived T-cell annotation, mapped to `CL:0000084` in the 2026-11-13 Cell Ontology release. The 10,480 retained cells without a barcode match have null clonotype IDs.

The cohort preserves 33,538 expression features, 45,856,739 nonzero entries, and 121,359,783 deposited UMI counts among retained barcodes. Nextflow completed both tasks for each run. The cohort analysis task took 38.9 seconds in the saved trace. See [aggregate metrics](provenance/execution/cohort_metrics.json), [per-sample QC](provenance/execution/cohort_sample_qc.csv), and the [Nextflow trace](provenance/execution/cohort_trace.tsv).

The Docker profile processed the single-sample pilot (`patient1_ip_neg`). Both Nextflow tasks, `VERIFY` and `ANALYZE`, completed successfully. All 16 aggregate metrics matched the native pilot exactly. [Pilot comparison](provenance/execution/native_docker_pilot_comparison.md) · [Docker trace](provenance/execution/docker_pilot_20261209_114347.tsv)

### Figures

![Cohort UMAP colored by Leiden cluster and deposited CAR fraction](figures/cohort_umap.png)

**Figure 1.** UMAP of 48,796 retained cells from the full cohort. The left panel shows 14 Leiden partitions. The right panel shows the deposited CAR fractions.

![Deposited RNA, retained RNA, and retained cells with TCR by sample](figures/cohort_sample_qc.png)

**Figure 2.** Deposited RNA cells, cells retained after QC, and retained cells with a matched TCR barcode for each sample.

## Data architecture and repository structure

```text
GEO archive + GEO SOFT + Cell Ontology
  → SHA-256 verification and paired sample inventory
  → sample-wise sparse RNA QC and Scirpy barcode integration
  → cohort expression normalization, graph clustering and export
  → H5AD, Parquet, SQLite, provenance and figures
```

| Path | Function |
| --- | --- |
| `scripts/ingest.py` | Verifies input digests and extracted members, parses SOFT and resolves the Cell Ontology term. |
| `scripts/analyze.py` | Processes sparse RNA, integrates TCRs by sample, clusters cells and writes exports and lineage. |
| `config/analysis.json` | QC thresholds, normalization and clustering parameters. |
| `workflows/` | Nextflow DSL2 verification and analysis, local and Docker profiles, and task tracing. |
| `database/` | SQLite schema and example queries for sample coverage, clone sizes and cluster composition. |
| `dashboard/app.py` | Streamlit sample QC, UMAP, and clonotype views. |
| `tests/test_platform.py` | Metadata and integrity tests, real-data export validation, reproducibility and dashboard checks. |
| `containers/`, `environment.yml` | Linux Docker build specification and macOS Conda environment. |
| `provenance/`, `figures/` | Input checksums, execution manifests, compact metrics, validation evidence and cohort figures. |

## Installation and execution

Use the existing `cart-engineering` Conda environment and run commands from the project directory. For a fresh compatible macOS installation, run `conda env create -f environment.yml`. The validated software versions are in `provenance/`. The environment export records the macOS setup. The Dockerfile supplies a separate Linux build specification.

The workflow expects these files locally. It reads them in place.

| Location | Source |
| --- | --- |
| `data/raw/GSE235760_RAW.tar` and `data/raw/GSE235760/` | GEO supplementary archive and its extracted members |
| `data/raw/GSE235760_family.soft.gz` | GEO family SOFT |
| `data/reference/cl.obo` | Cell Ontology release 2026-11-13 |

The expected SHA-256 values are in `provenance/download_checksums.sha256`. Verification compares all 80 extracted members byte-for-byte by hash with the checked archive and validates the member inventory against the SOFT supplement names. Independently acquired inputs must match these exact versions. [GEO supplementary files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235760/suppl/) · [GEO SOFT](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235760/soft/) · [Cell Ontology release](https://github.com/obophenotype/cell-ontology/releases/tag/v2026-11-13)

```bash
conda activate cart-engineering
mkdir -p logs
export NXF_HOME="$PWD/logs/nxf-home" NXF_OFFLINE=true
nextflow -log logs/pilot.log -c workflows/nextflow.config run workflows/main.nf \
  -profile local --sample patient1_ip_neg --outdir "$PWD/results/pilot" \
  -with-trace logs/pilot_trace.txt -with-report logs/pilot_report.html \
  -with-timeline logs/pilot_timeline.html
nextflow -log logs/cohort.log -c workflows/nextflow.config run workflows/main.nf \
  -profile local --sample all --outdir "$PWD/results/full" \
  -with-trace logs/cohort_trace.txt -with-report logs/cohort_report.html \
  -with-timeline logs/cohort_timeline.html
```

Nextflow always verifies the inputs. With `-resume`, analysis can reuse its work directory when the verified inventory, analysis scripts, schema, configuration, and sample selection match. Use distinct output directories and log names when keeping multiple runs. Inspect the trace for task status and elapsed times, or open the HTML report and timeline. Native macOS Nextflow leaves peak RSS and VMEM blank.

To rerun the reproducibility test, repeat the pilot command with a fresh output directory `results/pilot_repeat`, separate log names, and without `-resume`.

```bash
CART_RESULTS="$PWD/results/full/outputs" \
  CART_PILOT_REPEAT="$PWD/results/pilot_repeat/outputs" python -m pytest -q
CART_RESULTS="$PWD/results/full/outputs" python -m streamlit run dashboard/app.py
sqlite3 -header -column results/full/outputs/metadata.sqlite < database/queries.sql
```

Streamlit rendering and sample selection passed AppTest. The live dashboard was also opened and exercised in a local browser.

The Docker profile uses the locally built `cart-engineering:1` image. Nextflow mounts the workflow inputs using its standard Docker configuration.

```bash
docker build -f containers/Dockerfile -t cart-engineering:1 .
nextflow -c workflows/nextflow.config run workflows/main.nf \
  -profile docker --root "$PWD" --sample patient1_ip_neg --outdir "$PWD/results/docker_pilot"
```

## Processing and interpretation

- **Identity and metadata.** Patient, visit, and CAR fraction are parsed from GEO titles. `IP` maps to infusion and `Peak` maps to peak. The cell identity is `sample_id:barcode`, with both GEO accessions recorded. CAR fraction is the deposited sample label.
- **Scanpy.** Retain barcodes with at least 200 detected genes and at most 20% mitochondrial counts. Preserve the deposited integer counts for retained cells. Use total-count normalization to 10,000, log1p, 2,000 highly variable genes, up to 30 PCs, a 15-neighbor graph, Leiden resolution 0.7, and UMAP. Cohort HVGs are selected with sample-aware ranking. The cohort graph uses approximate sparse nearest neighbors.
- **Annotation.** The GEO depositor’s broad T-cell annotation is mapped to active Cell Ontology term `CL:0000084` and attached to retained cells with the annotation method. Leiden partitions are exploratory. Fine-grained subtype inference and reference or marker validation were outside this run.
- **Scirpy.** Within each sample, match exact barcodes to the deposited high-confidence cell contigs. Index productive chains with an amino acid junction, run chain QC, and call exact nucleotide CDR3 clonotypes by receptor subtype using primary chains and both receptor arms where present. Clone IDs are comparable only within a sample. Expansion is at least two retained cells. Shannon diversity uses natural logarithms among clonotyped cells. Exact barcode matches can lack a clonotype.

## Scientific and technical limitations

- GEO documents upstream Cell Ranger v3.1.0 and hg38. This workflow starts from deposited Cell Ranger count matrices and filtered contig annotations. Local Cell Ranger alignment, FASTQ processing, doublet/ambient RNA correction, batch correction, cross-sample clone tracking, and clinical outcome or AI model validation were outside the executed workflow. Patient-level splits would be needed for downstream predictive evaluation. Scirpy reports the deposited `Multi` locus as nonstandard, and AnnData labels its Awkward AIRR encoding experimental.

## Output contracts

| Output under `results/<run>/outputs/` | Contents |
| --- | --- |
| `expression.h5ad` | Sparse float32 log-normalized `X`, integer CSR `layers["counts"]`, gene annotations, sample and cell metadata, PCA, graph and UMAP |
| `cells.parquet`, `features.parquet` | Cell features, QC, PC and UMAP coordinates, and Ensembl-indexed feature metadata |
| `samples.parquet`, `clonotypes.parquet` | Harmonized samples and sample-local clone sizes |
| `airr/*.h5ad` | Sample-scoped matched contigs, chain QC and clone IDs |
| `metadata.sqlite` | Ontology, sample, clonotype and cell tables with checked keys and constraints. Example queries are in `database/queries.sql`. |
| `verified_inputs.json`, `manifest.json` | Accessions, versioned ontology, input and output hashes, parameter and software versions, and processing lineage |
| `sample_qc.csv`, `metrics.json`, `umap.png`, `sample_qc.png` | Sample-level QC and aggregate execution results |

## Testing and validation

The pilot was executed twice in independent Nextflow runs. Summary metrics and per-cell outputs agreed within the numerical tolerance used by pytest. All nine tests passed against the full cohort. They checked the input and artifact manifests, element-wise equality of exported integer counts with the deposited matrices, AIRR and Parquet agreement, SQLite integrity and foreign keys, and dashboard rendering and sample selection. The saved manifest records 83 input digests and 31 output digests. [Validation record](provenance/execution/validation.txt) · [Cohort manifest](provenance/execution/cohort_manifest.json)

The publication package contains code, input checksums and aggregate execution evidence. Cell-level data, contig sequences, large outputs, workflow work directories and credentials stay local. Rebuild datasets from the source deposit using the commands above.

## References

- Public data and study. [NCBI GEO GSE235760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235760) · [Study publication, PMID 39471818](https://pubmed.ncbi.nlm.nih.gov/39471818/)
- Expression and immune receptor processing. [Scanpy](https://doi.org/10.1186/s13059-017-1382-0) · [Scirpy](https://doi.org/10.1093/bioinformatics/btaa611) · [AnnData](https://anndata.readthedocs.io/) · [Cell Ontology](https://obofoundry.org/ontology/cl.html)
- Automation and data delivery. [Nextflow](https://doi.org/10.1038/nbt.3820) · [Apache Parquet](https://parquet.apache.org/) · [SQLite](https://sqlite.org/) · [Streamlit](https://docs.streamlit.io/) · [pytest](https://docs.pytest.org/)
