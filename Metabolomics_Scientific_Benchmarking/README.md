# Metabolomics Scientific Benchmarking

Four projects use public experimental data to examine LC-MS quality, spectral annotation, carbon-13 labeling and computational interpretation. The repository contains executed analyses with documented incomplete stages. See the [final validation report](FINAL_VALIDATION_REPORT.md) before publication review.

| Project | Executed scope |
|---|---|
| [Untargeted LC-MS Metabolomics and Quality Control](LCMS_Metabolomics_Analysis/README.md) | faahKO raw XCMS analysis, chromatograms and comparison to deposited peaks. MTBLS2295 human urine positive-mode deposited-table QC. |
| [Metabolite Annotation and Metabolic Pathway Interpretation](Metabolite_Annotation_and_Pathways/README.md) | Experimental CASMI 2016 standard queries against other MassBank contributors. |
| [Stable-Isotope Tracing and Metabolic Pathway Analysis](Stable_Isotope_Tracing/README.md) | Carbon-13 glucose appearance in deposited isotopologue peak areas from two human cell-line studies. |
| [Metabolomics AI Benchmarking and Scientific Ground Truth](Metabolomics_AI_Benchmarks/README.md) | 58 tasks across 22 categories using experimental outputs and controlled scenarios. |

## Reproduction

Use Python 3.11 with the versions in `requirements.txt`, R 4.5.3 and limma 3.66.0. `environment.yml` specifies the intended combined Conda environment. The current runs used pre-existing local runtimes.

```sh
conda env create -f environment.yml
conda activate metabolomics-scientific-benchmarking
make download PYTHON=python
make sequential PYTHON=python RSCRIPT=Rscript
make audit PYTHON=python
```

For raw XCMS reproduction, create the environment specified in `LCMS_Metabolomics_Analysis/configuration/xcms-environment.yml` and set `XCMS_RSCRIPT` to its Rscript when running `make sequential`. Set `SPECTRA_PYTHON` to the Python from `Metabolite_Annotation_and_Pathways/configuration/spectra-environment.yml` to also run independent spectral and structure validation. Use `make figures` with the same overrides to regenerate analysis figures. `make setup` creates a local Python virtual environment when Python 3.11 is already installed. It requires a separate R installation with limma. The [input manifest](DATA_PROVENANCE.tsv) pins downloaded bytes. Raw inputs and partial transfers are ignored by Git.

See [analytical decisions](ANALYTICAL_DECISIONS.md), [limitations](LIMITATIONS.md) and [execution record](RUN_SUMMARY.md) for methodological and operational details.
