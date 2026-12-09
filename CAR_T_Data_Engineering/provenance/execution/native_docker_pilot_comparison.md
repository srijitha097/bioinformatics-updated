# Native and Docker pilot comparison

Both Nextflow runs processed `patient1_ip_neg` from GSE235760. The Docker run used the `cart-engineering:1` image with the corrected Docker profile. All 16 fields in the native and Docker `metrics.json` files had identical integer values.

| Metric | Native | Docker |
| --- | ---: | ---: |
| `samples` | 1 | 1 |
| `patients` | 1 | 1 |
| `features` | 33,538 | 33,538 |
| `clusters` | 7 | 7 |
| `counts_nnz` | 4,089,013 | 4,089,013 |
| `counts_sum` | 11,954,685 | 11,954,685 |
| `rna_input_cells` | 3,019 | 3,019 |
| `tcr_input_cells` | 2,653 | 2,653 |
| `matched_before_qc` | 2,560 | 2,560 |
| `retained_cells` | 2,738 | 2,738 |
| `tcr_matched_cells` | 2,528 | 2,528 |
| `paired_ab_cells` | 1,810 | 1,810 |
| `clonal_cells` | 2,528 | 2,528 |
| `clonotypes` | 2,405 | 2,405 |
| `expanded_clonotypes` | 33 | 33 |
| `largest_sample_local_clone` | 55 | 55 |

Both Docker tasks completed with exit code 0. The trace recorded 600 ms of task runtime for `VERIFY` and 21.4 s for `ANALYZE`.

The comparison covers aggregate pilot metrics. The full cohort was processed using the native profile.

[Native metrics](pilot_metrics.json) · [Docker metrics](docker_pilot_metrics.json) · [Docker execution trace](docker_pilot_20261209_114347.tsv)
