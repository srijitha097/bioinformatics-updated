# DNA Methylation Analysis and Tumor Fraction Modeling

## Overview

This analysis asks how well CpG methylation separates lung adenocarcinoma from normal lung tissue and how much of that signal remains when tumor tissue contributes only a small fraction of a mixture. The classification results come from measured tissue profiles. The fraction estimates come from simulated molecular counts derived from those profiles.

[Download the standalone HTML report](reports/analysis.html) and open it locally to view the figures and tables together.

## Dataset

[Bjaanæs et al.](https://pubmed.ncbi.nlm.nih.gov/26601720/) deposited the Illumina HumanMethylation450 profiles in [GEO GSE66836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66836). The analysis used **164 lung adenocarcinoma and 19 normal lung samples**. The normal tissue came from patients with cancer.

The completed run used a local copy of the [GEO series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE66nnn/GSE66836/matrix/GSE66836_series_matrix.txt.gz). The [SHA-256 checksum](configs/checksum) identifies that archive. The remote file was unavailable for independent verification during the run.

## Data Processing and Quality Control

The acquisition script checked archive integrity, sample order, tissue labels, chip positions and matrix dimensions. The 456,946 input rows contained no missing values, and no two samples had identical profiles. Filtering to complete cg probes with a β standard deviation above 0.02 retained **379,893 CpG sites**.

Chip identity accounted for 71.7% of the variance in the second principal component. This association motivated caution when interpreting tissue differences. The processed matrix did not support raw intensity or detection p-value checks.

## Differential Methylation Analysis

For each CpG, the [limma model](scripts/dm.R) compared tumors with normal lung while adjusting for chip and recorded gender. The response was log₂((β + 0.0001) / (1 − β + 0.0001)). The analysis used [limma](https://doi.org/10.1093/nar/gkv007) with trend-dependent empirical Bayes moderation and Benjamini–Hochberg adjustment.

Sites required an adjusted p-value below 0.05 and an absolute difference in unadjusted group mean β of at least 0.10. Relative to normal lung, tumors had **29,639 hypermethylated** and **28,796 hypomethylated** CpGs. The [compact table](results/differential_methylation/leaders.csv) lists the 50 leading probes by p-value.

## Classification Models

Two folds held out all samples labeled female and male in turn. Each training fold independently filtered probes, imputed missing values with training medians and selected 32 CpGs. Ranking favored large absolute group differences and penalized variability, with greater weight on variation among normal samples. Neither the full-cohort differential analysis nor the principal components entered feature selection.

Both classifiers used balanced class weights. Logistic regression used standardized predictors and an L2 penalty with C = 0.1. The random forest used 300 trees and a minimum of two samples per leaf.

## Results in Lung Tissue

[Pooled held-out predictions](results/classification/predictions.csv) gave the following results at a probability cutoff of 0.5 for sensitivity and specificity.

| Model | AUROC | Sensitivity | Specificity |
|---|---:|---:|---:|
| Logistic regression | 0.984 | 95.1% | 94.7% |
| Random forest | 0.951 | 97.6% | 94.7% |

Both classifiers correctly classified 18 of 19 normal samples. The wide exact 95% interval for specificity (74.0–99.9%) reflects the small normal group. [Fold-specific metrics](results/classification/metrics.csv) also include a training-prevalence baseline.

## Low Tumor Fraction Simulation

The simulation sampled held-out tumor and normal tissue profiles with replacement and mixed their β values linearly. Nine tumor fractions from 0% to 20%, five nominal depths from 100 to 5,000 molecules, four count scenarios and two folds yielded **43,200 synthetic test mixtures** at 120 draws per combination.

Depth followed a gamma–Poisson distribution. The scenarios compared binomial sampling, beta-binomial overdispersion, loss of half the loci and increased overdispersion with higher measurement error. Repeated draws reuse the same tissue samples.

## Statistical Estimation

Training-set means defined the normal and tumor reference profiles. Bounded least squares projected observed proportions onto the line between these references. Binomial and beta-binomial estimators maximized the count likelihood across loci. Nominal 95% Wald intervals omitted uncertainty in the reference profiles.

For each depth and scenario within a fold, 600 development mixtures with zero tumor contribution supplied the 95th and 99th percentile thresholds. Each source normal was omitted from its reference mean but contributed to marker selection. Estimates above threshold counted as positive. Other estimates were inconclusive if the upper interval crossed the threshold. Specificity included inconclusive nulls as nonpositive, and sensitivity retained inconclusive cases in the denominator.

### Detection at low fractions

At a nominal depth of 1,000 molecules and beta-binomial correlation of 0.01, the beta-binomial estimator achieved **74.2% specificity against a 95% target**. It called 25.8% of held-out zero-fraction mixtures positive. At 1% tumor contribution, sensitivity was 40.8%, mean absolute error was 4.65 percentage points and the nominal 95% intervals covered the true fraction in 52.1% of draws.

The threshold calibrated on development normals allowed far more false positives than the intended 5% on held-out backgrounds. Sensitivity at that threshold therefore cannot establish a reliable detection limit at 95% specificity. The [pooled simulation results](results/simulation/pooled.csv) show how performance varied across conditions.

## Limitations

GEO metadata lacked a donor key to verify pairing. Grouping by recorded gender reduces the risk of separating matched samples, but the differential model treated arrays as independent. Cell composition, smoking, tumor purity and residual chip effects may influence the observed associations. Probe annotation was incomplete, and the analysis lacked a comprehensive screen for cross-reactive and SNP-associated probes.

The simulation measures the contribution of a tumor tissue profile. It does not measure malignant cell purity or circulating tumor DNA in plasma. No independent cohort or clinical specimens were used to validate detection.

## Repository Structure

- `src/` and `scripts/` contain data acquisition, modeling, differential analysis and report generation.
- `configs/` contains the simulation design and input checksum. [Sample metadata](data/processed/samples.csv) records the tissue assignments.
- `results/` contains quality control tables, leading CpGs, classifier outputs, simulation summaries, [estimation errors](results/tumor_fraction/errors.csv) and figures.
- `reports/` contains the standalone report. `tests/` and `logs/` contain the automated checks and saved execution records.

## Reproducibility

The [full run](logs/full) used Python 3.11.18, R 4.5.3, limma 3.66.0 and the [pinned Python packages](requirements.txt). The simulation seed was 813. **All 10 automated tests passed** in the [recorded test run](logs/tests). The combined Conda recipe has not been independently tested.

To reproduce the analysis in a fresh working copy, run from this directory with at least 5 GB of free disk space.

```sh
conda env create -f environment.yml
conda activate lung450
make all
```

The workflow downloads or verifies the matrix, runs a pilot and the full analysis, rebuilds the report and runs the tests. It regenerates the omitted matrices, complete site statistics and individual mixture estimates and replaces the saved outputs in that working copy.
