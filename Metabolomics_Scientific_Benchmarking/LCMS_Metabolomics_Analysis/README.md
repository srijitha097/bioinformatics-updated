# Untargeted LC-MS Metabolomics and Quality Control

## FAAH knockout mouse smoke study

Bioconductor faahKO 1.52.0 contains positive-ion centroided NetCDF data from spinal cords of six knockout and six wild-type mice. The deposited data cover m/z 200–600 and approximately 2,500–4,500 s. Each file contains 1,278 scans. Reconstructed total ion and base peak traces reflect the retained centroids. The CDF scan offsets identify the correct retained centroid slices. [Bioconductor dataset](https://bioconductor.org/packages/faahKO)

The archive contains 4,776 previously detected XCMS peaks. Fixed windows around intensity-ranked seeds produced 438 groups with detections in at least four samples. In the primary group window, 187 groups had detections in at least four samples per genotype and 90 were complete across both groups. Genotype-only limma with median scaling found four features at BH q < 0.05. Estimated log2 effects ranged from 2.27 to 3.95. Narrower retention-time windows gave two hits among 118 tested groups. The complete-case median-scaled variants yielded two and zero hits under primary and narrow windows. The features have unresolved chemical identities. The data support exploratory genotype-related signals within the supplied acquisition window.

[Raw chromatograms](figures/faahko_chromatograms.pdf) and [PCA, volcano, heatmap and scaling figures](figures/faahko_exploratory.pdf) accompany the CSVs in `results/`.

## Independent preprocessing of the FAAH raw files

A two-file centWave smoke run detected 899 peaks. XCMS 4.4.0 detected 4,253 peaks across all 12 cropped files. Obiwarp retention-time alignment and label-blind peak-density grouping yielded 237 features. Gap integration filled 598 missing area entries, with detected and filled matrices available separately. Genotype-only limma with normalization estimated from complete detected features tested 164 features in each matrix. Both matrices gave five BH q < 0.05 features. Raw processing and deposited peak grouping use different feature definitions.

[Alignment figure](figures/xcms_retention_alignment.pdf) · [XCMS environment specification](configuration/xcms-environment.yml)

## Human urine QC in MTBLS2295

The analyzed positive-mode HILIC ISA assay contains 113 injections with 87 experimental samples, 22 pooled study QCs, two pooled laboratory reference injections, one blank, and one internal-standard mixture. The assay identifiers matched the 113 abundance columns and indexed mzML names. These files represent the deposited positive-mode assay only. [MetaboLights study](https://www.ebi.ac.uk/metabolights/MTBLS2295)

Across 295 deposited rows, median pooled-QC CV was 6.93% before scaling and 3.71% after probabilistic quotient normalization. The PQN comparison uses the same pooled QCs to build the reference and measure variability. In paired held-out interior QCs, the median CV was 7.07% before and 7.72% after local log-linear drift adjustment. This comparison did not support applying that drift method. A total of 291 rows passed the detection-and-CV screen and 269 passed the fivefold single-blank rule. Five rows had an undefined blank ratio. The single blank supports a descriptive screen only. [QC figure](figures/MTBLS2295_positive_qc.pdf)

The human assay lacks a verified clinical contrast for differential testing. Internal-standard normalization and batch correction were unexecuted. The human raw mzML transfer was incomplete. Human analysis begins at the deposit abundance table.

Run `make peaks human PYTHON=python RSCRIPT=Rscript` after `make download`. Use `make xcms RSCRIPT=/path/to/xcms/bin/Rscript` for independent mouse raw preprocessing after the deposited workflow builds the genotype table.
