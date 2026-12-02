# Stable-Isotope Tracing and Metabolic Pathway Analysis

Two negative-mode HILIC Orbitrap experiments exposed HIEC-6 cells (ST004492, AN007534) and HT29 CL.16E cells (ST004494, AN007536) to uniformly labeled carbon-13 glucose. Each study deposited 40 samples, four per genotype at 1, 2, 4, 8 and 24 hours. The two public metadata endpoints and peak-area sample identifiers agree. Export records document raw filenames. Independence of culture replicates and raw-file availability were not independently verified. [ST004492](https://www.metabolomicsworkbench.org/rest/study/study_id/ST004492/mwtab) · [ST004494](https://www.metabolomicsworkbench.org/rest/study/study_id/ST004494/mwtab)

Complete sample-metabolite series were divided by the sum of the deposited isotopologue peak areas. Fractional labeling is one minus the M+0 fraction. Carbon enrichment is the isotopologue fraction weighted by labeled carbons divided by the formula carbon count. ST004492 yielded 42 complete distributions among 200 sample-metabolite series across five metabolites. ST004494 yielded 559 among 560 series across 14 metabolites.

Exploratory exact permutations compared knockout and wild-type carbon enrichment within study and time, requiring all four values in each group. Seventy of 95 possible contrasts met that requirement. No contrast reached BH q < 0.05 across the 70 tests. The largest observed difference was +0.719 for fructose-1,6-bisphosphate at one hour in ST004494, with q = 0.0625. Independence and exchangeability of the deposited samples are assumptions. The project also reports replicate SD and separate sensitivity estimates for zero-filling, omitting the highest isotopologue, and simulated 5% log-scale measurement noise.

[HIEC-6 figure](figures/ST004492_enrichment.pdf) · [HT29 figure](figures/ST004494_enrichment.pdf) · [Contrast table](results/exploratory_contrasts.csv)

Correction status and tracer purity were insufficiently documented for a new natural abundance or purity correction. The outputs use deposited areas. Glycolysis and pentose phosphate intermediates are represented. TCA-cycle coverage and quantitative flux estimation were unavailable.

Run `make isotope PYTHON=python` after `make download`.
