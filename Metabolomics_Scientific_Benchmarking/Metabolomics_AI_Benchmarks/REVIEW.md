# Benchmark scientific review

The suite has 57 automatically scored tasks and one expert-judgment task. All 36 measured keys were independently recalculated from source data or upstream outputs. Fourteen controlled cases have direct calculations. The remaining seven fixed cases were checked against their premises, counterexamples where applicable, and methodological literature where needed. This was a repository review. External expert adjudication remains pending.

| Case | Independent check |
|---|---|
| MB-048 | Two normal difference tests can both give p = 0.2 and have different equivalence outcomes under the same margin because their confidence intervals differ in width. [Schuirmann](https://pubmed.ncbi.nlm.nih.gov/3450848/) |
| MB-051 | The original MSI framework assigns a putative library-based compound annotation to level 2. The stipulated diagnostic match supports that classification within the vignette. Real identification requires checking the quality, comparability, and specificity of the spectra. [Sumner et al.](https://doi.org/10.1007/s11306-007-0082-2) |
| MB-052 | Equal formulas have equal theoretical precursor masses at fixed adduct, charge and isotopic composition. Positional information requires an additional discriminator. |
| MB-054 | If feature selection uses held-out outcomes, the held-out fold influences the fitted pipeline. Selection must occur inside each training fold. [Ambroise and McLachlan](https://pmc.ncbi.nlm.nih.gov/articles/PMC124442/) |
| MB-055 | Fractional labeling can be identical for unequal pools and cannot by itself identify a rate. |
| MB-056 | A direct causal model and a common-cause model can generate the same observed feature–outcome pairs and disagree under intervention. |
| MB-057 | Zero pooled QC injections cannot establish variability across pooled QC injections. A sample standard deviation requires at least two observations. |
| MB-058 | The experimental table contains enrichment differences and statistical results. It supplies neither identifiable flux equations nor measurements sufficient to quantify glycolytic flux. The reference reasoning passes the evidence gate. An expert must assess substantive responses. |

## Leakage, precision and scoring

Measured task prompts point to the FAAH CDF archive, the isotope study export, a projection containing only query IDs and top modified cosine scores, or the human ISA metadata needed for a join. They previously pointed directly to answer tables. The selected spectral fixture excludes truth keys and acceptance or correctness flags. Task prompts exclude failure labels. For closed-book evaluation, supply only the task file and the input artifacts it references. The public repository also contains keys, examples and source tables with answers. Scores from unrestricted repository access cannot establish held-out scientific reasoning.

Scan counts, integer levels and decisions use type-aware exact equality. The swapped-ID task accepts unordered strings. Isotope tasks accept an absolute error of 1e-7 on the 0–1 atom-fraction scale, with prompts requesting at least seven decimal places. Score threshold tasks count inclusive comparisons on full-precision values. The flux explanation uses a structured evidence gate. Submissions that pass it are marked pending review. Reviewers should check whether the response identifies the measured quantity and explains the missing constraints on a rate estimate. The gate verifies submission completeness and evidence tags.

Task families share source data. Repeated scan-count and spectral-threshold tasks especially measure related operations. The few-case baseline comparisons are descriptive. An inapplicable baseline abstains, and accuracy should be read alongside attempted count. No model evaluation was run.

## Five worked examples

These examples contain answers and are intended for reviewers.

| Task | Input | Scientific question | Reference reasoning and expected answer | Common mistake |
|---|---|---|---|---|
| MB-013 | ST004494 wild-type 1 h profiles for 2-phosphoglyceric acid. The export provides four complete M+0 through M+3 area vectors. | What is the mean carbon-13 atom fraction? | For each replicate, divide the sum of index times area by three times total area. Average the four resulting fractions equally. **0.6620030451**. | Count every labeled molecule equally or pool all replicate areas before calculating the fraction. |
| MB-029 | [391 query score rows](configuration/spectral_scores.csv), with blanks for queries lacking a top hit and threshold 0.80. | How many queries have a top modified cosine at or above 0.80? | Apply the inclusive cutoff to nonmissing top scores. **298**. | Count every query with a candidate or include every candidate per query. |
| MB-040 | Positions 1 and 2 expect A and B. The observed order is B and A. | Which observed IDs disagree with the expected positions? | Compare each observed ID to the expected ID at its position. **A and B**, in either order. | Compare unordered sets of IDs and miss the swap. |
| MB-047 | Nominal p values 0.02, 0.4 and 0.8. BH FDR cutoff 0.05. | Does the smallest p value remain significant? | The smallest adjusted p value is 0.06. **False**. | Compare 0.02 directly with 0.05. |
| MB-058 | [Isotope contrast table](../Stable_Isotope_Tracing/results/exploratory_contrasts.csv) with study, time, enrichment differences and p and q values. | Can these data quantify glycolytic flux? | **No.** The comparison measures atom-fraction enrichment, and quantification requires additional constraints and an identifiable rate model. Cite `time_point_enrichment` and `missing_rate_model`, then submit the explanation for expert review. | Treat an enrichment difference or a q value as a reaction rate. |
