# Final scientific validation report

**Disposition.** The repository contains executed experimental analyses and a functioning benchmark harness. The validation covers the implemented scope. Human raw preprocessing, pathway enrichment with a nonempty selected list, isotope correction and independent benchmark expert review remain open.

| Project | Verified result | Scope constraint |
|---|---|---|
| Untargeted LC-MS Metabolomics and Quality Control | Twelve raw FAAH files with 1,278 scans each. Fresh XCMS found 4,253 peaks and produced 237 aligned, grouped features. Gap integration produced numeric areas for 598 missing entries. The filled and unfilled limma analyses each tested 164 features and found the same five at q < 0.05. The deposited-peak workflow tested 187 primary groups and found four at q < 0.05. The human positive-mode table provided 295 analyte rows and 22 pooled QC injections. | Mouse study uses a cropped archive and has unresolved chemical identities. Human QC starts at a deposited table. A raw human transfer timed out and the verified metadata did not support a clinical contrast. |
| Metabolite Annotation and Metabolic Pathway Interpretation | Of 391 CASMI standard queries, 346 returned a ranked candidate and 272 ranked the exact deposited key first. At modified cosine ≥ 0.80, 252 of 298 top calls matched the exact key. Forty queries were ambiguous under a 0.05 score window. Twenty-six queries retained a candidate at 0.80 after controlled exclusion of the true connectivity. | The MassBank retrieval panel is selective. Acquisition-level independence is only partially verifiable. Threshold results do not calibrate biological-sample FDR. |
| Stable-Isotope Tracing and Metabolic Pathway Analysis | Eighty samples across two studies, with complete MIDs for 42 of 200 and 559 of 560 sample-metabolite series. Seventy exact permutation tests were feasible and zero contrasts reached q < 0.05. | Areas were used as deposited. Missing channels limit HIEC-6 coverage. Inference assumes independent, exchangeable replicates within study and time. Flux remains unestimated. |
| Metabolomics AI Benchmarking and Scientific Ground Truth | 58 tasks in 22 categories. Replay returned 57 correct and one pending review. The deliberately incorrect baseline scored 1/58. | Repeated questions share artifacts. Evidence-based human review and external agent performance remain unmeasured. |

## Verification evidence

- The 12 downloaded source artifacts matched SHA-256 hashes in [DATA_PROVENANCE.tsv](DATA_PROVENANCE.tsv). The incomplete human mzML is outside the verified manifest.
- Independent implementations checked BH-adjusted p values for FAAH and isotope analyses and enumerated a known-answer test for isotope permutation p values.
- XCMS detected values remained unchanged by gap integration. Shape invariants and manuscript counts were checked against the emitted matrices and contrast tables.
- Isotope distributions with valid measurements closed to one. Deposited study IDs, sample factors and area columns reconciled. Samples group to four deposits per time and genotype.
- Spectral validation checked precursor tolerances, minimum matched fragments, unique query connectivities and threshold totals. RDKit reproduced 559 deposited structure keys. Independent matchms comparison agreed on all 346 plain cosines and on 345 modified cosines within 1e-8. The remaining modified cosine differed by 0.000272 and one fragment. Exclusion of known overlapping sources is documented. Independent evidence of every query acquisition's origin remains unavailable.
- The targeted pathway audit used testable isotope compounds as the background within each study and time point. Zero selected contrasts meant no informative enrichment test.
- The Git ignore audit passed for source data paths. Human sample-level area and enrichment tables are also excluded pending review of redistribution terms.
- The initial reproducibility run and audit completed with nine tests covering CDF scan boundaries, QC metrics and drift, spectral matching, isotope normalization and exact permutation, harness validation and scoring, independent recalculation of all 36 measured keys, and known-answer checks for 14 controlled scenarios.

See the individual project reports for figure links, implementation choices and source accessions. The repository has not been published.

## Targeted benchmark publication review

Measured prompts now reference upstream artifacts. Failure labels are evaluator-only. The [benchmark review](Metabolomics_AI_Benchmarks/REVIEW.md) records the remaining conceptual checks and provides five worked examples. Four task-local analytical baselines were run with explicit coverage. The free-text flux case requires expert adjudication after the evidence gate. No AI evaluation was performed.

The human raw mzML transfer remains incomplete. Human QC uses the deposited abundance table. The pathway coverage audit yielded no eligible discoveries for enrichment testing. The isotope export's correction status and tracer purity remain unverified. No correction was applied in this repository.
