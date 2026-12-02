# Metabolomics AI Benchmarking and Scientific Ground Truth

The suite contains 58 tasks across 22 categories. Thirty-six tasks use experimental artifacts, 21 are fixed controlled scenarios, and one requires an evidence-backed interpretation. The [scientific review](REVIEW.md) includes five worked examples and documents how the keys and scoring rules were checked.

Inputs are in `configuration/tasks.jsonl`. Keep `configuration/keys.jsonl`, reviewer examples and answer-bearing output tables outside a closed-book evaluation package. Submit newline-delimited JSON with one `id` and `answer` per row. Fifty-seven tasks use exact, numerical-tolerance or set scoring. The remaining task uses an evidence gate to route responses to human review.

| Baseline | Correct / attempted | Method |
|---|---:|---|
| Fraction of molecules labeled | 4 / 14 | Average 1 minus the M+0 fraction across replicates |
| Pooled ion current | 1 / 14 | Pool areas across replicates before calculating atom enrichment |
| Any spectral hit | 0 / 5 | Count all queries with a candidate |
| Nominal p value | 0 / 1 | Apply a 0.05 threshold to the minimum raw p value |

These baselines calculate responses without reference keys. They abstain on tasks outside their scope. Reference-key replay returned 57 correct and one pending review. The constructed incorrect baseline returned one correct out of 58 submissions. Neither replay nor these analytical comparisons measures AI model performance.

```sh
make benchmark PYTHON=python
python Metabolomics_AI_Benchmarks/scripts/evaluate.py Metabolomics_AI_Benchmarks/results/fraction_labeled.jsonl
```

See [per-category scores](results/evaluation.json).
