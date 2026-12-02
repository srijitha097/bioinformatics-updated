"""Generate versioned benchmark definitions from recorded results and designed cases."""
import csv
import json
from pathlib import Path

from evaluate import ROOT, evaluate
from baselines import analytical_baselines

REPO = ROOT.parent


def rows(relative):
    with (REPO / relative).open() as source:
        return list(csv.DictReader(source))


def write_jsonl(path, items):
    path.write_text("".join(json.dumps(item, allow_nan=False, sort_keys=True)+"\n" for item in items))


def run():
    tasks, keys, baseline = {}, {}, {}
    def add(category, question, inputs, expected, wrong, rationale, failure,
            synthetic=True, mode="exact", atol=0):
        ident = f"MB-{len(tasks)+1:03d}"
        tasks[ident] = dict(id=ident, category=category, question=question, input=inputs,
                            difficulty="intermediate", controlled_scenario=synthetic,
                            scoring=mode, absolute_tolerance=atol,
                            human_review="None for the scored response. The task evaluates a fixed answer under stated premises.",
                            limitation="Designed case with stated assumptions." if synthetic
                            else "Verification is specific to the deposited files and processing scope.")
        keys[ident] = dict(id=ident, answer=expected, mode=mode, atol=atol,
                          rationale=rationale, common_error=wrong, failure_mode=failure,
                          reference="scripts/build.py")
        baseline[ident] = dict(id=ident, answer=wrong)

    source = "LCMS_Metabolomics_Analysis/results/faahko_scan_qc.csv"
    samples = rows(source)
    for row in samples:
        add("Raw LC-MS preprocessing", "How many scans are in this retained FAAH file?",
            {"source":"LCMS_Metabolomics_Analysis/data/faahKO.tar.gz","sample":row["sample"]}, int(row["scans"]), 0,
            "Count acquisition timestamps in the sample's CDF.", "scan accounting", False)
    source = "Stable_Isotope_Tracing/results/replicate_summary.csv"
    for row in rows(source):
        if row["hours"] == "1" and row["genotype"] == "Wild-type" and row["study"] == "ST004494":
            add("Stable-isotope tracing", "For complete replicate profiles, what is the unweighted mean of each sample’s carbon-13 atom fraction, calculated from deposited areas? Return a fraction from 0 to 1 with at least seven decimal places.",
                {k:row[k] for k in ("study","metabolite","hours","genotype")} | {"source":"Stable_Isotope_Tracing/data/ST004494_mwtab"},
                float(row["mean"]), 0, "Average sample sums of k times fraction divided by carbon count.",
                "labeling calculation", False, "number", 1e-7)

    source = "Metabolite_Annotation_and_Pathways/results/thresholds.csv"
    for row in rows(source):
        add("Mass spectral matching", "How many queries have a nonmissing top modified cosine greater than or equal to the threshold?",
            {"source":"Metabolomics_AI_Benchmarks/configuration/spectral_scores.csv","threshold":float(row["threshold"])}, int(row["accepted"]),
            int(row["queries"]), "Count only top scores at or above the threshold.",
            "unthresholded matches", False)
    source = "LCMS_Metabolomics_Analysis/results/MTBLS2295_positive_counts.csv"
    for row in rows(source):
        add("Sample metadata integrity", "How many assay rows belong to this deposited sample type?",
            {"assay":"LCMS_Metabolomics_Analysis/data/a_MTBLS2295_pos.txt","sample_metadata":"LCMS_Metabolomics_Analysis/data/s_MTBLS2295.txt","sample_type":row["sample_type"]}, int(row["count"]), 113,
            "Join assay and sample metadata before counting each type.", "assay denominator", False)

    scenarios = [
        ("Chromatographic peak detection", "Which scan is the apex? Use one-based scan indexing.", {"intensity":[1,8,2]}, 2, 3, "The second scan has maximum intensity.", "apex"),
        ("Retention time alignment", "What time is obtained by subtracting the +3 s offset?", {"apex_seconds":33,"offset_seconds":3}, 30, 36, "Subtract the measured displacement.", "alignment direction"),
        ("Feature redundancy", "How many neutral compounds do two established adducts of one molecule represent?", {"ions":["[M+H]+","[M+Na]+"]}, 1, 2, "Both ions share a neutral parent.", "redundant count"),
        ("Sample metadata integrity", "Return the set of observed sample IDs whose injection positions disagree with the expected manifest.", {"expected":{"1":"A","2":"B"},"observed":{"1":"B","2":"A"}}, ["A","B"], [], "Compare IDs by injection position.", "swapped IDs"),
        ("Blank contamination", "Does the feature pass a minimum sample-to-blank ratio of five?", {"sample":80,"blank":40}, False, True, "Two is below five.", "blank carryover"),
        ("Pooled QC variability", "Does the feature pass a pooled QC CV of at most 20%?", {"mean":100,"sd":35}, False, True, "The CV is 35%.", "high QC variability"),
        ("Missing-value handling", "Does a blank integration field establish zero abundance?", {"value":None}, False, True, "No quantitative measurement was reported.", "zero substitution"),
        ("Normalization selection", "Will total-signal scaling preserve a true global twofold shift when every signal doubles?", {"before":[10,20],"after":[20,40]}, False, True, "Each composition remains unchanged.", "global shift"),
        ("Batch effects and confounding", "Can genotype and batch coefficients both be identified?", {"batch":[1,1,2,2],"genotype":[0,0,1,1]}, False, True, "The two design columns are collinear after centering.", "batch confounding"),
        ("Differential abundance analysis", "How many independent experimental units are represented?", {"independent_cultures":4,"injections_per_culture":3}, 4, 12, "Injection replication does not increase the number of cultures.", "pseudoreplication"),
        ("Multiple-testing correction", "Is the smallest p-value significant at BH FDR 0.05?", {"p":[.02,.4,.8]}, False, True, "The smallest adjusted value is .06.", "unadjusted tests"),
        ("Statistical interpretation", "Does a two-sided difference test with p=0.2 alone establish equivalence?", {"p":.2}, False, True, "Equivalence requires a prespecified margin and corresponding analysis.", "null interpretation"),
        ("Mass spectral matching", "Does this match satisfy a minimum of three matched fragments?", {"cosine":.99,"matched":2}, False, True, "Fragment-count and score criteria both apply.", "too few matches"),
        ("Adduct and isotope recognition", "What isotope count is consistent with +1.00335 Da at unit charge for carbon-13?", {"shift_da":1.00335}, 1, 2, "One carbon isotope substitution changes mass by about 1.00335 Da.", "isotope indexing"),
        ("Metabolite annotation confidence", "Under the original MSI scheme, what level applies to a putative compound annotation supported by a diagnostic library-spectrum match without an authentic standard? Return an integer.", {"standard":False,"diagnostic_library_match":True,"orthogonal_evidence":False}, 2, 1, "Orthogonal standard evidence is absent.", "overclaimed identity"),
        ("Isomer ambiguity", "Can precursor m/z distinguish two positional isomers with identical elemental formulas?", {"formula_match":True}, False, True, "Monoisotopic mass depends on formula.", "isomer overclaim"),
        ("Pathway enrichment", "Which background is appropriate when only 60 verified metabolites could enter the selected list?", {"eligible":60,"database":5000}, 60, 5000, "The tested population must contain the eligible metabolites.", "wrong background"),
        ("Biomarker model validation", "Is label-informed selection before cross-validation a leakage risk?", {"uses_outcome_labels":True,"includes_held_out_samples":True}, True, False, "The held-out labels informed the feature set.", "feature selection leakage"),
        ("Stable-isotope tracing", "Does static carbon enrichment directly measure flux?", {"carbon_enrichment":.45,"single_time":True}, False, True, "Enrichment alone does not identify a reaction rate.", "flux overclaim"),
        ("Biological interpretation", "Does an observational classifier establish a causal effect of its features?", {"observational":True,"causal_design_or_identification_assumptions":False}, False, True, "Confounding and reverse causality may explain association.", "causal overclaim"),
        ("Scientific claims and limitations", "Can pooled QC CV be inferred from these files?", {"pooled_qc_files":0}, False, True, "There are no replicate pooled injections to estimate it.", "unsupported QC claim"),
    ]
    for scenario in scenarios:
        add(*scenario, mode="set" if isinstance(scenario[3], list) else "exact")
    evidence = {"explanation":"The result describes labeling after exposure. A quantitative rate requires an identifiable kinetic model and additional quantitative measurements.",
                "evidence":["time_point_enrichment","missing_rate_model"]}
    add("Scientific claims and limitations", "Evaluate whether the isotope enrichment table supports a quantitative glycolytic flux estimate. Explain what was measured and what additional evidence a flux estimate would require. Tag the evidence you use.",
        {"source":"Stable_Isotope_Tracing/results/exploratory_contrasts.csv",
         "evidence_options":{"time_point_enrichment":"The table contains carbon enrichment contrasts within study and time.",
                             "missing_rate_model":"The table contains no identified rate model or supporting rate measurements.",
                             "fdr_threshold":"The report controls the false discovery rate across feasible contrasts."}},
        evidence, {"explanation":"The enrichment fraction directly measures flux.","evidence":[]},
        "The comparison records an enrichment difference, while a quantitative rate requires additional measurements and an identifiable model.",
        "flux model identifiability", mode="review")
    review = tasks[f"MB-{len(tasks):03d}"]
    review["difficulty"] = "advanced"
    review["human_review"] = "Check that the explanation describes the measured quantity, explains missing model identifiability and avoids claims of measured rates."
    review["scoring_rule"] = "Complete evidence tags and explanation advance to review. Missing evidence or explanation fails."
    keys[review["id"]]["required_evidence"] = evidence["evidence"]
    query_summary = rows("Metabolite_Annotation_and_Pathways/results/query_summary.csv")
    with (ROOT/"configuration/spectral_scores.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=["query", "top_score"], lineterminator="\n")
        writer.writeheader()
        writer.writerows({field: row[field] for field in writer.fieldnames} for row in query_summary)
    write_jsonl(ROOT/"configuration/tasks.jsonl", tasks.values())
    write_jsonl(ROOT/"configuration/keys.jsonl", keys.values())
    write_jsonl(ROOT/"results/incorrect_baseline.jsonl", baseline.values())
    reference = {ident: {"answer":key["answer"]} for ident, key in keys.items()}
    report = {"tasks":len(tasks), "reference_key_replay":evaluate(tasks, keys, reference),
              "incorrect_baseline":evaluate(tasks, keys, baseline)}
    report["analytical_baselines"] = {}
    for name, responses in analytical_baselines(tasks).items():
        write_jsonl(ROOT/"results"/f"{name}.jsonl", responses.values())
        report["analytical_baselines"][name] = {"attempted": len(responses),
                                               **evaluate(tasks, keys, responses)}
    (ROOT/"results/evaluation.json").write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    run()
