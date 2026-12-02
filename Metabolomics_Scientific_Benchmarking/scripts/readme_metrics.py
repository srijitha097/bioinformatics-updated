"""Check reported README results against existing analysis artifacts."""
import json

import pandas as pd

from download import ROOT


def run():
    def table(project, name, **options):
        return pd.read_csv(ROOT/project/"results"/f"{name}.csv", **options)

    def hits(frame):
        return frame.loc[frame["adj.P.Val"] < .05].set_index("feature")

    lcms = "LCMS_Metabolomics_Analysis"
    assert len(table(lcms,"deposited_peaks")) == 4776
    assert len(table(lcms,"primary_features")) == 438
    primary = table(lcms,"primary_median_scaled_differential")
    assert len(primary) == 187 and len(hits(primary)) == 4
    effects = hits(primary).logFC
    assert (round(effects.min(),2), round(effects.max(),2)) == (2.27,3.95)
    narrow = table(lcms,"narrow_median_scaled_differential")
    assert len(narrow) == 118 and len(hits(narrow)) == 2
    complete = table(lcms,"primary_complete_case_differential")
    assert len(complete) == 90 and len(hits(complete)) == 2
    assert hits(table(lcms,"narrow_complete_case_differential")).empty
    assert len(table(lcms,"xcms_smoke_peaks")) == 899
    assert len(table(lcms,"xcms_detected_peaks")) == 4253
    assert len(table(lcms,"xcms_feature_definitions")) == 237
    before = table(lcms,"xcms_unfilled_areas",index_col=0)
    after = table(lcms,"xcms_filled_areas",index_col=0)
    assert (before.isna() & after.notna()).sum().sum() == 598
    filled = table(lcms,"xcms_filled_differential")
    unfilled = table(lcms,"xcms_unfilled_differential")
    assert len(filled) == len(unfilled) == 164
    assert set(hits(filled).index) == set(hits(unfilled).index) and len(hits(filled)) == 5
    counts = table(lcms,"MTBLS2295_positive_counts").set_index("sample_type")["count"]
    assert counts.to_dict() == {"experimental sample":87, "pooled study quality control sample":22,
                                "pooled laboratory reference quality control":2, "experimental Blank":1,
                                "internal standard mixture":1}
    qc = table(lcms,"MTBLS2295_feature_qc")
    cv = qc[["qc_cv","qc_cv_pqn","interior_qc_cv_matched","interior_qc_cv_loo_drift"]].median()
    assert tuple((cv*100).round(2)) == (6.93,3.71,7.07,7.72)
    assert (len(qc), qc.passes_detection_and_cv.sum(), qc.passes_single_blank_screen.sum(),
            qc.median_sample_to_blank.isna().sum()) == (295,291,269,5)

    annotation = "Metabolite_Annotation_and_Pathways"
    queries = table(annotation,"query_summary")
    assert (len(queries),queries.truth_in_mass_window.sum(),(queries.candidate_count>0).sum(),
            queries.top_correct.sum(),queries.ambiguous.sum()) == (391,306,346,272,40)
    accepted = queries.top_score.ge(.80)
    assert (accepted.sum(), (accepted & queries.top_correct).sum()) == (298,252)
    verified = table(annotation,"independent_score_check")
    assert len(verified) == 346
    delta = verified.modified_delta.abs()
    assert (delta>1e-8).sum() == 1 and round(delta.max(),6) == .000272
    assert verified.modified_match_delta.abs().sum() == 1
    excluded = table(annotation,"controlled_identity_exclusion").set_index("threshold")
    assert tuple(excluded.loc[.80,["queries","accepted_false"]]) == (391,26)

    isotope = "Stable_Isotope_Tracing"
    profile = table(isotope,"sample_enrichment")
    grouped = profile.groupby("study")
    assert grouped["sample"].nunique().to_dict() == {"ST004492":40,"ST004494":40}
    assert grouped.metabolite.nunique().to_dict() == {"ST004492":5,"ST004494":14}
    sizes = grouped.carbon_enrichment.agg(["size","count"])
    assert list(sizes.itertuples(index=False,name=None)) == [(200,42),(560,559)]
    summary = table(isotope,"replicate_summary")
    assert set(summary.hours) == {1,2,4,8,24} and summary["size"].eq(4).all()
    contrasts = table(isotope,"exploratory_contrasts")
    assert (len(contrasts),contrasts.p.count(),contrasts.q.lt(.05).sum()) == (95,70,0)
    largest = contrasts.loc[contrasts.difference.abs().idxmax()]
    assert (largest.study,largest.metabolite,largest.hours,round(largest.difference,3),
            round(largest.q,4)) == ("ST004494","Fructose-1,6-bisphosphate",1,.719,.0625)

    benchmark = ROOT/"Metabolomics_AI_Benchmarks"
    tasks = [json.loads(line) for line in (benchmark/"configuration/tasks.jsonl").read_text().splitlines()]
    report = json.loads((benchmark/"results/evaluation.json").read_text())
    assert report["tasks"] == len(tasks) == 58 and len({t["category"] for t in tasks}) == 22
    for name, counts in {"any_spectral_hit":(5,0),"fraction_labeled":(14,4),
                         "nominal_p_value":(1,0),"pooled_ion_current":(14,1)}.items():
        baseline = report["analytical_baselines"][name]
        assert (baseline["attempted"],sum(r["correct"] for r in baseline["categories"].values())) == counts
    assert sum(r["correct"] for r in report["reference_key_replay"]["categories"].values()) == 57
    assert sum(r["review"] for r in report["reference_key_replay"]["categories"].values()) == 1
    assert sum(r["correct"] for r in report["incorrect_baseline"]["categories"].values()) == 1
    print("PASS: README result metrics verified against existing artifacts")
