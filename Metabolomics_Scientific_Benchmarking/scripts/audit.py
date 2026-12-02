"""Audit integrity and measured analysis invariants across projects."""
import json
import subprocess

import numpy as np
import pandas as pd

from download import ROOT, checksum, records
from readme_metrics import run as check_readme_metrics

LCMS = ROOT/"LCMS_Metabolomics_Analysis/results"
ISOTOPE = ROOT/"Stable_Isotope_Tracing/results"
ANNOTATION = ROOT/"Metabolite_Annotation_and_Pathways/results"
BENCHMARK = ROOT/"Metabolomics_AI_Benchmarks/results"


def bh_independent(p):
    ordered = np.argsort(p)
    scaled = np.asarray(p)[ordered]*len(p)/np.arange(1,len(p)+1)
    values = np.minimum.accumulate(scaled[::-1])[::-1].clip(max=1)
    return values[np.argsort(ordered)]


def run():
    for record in records():
        path = ROOT/record["path"]
        assert checksum(path) == record["sha256"], record["path"]
    samples = pd.read_csv(LCMS/"faahko_scan_qc.csv")
    assert samples["sample"].is_unique and samples.group.value_counts().to_dict() == {"KO":6,"WT":6}
    assert (samples.bpc_max <= samples.tic_max).all()
    assert (samples.scans == 1278).all()
    for file in LCMS.glob("*differential.csv"):
        table = pd.read_csv(file)
        assert len(table)>0 and table.feature.is_unique
        np.testing.assert_allclose(table["adj.P.Val"],bh_independent(table["P.Value"]))
    if (LCMS/"xcms_filled_areas.csv").exists():
        before = pd.read_csv(LCMS/"xcms_unfilled_areas.csv",index_col=0)
        after = pd.read_csv(LCMS/"xcms_filled_areas.csv",index_col=0)
        assert before.shape == after.shape == (237,12)
        np.testing.assert_allclose(before.to_numpy()[before.notna()], after.to_numpy()[before.notna()])
        assert after.isna().sum().sum() <= before.isna().sum().sum()
    human = pd.read_csv(LCMS/"MTBLS2295_positive_counts.csv")
    assert human["count"].sum() == 113
    spectra = pd.read_csv(ANNOTATION/"query_summary.csv")
    assert spectra.truth_key.map(lambda key:key[:14]).is_unique
    candidates = pd.read_csv(ANNOTATION/"ranked_candidates.csv")
    assert not (candidates["query"] == candidates.reference).any()
    assert candidates.matched.min() >= 3 and candidates.ppm.abs().max() <= 25
    thresholds = pd.read_csv(ANNOTATION/"thresholds.csv")
    for row in thresholds.itertuples():
        accepted = spectra.top_score >= row.threshold
        assert accepted.sum() == row.accepted and (accepted & spectra.top_correct).sum() == row.accepted_correct
    isotope = pd.read_csv(ISOTOPE/"mass_isotopologue_distributions.csv")
    groups = isotope.groupby(["study","sample","metabolite"]).fraction.sum(min_count=1).dropna()
    np.testing.assert_allclose(groups,1)
    results = pd.read_csv(ISOTOPE/"exploratory_contrasts.csv").dropna(subset=["p"])
    np.testing.assert_allclose(results.q,bh_independent(results.p))
    pathway = pd.read_csv(ANNOTATION/"targeted_pathway_coverage.csv")
    assert len(pathway) == 30 and pathway.selected.sum() == 0 and pathway.p.isna().all()
    if (ANNOTATION/"independent_score_check.csv").exists():
        scores = pd.read_csv(ANNOTATION/"independent_score_check.csv")
        assert len(scores) == int((spectra.candidate_count > 0).sum())
        assert scores.plain_delta.abs().max() < 1e-8 and scores.plain_match_delta.eq(0).all()
        assert scores.modified_delta.abs().max() < .001
        structures = pd.read_csv(ANNOTATION/"structure_harmonization.csv")
        assert len(structures) == 559 and structures.exact_agreement.all()
    check_readme_metrics()
    evaluated = json.loads((BENCHMARK/"evaluation.json").read_text())
    assert evaluated["tasks"] >= 40
    for row in records():
        ignored = subprocess.run(["git","check-ignore","-q",row["path"]],cwd=ROOT)
        assert ignored.returncode == 0, row["path"]
    print(f"PASS: {len(records())} input hashes, sample and assay counts, independent BH, MID closure, spectral thresholds, benchmark size and Git ignore coverage")


if __name__ == "__main__":
    run()
