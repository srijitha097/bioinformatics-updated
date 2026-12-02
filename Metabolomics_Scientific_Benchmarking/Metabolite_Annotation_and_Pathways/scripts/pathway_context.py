"""Assess pathway coverage and enrichment testability in targeted isotope data."""
from pathlib import Path

import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[1]


def run():
    contrasts = pd.read_csv(ROOT.parent/"Stable_Isotope_Tracing/results/exploratory_contrasts.csv")
    records = []
    for (study,hours), frame in contrasts.groupby(["study","hours"]):
        eligible = frame.dropna(subset=["p"])
        selected = eligible.loc[eligible.q < .05]
        for pathway in ("Glycolysis","PPP","Lactate branch"):
            tested = eligible.pathway.str.contains(pathway,regex=False)
            hit = selected.pathway.str.contains(pathway,regex=False)
            testable = 0 < tested.sum() < len(eligible) and 0 < len(selected) < len(eligible)
            records.append(dict(study=study,hours=hours,pathway=pathway,
                                eligible_background=len(eligible),eligible_pathway=int(tested.sum()),
                                selected=int(len(selected)),selected_pathway=int(hit.sum()),
                                p=hypergeom.sf(int(hit.sum())-1,len(eligible),int(tested.sum()),len(selected))
                                if testable else None,
                                status="tested" if testable else "no nontrivial enrichment test"))
    pd.DataFrame(records).to_csv(ROOT/"results/targeted_pathway_coverage.csv",index=False)


if __name__ == "__main__":
    run()
