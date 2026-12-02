"""Analyze deposited peak-area isotope distributions without assuming correction status."""
from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, permutation_test

ROOT = Path(__file__).resolve().parents[1]
FORMULAS = {
    "6-Phosphogluconic acid": ("C6H13O10P", "PPP"),
    "Fructose-1,6-bisphosphate": ("C6H14O12P2", "Glycolysis"),
    "Fructose-6-phosphate": ("C6H13O9P", "Glycolysis"),
    "Glucose 6-phosphate": ("C6H13O9P", "Glycolysis / PPP"),
    "Ribose 5-phosphate": ("C5H11O8P", "PPP"),
    "Xylulose 5-phosphate": ("C5H11O8P", "PPP"),
    "Sedoheptulose 7-phosphate": ("C7H15O10P", "PPP"),
    "Erythrose, 4-phosphate": ("C4H9O7P", "PPP"),
    "2-phosphoglyceric acid": ("C3H7O7P", "Glycolysis"),
    "3-phosphoglyceric acid": ("C3H7O7P", "Glycolysis"),
    "Dihydroxyacetone phosphate": ("C3H7O6P", "Glycolysis"),
    "Lactic acid": ("C3H6O3", "Lactate branch"),
    "Phosphoenolpyruvic acid": ("C3H5O6P", "Glycolysis"),
    "Pyruvic acid": ("C3H4O3", "Glycolysis"),
}


def normalize(area):
    area = np.asarray(area, dtype=float)
    if not np.all(np.isfinite(area)) or np.any(area < 0) or area.sum() <= 0:
        raise ValueError("MID requires finite nonnegative channels and positive total area")
    return area / area.sum()


def load(accession):
    items = json.loads((ROOT / f"data/{accession}_mwtab").read_text())
    if len(items) != 1:
        raise ValueError("Expected one assay")
    assay = items[0]
    header = assay["METABOLOMICS WORKBENCH"]
    if header["STUDY_ID"] != accession:
        raise ValueError("Study identity mismatch")
    factors = json.loads((ROOT / f"data/{accession}_factors").read_text())
    exported = {row["local_sample_id"]: row for row in factors.values()}
    subjects = assay["SUBJECT_SAMPLE_FACTORS"]
    metadata = {row["Sample ID"]: row["Factors"] for row in subjects}
    if len(metadata) != len(subjects) or set(metadata) != set(exported):
        raise ValueError("Sample identity mismatch between exports")
    for sample, factors in metadata.items():
        pairs = dict(token.strip().split(":", 1) for token in exported[sample]["factors"].split("|"))
        if any(pairs.get(key) != factors[key] for key in ("Genotype", "Time", "Treatment")):
            raise ValueError(f"Factor disagreement for {sample}")
    table = assay["MS_METABOLITE_DATA"]
    if table["Units"].lower() != "peak area":
        raise ValueError("Expected peak-area measurements")
    channels = {}
    for row in table["Data"]:
        name, channel = row["Metabolite"].rsplit("_", 1)
        name = name.replace("Erythrose_ ", "Erythrose, ")
        if set(row) - {"Metabolite"} != set(metadata):
            raise ValueError("Sample identity mismatch in peak areas")
        group = channels.setdefault(name, {})
        if int(channel) in group:
            raise ValueError("Duplicate isotopologue")
        group[int(channel)] = row
    records = []
    summaries = []
    noise = np.random.default_rng(924 if accession == "ST004494" else 923)
    for name, group in sorted(channels.items()):
        formula, pathway = FORMULAS[name]
        carbon = int(formula.split("H")[0][1:])
        if set(group) != set(range(carbon+1)):
            raise ValueError(f"Incomplete deposited channel series: {name}")
        for sample, factors in metadata.items():
            area = np.array([float(group[k][sample] or "nan") for k in range(carbon+1)])
            if np.isinf(area).any() or np.any(area < 0):
                raise ValueError("Invalid peak area")
            complete = np.isfinite(area).all() and area.sum() > 0
            fractions = normalize(area) if complete else np.full(carbon+1, np.nan)
            labels = np.arange(carbon+1) / carbon
            common = dict(study=accession, analysis=header["ANALYSIS_ID"], sample=sample,
                          metabolite=name, formula=formula, pathway=pathway,
                          hours=int(factors["Time"].rstrip("H")), genotype=factors["Genotype"])
            zero_fill = np.nan_to_num(area)
            if complete:
                jitter = area * noise.lognormal(0,.05,size=(256,carbon+1))
                noise_low, noise_high = np.quantile((jitter @ labels)/jitter.sum(axis=1), [.025,.975])
            else:
                noise_low = noise_high = np.nan
            summaries.append(dict(common, missing_channels=int(np.isnan(area).sum()),
                                  zero_fill_enrichment=normalize(zero_fill) @ labels if zero_fill.sum() > 0 else np.nan,
                                  fractional_labeling=1-fractions[0], simulated_noise_low=noise_low, simulated_noise_high=noise_high,
                                  carbon_enrichment=fractions @ labels,
                                  omit_highest_delta=normalize(area[:-1]) @ labels[:-1] - fractions @ labels
                                  if complete and sum(area[:-1]) > 0 else np.nan))
            records.extend(dict(common, isotopologue=k, peak_area=area[k], fraction=value)
                           for k, value in enumerate(fractions))
    return pd.DataFrame(records), pd.DataFrame(summaries)


def difference(x, y, axis=-1):
    return np.mean(x, axis=axis) - np.mean(y, axis=axis)


def run():
    distribution, measurements = map(pd.concat, zip(*(load(s) for s in ["ST004492","ST004494"])))
    distribution.to_csv(ROOT / "results/mass_isotopologue_distributions.csv", index=False)
    measurements.to_csv(ROOT / "results/sample_enrichment.csv", index=False)
    groups = ["study", "pathway", "metabolite", "hours", "genotype"]
    summary = measurements.groupby(groups).carbon_enrichment.agg(["size", "count", "mean", "std"]).reset_index()
    summary.to_csv(ROOT / "results/replicate_summary.csv", index=False)
    contrasts = []
    for key, frame in measurements.groupby(groups[:-1]):
        ko = frame.loc[frame.genotype == "TIGAR-knockout", "carbon_enrichment"].to_numpy()
        wt = frame.loc[frame.genotype == "Wild-type", "carbon_enrichment"].to_numpy()
        if len(ko) != 4 or len(wt) != 4:
            raise ValueError("Expected four deposits per genotype-time cell")
        test = permutation_test((ko, wt), difference, n_resamples=np.inf) if np.isfinite([ko, wt]).all() else None
        contrasts.append(dict(zip(groups[:-1], key), difference=test.statistic if test else np.nan,
                              p=test.pvalue if test else np.nan))
    results = pd.DataFrame(contrasts)
    tested = results.p.notna()
    results.loc[tested, "q"] = false_discovery_control(results.loc[tested, "p"])
    results.to_csv(ROOT / "results/exploratory_contrasts.csv", index=False)
    for study, rows in summary.groupby("study"):
        metabolites = rows[["pathway", "metabolite"]].drop_duplicates().sort_values(["pathway","metabolite"])
        fig, axes = plt.subplots((len(metabolites)+2)//3, 3, figsize=(10, 2.4*((len(metabolites)+2)//3)),
                                 sharex=True, sharey=True, layout="constrained")
        for axis, (pathway, name) in zip(axes.flat, metabolites.itertuples(index=False, name=None)):
            for genotype, values in rows[rows.metabolite == name].groupby("genotype"):
                axis.errorbar(values.hours, values["mean"], yerr=values["std"], marker="o",
                              label=genotype, capsize=2)
            axis.set_title(f"{name}\n{pathway}", fontsize=9)
        for axis in list(axes.flat)[len(metabolites):]:
            axis.set_visible(False)
        axes.flat[0].legend(fontsize=7)
        fig.supxlabel("Tracer exposure (h)")
        fig.supylabel("Peak-area-weighted carbon enrichment (mean ± SD)")
        fig.savefig(ROOT / f"figures/{study}_enrichment.pdf")
        plt.close(fig)


if __name__ == "__main__":
    run()
