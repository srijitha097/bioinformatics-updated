"""Exploratory grouping of deposited FAAH peaks using fixed seed windows."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def group(peaks, samples, mass_width, time_width):
    peaks = peaks.sort_values("into", ascending=False, kind="stable").reset_index(drop=True)
    mz, rt, area, sample = (peaks[c].to_numpy() for c in ["mz", "rt", "into", "id"])
    available = np.ones(len(peaks), dtype=bool)
    features = []
    rows = []
    for seed in range(len(peaks)):
        if not available[seed]:
            continue
        matches = np.flatnonzero(available & (abs(mz-mz[seed])<=mass_width) & (abs(rt-rt[seed])<=time_width))
        available[matches] = False
        indices = {}
        for idx in matches:
            indices.setdefault(sample[idx], idx)
        if len(indices) < 4:
            continue
        picked = list(indices.values())
        features.append(dict(feature=f"F{len(features)+1:04d}", mz=np.median(mz[picked]),
                             rt=np.median(rt[picked]), detected=len(picked), rejected_duplicates=len(matches)-len(picked)))
        rows.append({label:area[idx] for label,idx in indices.items()})
    info = pd.DataFrame(features)
    matrix = pd.DataFrame(rows, columns=samples, index=info.feature)
    return info, matrix


def run():
    peaks = pd.read_csv(ROOT/"results/deposited_peaks.csv").query("into > 0")
    samples = pd.read_csv(ROOT/"results/deposited_samples.csv")
    scan_qc = pd.read_csv(ROOT/"results/faahko_scan_qc.csv")
    if set(zip(samples.id,samples.genotype)) != set(zip(scan_qc["sample"],scan_qc.group)):
        raise ValueError("Raw file metadata and deposited peak labels disagree")
    for name, time_width in [("primary", 20), ("narrow", 10)]:
        metadata, matrix = group(peaks, samples.id, .10, time_width)
        metadata.to_csv(ROOT/f"results/{name}_features.csv", index=False)
        matrix.to_csv(ROOT/f"results/{name}_intensity.csv")


if __name__ == "__main__":
    run()
