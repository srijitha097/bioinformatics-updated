"""Inspect centroided NetCDF data without loading multiple files into memory."""
import argparse
from pathlib import Path
import tarfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import netcdf_file
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[1]


def chromatogram(file):
    with netcdf_file(file, mmap=False) as source:
        time = source.variables["scan_acquisition_time"][:].astype(float)
        count = source.variables["point_count"][:].astype(int)
        intensity = source.variables["intensity_values"][:].astype(float)
        mass = source.variables["mass_values"][:].astype(float)
        # The cropped faahKO archive retains counts from before mass cropping.
        if "scan_index" in source.variables:
            offsets = source.variables["scan_index"][:].astype(int)
        else:
            offsets = np.r_[0, count.cumsum()[:-1]]
            if count.sum() != len(intensity):
                raise ValueError("Inconsistent centroid counts")
    bounds = np.r_[offsets, len(intensity)]
    if offsets.size != time.size or bounds[0] != 0 or np.any(np.diff(bounds) < 0):
        raise ValueError("Invalid scan boundaries")
    if len(mass) != len(intensity) or not np.all(np.isfinite(intensity)):
        raise ValueError("Inconsistent centroid dimensions")
    if len(time) != len(count) or np.any(np.diff(time) <= 0):
        raise ValueError("Inconsistent scan times")
    tic = np.diff(np.r_[0, np.cumsum(intensity)][bounds])
    bpc = np.array([intensity[a:b].max(initial=0) for a, b in zip(bounds[:-1], bounds[1:])])
    scan = np.argmax(bpc)
    return time, tic, bpc, mass[bounds[scan]:bounds[scan+1]], intensity[bounds[scan]:bounds[scan+1]]


def run(smoke):
    records = []
    fig, axes = plt.subplots(3, 1, figsize=(8, 8), layout="constrained")
    with tarfile.open(ROOT / "data/faahKO.tar.gz") as archive:
        inputs = sorted((m for m in archive.getmembers() if m.isfile() and m.name.lower().endswith(".cdf")), key=lambda m:m.name)
        groups = [Path(m.name).parent.name.upper() for m in inputs]
        ids = [Path(m.name).stem for m in inputs]
        if len(set(ids)) != 12 or sorted(groups) != ["KO"]*6 + ["WT"]*6:
            raise ValueError("Expected six unique KO and six unique WT files")
        for member, group, sample in zip(inputs, groups, ids):
            if smoke and records:
                break
            with archive.extractfile(member) as file:
                time, tic, bpc, mass, intensity = chromatogram(file)
            records.append(dict(sample=sample, group=group, scans=len(time),
                                tic_max=float(tic.max()), bpc_max=float(bpc.max()),
                                tic_local_maxima=len(find_peaks(tic, prominence=tic.max()*.02)[0])))
            color = {"KO":"#9d3929","WT":"#22577a"}[group]
            axes[0].plot(time/60, tic, color=color, alpha=.5)
            axes[1].plot(time/60, bpc, color=color, alpha=.5)
            if len(records) == 1:
                axes[2].vlines(mass, 0, intensity, color=color, linewidth=.7)
                axes[2].set_title(f"{sample} | scan with strongest base peak")
    for axis, label in zip(axes, ["Retained ion intensity", "Base peak intensity", "Centroid intensity"]):
        axis.set_ylabel(label)
    axes[0].set_xlabel("Retention time (min)")
    axes[1].set_xlabel("Retention time (min)")
    axes[2].set_xlabel("m/z")
    suffix = "smoke" if smoke else "faahko"
    pd.DataFrame(records).to_csv(ROOT / f"results/{suffix}_scan_qc.csv", index=False)
    fig.savefig(ROOT / f"figures/{suffix}_chromatograms.pdf")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke", action="store_true")
    run(parser.parse_args().smoke)
