"""Audit positive-mode MTBLS2295 deposited measurements and one pooled-QC raw file."""
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def chromatograms(file):
    tags = "{http://psi.hupo.org/ms/mzml}"
    scans = []
    for _, element in ET.iterparse(file, events=("end",)):
        if element.tag in {tags+"spectrum", tags+"chromatogram"}:
            fields = {cv.attrib["accession"]:cv.attrib for cv in element.iter(tags+"cvParam")}
            if element.tag == tags+"spectrum" and fields.get("MS:1000511",{}).get("value") == "1":
                if all(code in fields for code in ["MS:1000016","MS:1000285","MS:1000505"]):
                    time, tic, bpc = (fields[code] for code in ["MS:1000016","MS:1000285","MS:1000505"])
                    factor = {"UO:0000031":1, "UO:0000010":1/60}[time["unitAccession"]]
                    scans.append((float(time["value"])*factor,float(tic["value"]),float(bpc["value"])))
            element.clear()
    return pd.DataFrame(scans,columns=["minutes","tic","bpc"])


def cv(values):
    return values.std(axis=1, ddof=1).div(values.mean(axis=1)).where(values.count(axis=1)>=3)


def leave_one_out_drift(values, order):
    """Return paired interior-QC CVs with each prediction held out."""
    raw = np.asarray(values, dtype=float)
    order = np.asarray(order)
    if np.any(np.diff(order) <= 0):
        raise ValueError("QC injection indices must be strictly increasing")
    weight = (order[1:-1]-order[:-2])/(order[2:]-order[:-2])
    with np.errstate(invalid="ignore", divide="ignore"):
        expected = np.exp(np.log(raw[:,:-2])*(1-weight)+np.log(raw[:,2:])*weight)
        corrected = raw[:,1:-1]/expected
    interior = pd.DataFrame(np.where(np.isfinite(corrected),raw[:,1:-1],np.nan))
    return cv(interior), cv(pd.DataFrame(corrected))


def run(raw_required=False):
    assays = pd.read_csv(DATA/"a_MTBLS2295_pos.txt",sep="\t")
    samples = pd.read_csv(DATA/"s_MTBLS2295.txt",sep="\t")
    table = pd.read_csv(DATA/"MTBLS2295_positive_maf.tsv",sep="\t",low_memory=False)
    meta = assays.merge(samples[["Sample Name","Characteristics[Sample type]"]],on="Sample Name",
                        validate="one_to_one",how="left")
    groups = meta.set_index("Sample Name")["Characteristics[Sample type]"]
    if groups.isna().any() or set(groups.index) != set(table.columns[21:]):
        raise ValueError("Metadata and abundance columns disagree")
    inventory = set(re.findall(r'href="([^"]+\.mzML)"',(DATA/"MTBLS2295_files.html").read_text()))
    exported = meta["Derived Spectral Data File"].map(lambda p:Path(p).name)
    if not set(exported).issubset(inventory):
        raise ValueError("An assay mzML is absent from file inventory")
    groups.value_counts().rename_axis("sample_type").to_csv(ROOT/"results/MTBLS2295_positive_counts.csv")
    feature = table[["metabolite_identification","mass_to_charge","retention_time"]].copy()
    feature.insert(0,"feature",[f"MTBLS2295-POS-{i+1:04d}" for i in range(len(feature))])
    areas = table[groups.index].apply(pd.to_numeric,errors="raise")
    if (areas<0).any().any():
        raise ValueError("Negative abundance")
    areas.index = feature.feature
    areas.to_csv(ROOT/"results/MTBLS2295_positive_areas.csv")
    detected = areas.where(areas>0)
    qc = groups.index[groups=="pooled study quality control sample"]
    biological = groups.index[groups=="experimental sample"]
    blanks = groups.index[groups=="experimental Blank"]
    feature["qc_detected"] = detected[qc].count(axis=1).to_numpy()
    feature["biological_detected"] = detected[biological].count(axis=1).to_numpy()
    feature["qc_cv"] = cv(detected[qc]).to_numpy()
    feature["median_sample_to_blank"] = detected[biological].median(axis=1).div(detected[blanks].median(axis=1)).to_numpy()
    common = detected.loc[detected[qc].notna().all(axis=1)]
    if common.empty:
        raise ValueError("No complete QC rows for scaling comparison")
    reference = common[qc].median(axis=1)
    ratios = common.div(reference,axis=0)
    scaled = detected.div(ratios.median(axis=0),axis=1)
    feature["qc_cv_pqn"] = cv(scaled[qc]).to_numpy()
    order = [int(name.rsplit("_",2)[1]) for name in qc]
    sorted_qc = np.argsort(order)
    pre, post = leave_one_out_drift(detected[qc].iloc[:,sorted_qc], np.array(order)[sorted_qc])
    feature["interior_qc_cv_matched"] = pre.to_numpy()
    feature["interior_qc_cv_loo_drift"] = post.to_numpy()
    feature["passes_detection_and_cv"] = (feature.biological_detected >= np.ceil(.8*len(biological))) & (feature.qc_cv <= .3)
    feature["passes_single_blank_screen"] = feature.median_sample_to_blank >= 5
    feature.to_csv(ROOT/"results/MTBLS2295_feature_qc.csv",index=False)
    fig, axes = plt.subplots(1,2,figsize=(9,4),layout="constrained")
    axes[0].scatter(feature.qc_cv,feature.qc_cv_pqn,s=10,alpha=.6)
    axes[0].axline((0,0),slope=1,color=".5",lw=.7)
    axes[0].set(xlabel="Deposited pooled QC CV",ylabel="PQN pooled QC CV")
    axes[1].scatter(order,ratios[qc].median(axis=0),s=15,color="#22577a")
    axes[1].set(xlabel="Injection index encoded in filename",ylabel="Median ratio to pooled QC reference")
    fig.savefig(ROOT/"figures/MTBLS2295_positive_qc.pdf")
    plt.close(fig)
    raw = DATA/"MTBLS2295_QC01.mzML"
    if raw_required:
        traces = chromatograms(raw)
        if traces.empty or (traces.bpc>traces.tic).any():
            raise ValueError("No valid vendor-derived MS1 chromatograms")
        traces.to_csv(ROOT/"results/MTBLS2295_QC01_ms1.csv",index=False)
        fig, axes = plt.subplots(2,1,figsize=(7,5),sharex=True,layout="constrained")
        for axis, key in zip(axes,["tic","bpc"]):
            axis.plot(traces.minutes,traces[key],color="#22577a",lw=.7)
            axis.set_ylabel(key.upper())
        axes[-1].set_xlabel("Retention time (min)")
        fig.savefig(ROOT/"figures/MTBLS2295_QC01_ms1.pdf")
        plt.close(fig)


if __name__ == "__main__":
    import argparse
    command = argparse.ArgumentParser()
    command.add_argument("--raw", action="store_true")
    run(command.parse_args().raw)
