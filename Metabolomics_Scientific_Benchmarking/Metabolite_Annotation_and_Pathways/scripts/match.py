"""Compare independent contributor MS2 spectra against CASMI standard queries."""
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import re
import tarfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "data/MassBank-2026.11.tar.gz"
ALLOWED = {"CC BY", "CC BY 4.0", "CC0", "CC0 1.0"}


@dataclass
class Spectrum:
    id: str
    key: str
    smiles: str
    polarity: str
    adduct: str
    mz: float
    peaks: np.ndarray


def parse(text):
    def field(prefix):
        match = re.search("^" + re.escape(prefix) + r" (.+)$", text, re.M)
        return match[1].strip() if match else ""
    if field("LICENSE:") not in ALLOWED or field("AC$MASS_SPECTROMETRY: MS_TYPE") != "MS2":
        return None
    mz = field("MS$FOCUSED_ION: PRECURSOR_M/Z")
    adduct = field("MS$FOCUSED_ION: PRECURSOR_TYPE")
    key = field("CH$LINK: INCHIKEY")
    if not mz or adduct not in {"[M+H]+", "[M-H]-"} or not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
        return None
    block = text.partition("PK$PEAK:")[2].splitlines()[1:]
    peaks = np.array([[float(x) for x in line.split()[:2]] for line in block if line.startswith("  ")])
    if len(peaks) < 3:
        return None
    peaks = peaks[(peaks[:,1] > 0) & (peaks[:,0] < float(mz)-0.02)]
    if len(peaks) < 3:
        return None
    peaks[:,1] /= np.linalg.norm(peaks[:,1])
    return Spectrum(field("ACCESSION:"), key, field("CH$SMILES:"),
                    field("AC$MASS_SPECTROMETRY: ION_MODE"), adduct, float(mz), peaks)


def cosine(query, reference, shift=0, tolerance=.02):
    delta = query[:,None,0] - reference[None,:,0]
    i, j = np.where((np.abs(delta) <= tolerance) | (np.abs(delta-shift) <= tolerance))
    weights = query[i,1]*reference[j,1]
    used_q, used_r = set(), set()
    score = 0.
    for k in np.argsort(-weights, kind="stable"):
        if i[k] not in used_q and j[k] not in used_r:
            score += weights[k]
            used_q.add(i[k])
            used_r.add(j[k])
    return min(1., score), len(used_q)


def records(query_pass):
    excluded = {"CASMI_2012","CASMI_2016","Eawag","Eawag_Additional_Specs","UFZ","UFZ-Helmholtz"}
    with tarfile.open(ARCHIVE, "r|gz") as archive:
        for member in archive:
            parts = member.name.split("/")
            if len(parts) != 3 or not member.isfile() or not member.name.endswith(".txt"):
                continue
            contributor = parts[1]
            if (query_pass and contributor != "CASMI_2016") or (not query_pass and contributor in excluded):
                continue
            raw = archive.extractfile(member).read().decode("utf-8", errors="replace")
            if not query_pass and re.search(r'Krauss M|Schymanski EL|10\.1186/s13321-017-0207-1', raw, re.I):
                continue
            if query_pass and "COMMENT: CONFIDENCE standard compound" not in raw:
                continue
            try:
                spectrum = parse(raw)
            except ValueError:
                continue
            if spectrum is not None:
                yield spectrum


def run():
    queries = {}
    for spectrum in records(True):
        queries.setdefault(spectrum.key[:14], spectrum)
    if not queries:
        raise ValueError("No eligible standard queries")
    bins = defaultdict(list)
    for query in queries.values():
        for offset in [-1,0,1]:
            bins[(query.polarity, query.adduct, int(query.mz)+offset)].append(query)
    candidates = defaultdict(dict)
    compatible = defaultdict(set)
    plot_pair = None
    for reference in records(False):
        for query in bins[(reference.polarity, reference.adduct, int(reference.mz))]:
            ppm = 1e6*(reference.mz-query.mz)/query.mz
            if abs(ppm) > 25:
                continue
            if query.peaks.shape == reference.peaks.shape and np.allclose(query.peaks, reference.peaks, atol=1e-7, rtol=0):
                continue
            compatible[query.id].add(reference.key)
            plain, fragments = cosine(query.peaks, reference.peaks)
            modified, matched = cosine(query.peaks, reference.peaks, query.mz-reference.mz)
            if matched < 3:
                continue
            row = dict(query=query.id, reference=reference.id, candidate_key=reference.key,
                       smiles=reference.smiles, ppm=ppm, cosine=plain, fragments=fragments,
                       modified_cosine=modified, matched=matched)
            existing = candidates[query.id].get(reference.key)
            if existing is None or (modified, matched) > (existing["modified_cosine"], existing["matched"]):
                candidates[query.id][reference.key] = row
            if plot_pair is None and query.key == reference.key and modified >= .8:
                plot_pair = (query, reference)
    summaries, matches = [], []
    for query in queries.values():
        ranked = sorted(candidates[query.id].values(),
                        key=lambda row:(-row["modified_cosine"],-row["matched"],row["reference"]))
        for rank, row in enumerate(ranked, 1):
            matches.append(dict(row, rank=rank))
        top = ranked[0] if ranked else {}
        near_keys = [row["candidate_key"] for row in ranked
                     if top["modified_cosine"]-row["modified_cosine"] <= .05]
        summaries.append(dict(query=query.id, truth_key=query.key,
                              truth_in_mass_window=query.key in compatible[query.id],
                              candidate_count=len(ranked), top_key=top.get("candidate_key"),
                              top_score=top.get("modified_cosine"),
                              top_correct=top.get("candidate_key")==query.key,
                              ambiguous=len(near_keys)>1,
                              confidence="library-supported candidate" if top.get("modified_cosine",0)>=.8 and len(near_keys)==1 else "unresolved"))
    summary = pd.DataFrame(summaries)
    summary.to_csv(ROOT/"results/query_summary.csv", index=False)
    pd.DataFrame(matches).to_csv(ROOT/"results/ranked_candidates.csv", index=False)
    pd.DataFrame([dict(threshold=t, queries=len(summary), accepted=int((summary.top_score>=t).sum()),
                       accepted_correct=int(((summary.top_score>=t)&summary.top_correct).sum()))
                  for t in [.5,.7,.8,.9,.95]]).to_csv(ROOT/"results/thresholds.csv", index=False)
    if plot_pair:
        query, reference = plot_pair
        fig, axis = plt.subplots(figsize=(8,4), layout="constrained")
        axis.vlines(query.peaks[:,0],0,query.peaks[:,1], color="#22577a", label=query.id)
        axis.vlines(reference.peaks[:,0],0,-reference.peaks[:,1], color="#a43e2b", label=reference.id)
        axis.axhline(0,color=".4",lw=.7)
        axis.set(xlabel="Fragment m/z",ylabel="L2 normalized intensity")
        axis.legend(fontsize=8)
        fig.savefig(ROOT/"figures/standard_match.pdf")


if __name__ == "__main__":
    run()
