"""Independently check top-ranked spectral scores and normalize deposited structures."""
from pathlib import Path
import tarfile

from matchms import Spectrum as MatchmsSpectrum
from matchms.similarity import CosineGreedy, ModifiedCosineGreedy
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase

from match import ARCHIVE, ROOT, parse


def as_matchms(record):
    peaks = record.peaks[np.argsort(record.peaks[:,0])]
    return MatchmsSpectrum(mz=peaks[:,0],intensities=peaks[:,1],
                           metadata={"precursor_mz":record.mz},metadata_harmonization=False)


def read_spectra(wanted):
    spectra = {}
    with tarfile.open(ARCHIVE,"r|gz") as archive:
        for member in archive:
            if not member.isfile() or not member.name.endswith(".txt"):
                continue
            ident = Path(member.name).stem
            if ident in wanted:
                spectrum = parse(archive.extractfile(member).read().decode("utf-8",errors="replace"))
                if spectrum is None or spectrum.id != ident:
                    raise ValueError(f"Invalid spectrum {ident}")
                spectra[ident] = spectrum
    if set(spectra) != wanted:
        raise ValueError("Failed to recover all selected records")
    return spectra


def run():
    out = ROOT/"results"
    ranks = pd.read_csv(out/"ranked_candidates.csv")
    top = ranks.query("rank == 1")
    spectra = read_spectra(set(top["query"]) | set(top.reference))
    plain = CosineGreedy(tolerance=.02)
    shifted = ModifiedCosineGreedy(tolerance=.02)
    agreements = []
    for row in top.itertuples():
        query, reference = (as_matchms(spectra[key]) for key in (row.query,row.reference))
        plain_result, shifted_result = plain.pair(query,reference), shifted.pair(query,reference)
        agreements.append(dict(query=row.query,reference=row.reference,
                               plain_delta=float(plain_result["score"])-row.cosine,
                               modified_delta=float(shifted_result["score"])-row.modified_cosine,
                               plain_match_delta=int(plain_result["matches"])-row.fragments,
                               modified_match_delta=int(shifted_result["matches"])-row.matched))
    pd.DataFrame(agreements).to_csv(out/"independent_score_check.csv",index=False)
    structures = []
    with rdBase.BlockLogs():
        for row in ranks[["candidate_key","smiles"]].drop_duplicates().itertuples(index=False):
            molecule = Chem.MolFromSmiles(row.smiles) if isinstance(row.smiles,str) else None
            computed = Chem.MolToInchiKey(molecule) if molecule else ""
            structures.append(dict(deposited_key=row.candidate_key,computed_key=computed,
                                   canonical_smiles=Chem.MolToSmiles(molecule) if molecule else "",
                                   exact_agreement=computed==row.candidate_key,
                                   connectivity_agreement=computed[:14]==row.candidate_key[:14]))
    pd.DataFrame(structures).to_csv(out/"structure_harmonization.csv",index=False)
    truth = pd.read_csv(out/"query_summary.csv").set_index("query").truth_key
    no_truth = ranks.loc[ranks.candidate_key.str[:14] != ranks["query"].map(truth).str[:14]]
    negative = no_truth.groupby("query",sort=False).modified_cosine.max().reindex(truth.index)
    pd.DataFrame([dict(threshold=t,queries=len(negative),accepted_false=int((negative>=t).sum()))
                  for t in [.5,.7,.8,.9,.95]]).to_csv(out/"controlled_identity_exclusion.csv",index=False)


if __name__ == "__main__":
    run()
