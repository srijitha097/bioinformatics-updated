"""Verify local deposits and derive the RNA–TCR sample inventory from GEO SOFT."""
import gzip
import hashlib
import json
import re
import tarfile
from pathlib import Path

DEPOSIT = "GSE235760"
SOURCE = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={DEPOSIT}"
RAW = Path("data/raw") / DEPOSIT
SOFT = RAW.with_name(f"{DEPOSIT}_family.soft.gz")
ARCHIVE = RAW.with_name(f"{DEPOSIT}_RAW.tar")
OBO = Path("data/reference/cl.obo")
CHECKSUMS = Path("provenance/download_checksums.sha256")
SUFFIXES = ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")
TCR_SUFFIX = "TCR_filtered_contig_annotations.csv.gz"


def digest(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def sha256(path):
    with path.open("rb") as stream:
        return digest(stream)


def parse_samples(lines):
    records = {}
    current = None
    for line in lines:
        key, sep, value = line.strip().partition(" = ")
        if not sep:
            continue
        if key.startswith("^"):
            current = value if key == "^SAMPLE" else None
            if current:
                if current in records:
                    raise ValueError(f"Duplicate GEO accession {current}")
                records[current] = {"files": []}
        elif current:
            record = records[current]
            if key == "!Sample_title":
                record["title"] = value
            elif key == "!Sample_characteristics_ch1" and value.startswith("cell type: "):
                record["cell_type"] = value.removeprefix("cell type: ")
            elif key.startswith("!Sample_supplementary_file_") and value != "NONE":
                record["files"].append(value.rsplit("/", 1)[-1])
    pairs = {}
    for gsm, record in records.items():
        match = re.fullmatch(r"(Patient[0-9]+),(IP|Peak),(neg|pos)(_TCR)?", record["title"])
        if not match or not re.fullmatch(r"GSM[0-9]+", gsm):
            raise ValueError(f"Unexpected GEO sample {gsm}: {record['title']}")
        patient, visit, status, tcr = match.groups()
        sample_id = f"{patient.lower()}_{visit.lower()}_{status}"
        sample = pairs.setdefault(sample_id, dict(
            sample_id=sample_id, patient_id=patient, timepoint={"IP": "infusion", "Peak": "peak"}[visit],
            car_status=status, cell_type_source=record["cell_type"], cell_ontology_id="CL:0000084",
        ))
        if sample["cell_type_source"] != "T cell" or record["cell_type"] != "T cell":
            raise ValueError(f"Unexpected cell type for {gsm}")
        modality = "tcr" if tcr else "rna"
        if modality + "_gsm" in sample:
            raise ValueError(f"Duplicate {modality} for {sample_id}")
        sample[modality + "_gsm"] = gsm
        sample[modality + "_title"] = record["title"]
        for suffix in (TCR_SUFFIX,) if tcr else SUFFIXES:
            hits = [name for name in record["files"] if name.startswith(gsm + "_") and name.endswith("_" + suffix)]
            if len(hits) != 1:
                raise ValueError(f"Expected one {suffix} for {gsm}: {hits}")
            sample[suffix] = str(RAW / hits[0])
    if not pairs or any(not {"rna_gsm", "tcr_gsm"} <= sample.keys() for sample in pairs.values()):
        raise ValueError("Empty or incomplete RNA–TCR sample inventory")
    return [pairs[key] for key in sorted(pairs)]


def ontology(path, term_id):
    contents = path.read_text()
    for stanza in contents.split("\n[Term]\n")[1:]:
        lines = stanza.splitlines()
        if f"id: {term_id}" in lines and "is_obsolete: true" not in lines:
            name = next(line.removeprefix("name: ") for line in lines if line.startswith("name: "))
            version = re.search(r"^data-version: (.+)$", contents, re.M)[1]
            return {"id": term_id, "label": name, "version": version,
                    "iri": "http://purl.obolibrary.org/obo/" + term_id.replace(":", "_")}
    raise ValueError(f"Missing active ontology term: {term_id}")


def verify(root):
    hashes = {}
    for line in (root / CHECKSUMS).read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if name not in {str(ARCHIVE), str(SOFT), str(OBO)} or name in hashes:
            raise ValueError(f"Unexpected checksum path {name}")
        if sha256(root / name) != expected:
            raise ValueError(f"SHA-256 mismatch: {name}")
        hashes[name] = expected
    if len(hashes) != 3:
        raise ValueError("Missing archive, SOFT or ontology checksum")
    with gzip.open(root / SOFT, "rt") as stream:
        samples = parse_samples(stream)
    term = ontology(root / OBO, "CL:0000084")
    if term["label"] != "T cell":
        raise ValueError(f"Unexpected ontology label: {term}")
    expected_files = {sample[suffix] for sample in samples for suffix in (*SUFFIXES, TCR_SUFFIX)}
    seen = set()
    with tarfile.open(root / ARCHIVE) as archive:
        for member in archive:
            if not member.isfile() or Path(member.name).name != member.name:
                raise ValueError(f"Unexpected archive member {member.name}")
            name = str(RAW / member.name)
            if name not in expected_files or name in seen:
                raise ValueError(f"Unexpected or duplicate archive member {member.name}")
            with archive.extractfile(member) as source:
                expected = digest(source)
            if sha256(root / name) != expected:
                raise ValueError(f"Extracted file differs from archive: {name}")
            seen.add(name)
            hashes[name] = expected
    if seen != expected_files:
        raise ValueError("Archive does not cover the SOFT inventory")
    return {"accession": DEPOSIT, "source": SOURCE, "inputs_sha256": hashes,
            "ontology": term, "samples": samples}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(verify(args.root), indent=2) + "\n")
