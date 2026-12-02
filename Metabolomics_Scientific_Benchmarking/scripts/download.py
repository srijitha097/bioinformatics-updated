"""Retrieve and validate pinned artifacts; resume partial downloads when supported."""
import csv
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def records():
    with (ROOT/"DATA_PROVENANCE.tsv").open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def checksum(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()


def download(row):
    path = ROOT/row["path"]
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if checksum(path) != row["sha256"]:
            raise ValueError(f"Existing input failed integrity check: {path}")
        return
    partial = path.with_suffix(path.suffix+".part")
    command = ["curl","--fail","--location","--silent","--show-error","--retry","2",
               "--max-time","600","--output",str(partial),row["url"]]
    if partial.exists() and partial.stat().st_size:
        try:
            subprocess.run(command[:1]+["--continue-at","-"]+command[1:],check=True)
        except subprocess.CalledProcessError as error:
            if error.returncode != 33:
                raise
            subprocess.run(command,check=True)
    else:
        subprocess.run(command,check=True)
    if checksum(partial) != row["sha256"]:
        raise ValueError(f"Download differs from the pinned bytes: {row['path']}")
    partial.replace(path)


if __name__ == "__main__":
    for record in records():
        download(record)
