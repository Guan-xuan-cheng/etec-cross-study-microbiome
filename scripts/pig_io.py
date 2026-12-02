"""Shared I/O for the public pig 16S starter kit (standard library only)."""
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path


def read_manifest(filename):
    with open(filename, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    needed = {"sample_id", "study_id", "group", "run_accession", "fastq_1", "fastq_2"}
    if not rows or not needed.issubset(rows[0]):
        raise ValueError("Manifest is empty or missing required columns: " + ", ".join(sorted(needed)))
    ids = [r["sample_id"] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate sample_id: one row must identify one analysis library.")
    for row in rows:
        for key in ("fastq_1", "fastq_2"):
            p = Path(row[key])
            if p.is_absolute() or ".." in p.parts:
                raise ValueError("Use paths within the project directory: " + str(p))
    return rows


def write_tsv(filename, rows, fields=None):
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        if not rows:
            raise ValueError("No fields supplied for empty output")
        fields = list(rows[0])
    with filename.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def load_config(filename):
    with open(filename, encoding="utf-8") as f:
        return json.load(f)


def md5_file(filename):
    h = hashlib.md5()
    with open(filename, "rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def fastq_records(filename):
    """Validate four-line FASTQ records while streaming; no sequence is printed."""
    with gzip.open(filename, "rt", encoding="ascii") as f:
        count = 0
        while True:
            header = f.readline()
            if not header:
                return
            seq, plus, qual = f.readline(), f.readline(), f.readline()
            count += 1
            if not qual or not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Invalid four-line FASTQ record {count} in {filename}")
            seq, qual = seq.rstrip("\r\n"), qual.rstrip("\r\n")
            if not seq or len(seq) != len(qual):
                raise ValueError(f"Sequence/quality length mismatch at record {count} in {filename}")
            if any(ord(q) < 33 or ord(q) > 126 for q in qual):
                raise ValueError(f"Unexpected quality character at record {count} in {filename}")
            yield header.rstrip("\r\n"), seq, qual


def read_id(header):
    token = header.split()[0].removeprefix("@")
    return re.sub(r"/[12]$", "", token)


IUPAC = dict(zip("ACGTRYSWKMBDHVN", ["A", "C", "G", "T", "[AG]", "[CT]", "[CG]", "[AT]", "[GT]", "[AC]", "[CGT]", "[AGT]", "[ACT]", "[ACG]", "[ACGT]"]))


def primer_regex(primer):
    p = primer.upper()
    if not p or any(x not in IUPAC for x in p):
        raise ValueError("Primer must be a non-empty IUPAC DNA sequence")
    return re.compile("^" + "".join(IUPAC[x] for x in p))
