"""Validate the supplied 12-library pilot metadata without downloading reads."""
import argparse
from collections import Counter
from pathlib import Path
from pig_io import read_manifest

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--manifest", default="metadata/pilot_manifest.tsv")
a = p.parse_args()
rows = read_manifest(a.manifest)
groups = Counter(r["group"] for r in rows)
for folder in ("raw_data", "trimmed", "filtered", "qc", "results", "figures", "logs", "references"):
    Path(folder).mkdir(exist_ok=True)
for row in rows:
    for end in (1, 2):
        if not row.get(f"url_{end}", "").startswith("https://"):
            raise ValueError("Missing HTTPS archive URL for " + row["sample_id"])
        if len(row.get(f"md5_{end}", "")) != 32:
            raise ValueError("Missing archive MD5 for " + row["sample_id"])
print("Project directory:", Path.cwd())
print("Libraries:", len(rows), "Groups:", dict(groups))
print("Compressed bytes:", sum(int(r[f"bytes_{e}"]) for r in rows for e in (1, 2)))
print("PASS: metadata is readable. This is not sequencing QC or verification of animal identity.")
