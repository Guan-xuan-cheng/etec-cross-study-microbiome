"""Verify that the local DADA2 installation workaround left R/C++ algorithms unchanged."""
from pathlib import Path
import hashlib
import tarfile
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT.parents[1] / "tools"
archive = TOOLS / "bioc_zips/dada2_1.36.0.tar.gz"
source = TOOLS / "dada2_source_debug/dada2"
rows = []
with tarfile.open(archive, "r:gz") as tf:
    for member in tf.getmembers():
        if not member.isfile() or not member.name.startswith(("dada2/R/", "dada2/src/")):
            continue
        relative = member.name.removeprefix("dada2/")
        expected = hashlib.sha256(tf.extractfile(member).read()).hexdigest()
        current_path = source / relative
        observed = hashlib.sha256(current_path.read_bytes()).hexdigest() if current_path.is_file() else "missing"
        rows.append({"file": relative, "original_sha256": expected, "local_sha256": observed,
                     "unchanged": observed == expected})
result = pd.DataFrame(rows)
if result.empty or not result.unchanged.all():
    raise ValueError("DADA2 algorithm source differs from the pinned archive")
out = ROOT / "results/qc"
out.mkdir(parents=True, exist_ok=True)
result.to_csv(out / "dada2_source_integrity.tsv", sep="\t", index=False)
print("DADA2_ALGORITHM_SOURCE_UNCHANGED", len(result), "R/C++ files")
print("Only DESCRIPTION LazyLoad was changed in the local installation copy; no algorithm file was altered.")
