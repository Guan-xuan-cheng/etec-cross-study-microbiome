"""Validate every record of reviewed single-read FASTQ files without altering reads.

read_layout=single_amplicon denotes deposited merged amplicons; read_layout=single_end
 denotes an unmerged single mate. Neither route performs paired-end merging.
"""
import json
from pathlib import Path
from pig_io import read_manifest, load_config, write_tsv, fastq_records, md5_file
import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("config")
args = parser.parse_args()
cfg = load_config(args.config)
if cfg.get("read_layout") not in ("single_amplicon", "single_end"):
    raise SystemExit("This script requires reviewed single_amplicon or single_end input.")
if cfg.get("primers_reviewed") is not True or not cfg.get("primer_evidence", "").strip():
    raise SystemExit("Review primer evidence before preparing single-amplicon reads.")
if cfg.get("primer_action") != "already_removed":
    raise SystemExit("This non-altering route requires primer_action=already_removed.")
rows = read_manifest(args.config and cfg["manifest"])
source_md5 = md5_file(cfg["manifest"])
prepared = []
for original in rows:
    row = dict(original)
    path = row["fastq_1"]
    iterator = fastq_records(path)
    count = 0
    try:
        for _ in iterator:
            count += 1
    finally:
        iterator.close()
    if count == 0:
        raise ValueError("No FASTQ records: " + path)
    row["raw_single_reads"] = str(count)
    row["input_processing"] = "already_removed"
    row["archive_md5_scope"] = "original_ENA_file_only"
    row["pair_validation_scope"] = "all_records_single_fastq_passed"
    row["source_manifest_md5"] = source_md5
    row["preparation_key"] = "|".join(["already_removed", cfg["forward_primer"], cfg["reverse_primer"], cfg["prepared_dir"]])
    row["processed_md5_1"] = md5_file(path)
    prepared.append(row)
write_tsv(cfg["processed_manifest"], prepared)
print("Saved", cfg["processed_manifest"], "with", len(prepared), "fully validated single-amplicon libraries")
