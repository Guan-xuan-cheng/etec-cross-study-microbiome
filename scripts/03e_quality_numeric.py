"""Compute deterministic per-cycle Phred summaries from real FASTQ reads.

This supplements, but does not replace, DADA2 quality-profile figures. No taxonomic
or treatment effect is inspected and no truncation parameter is selected here.
"""
import argparse
import itertools
import statistics
from pathlib import Path

import numpy as np

from pig_io import fastq_records, load_config, read_manifest, write_tsv

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--config", required=True)
parser.add_argument("--mode", choices=("raw", "processed"), default="raw")
parser.add_argument("--reads", type=int, default=10000)
parser.add_argument("--output", required=True)
args = parser.parse_args()
if args.reads < 100:
    parser.error("--reads must be at least 100")
cfg = load_config(args.config)
manifest = cfg["manifest"] if args.mode == "raw" else cfg["processed_manifest"]
rows = read_manifest(manifest)
report = []
for row in rows:
    for field, direction in (("fastq_1", "R1"), ("fastq_2", "R2")):
        if not row.get(field):
            continue
        iterator = fastq_records(row[field])
        try:
            records = list(itertools.islice(iterator, args.reads))
        finally:
            iterator.close()
        if not records:
            raise ValueError("Empty FASTQ: " + row[field])
        lengths = np.array([len(record[2]) for record in records], dtype=int)
        qualities = np.full((len(records), int(lengths.max())), np.nan, dtype=float)
        for index, record in enumerate(records):
            values = np.frombuffer(record[2].encode("ascii"), dtype=np.uint8).astype(float) - 33
            qualities[index, :len(values)] = values
        with np.errstate(all="ignore"):
            mean_q = np.nanmean(qualities, axis=0)
            q10 = np.nanpercentile(qualities, 10, axis=0)
            median_q = np.nanmedian(qualities, axis=0)
            q90 = np.nanpercentile(qualities, 90, axis=0)
        for position in range(qualities.shape[1]):
            observed = qualities[:, position]
            observed = observed[np.isfinite(observed)]
            if not len(observed):
                continue
            report.append({
                "sample_id": row["sample_id"], "study_id": row["study_id"],
                "group": row["group"], "run_accession": row["run_accession"],
                "mode": args.mode, "direction": direction, "position_1based": position + 1,
                "reads_observed": len(observed), "mean_phred": round(float(mean_q[position]), 4),
                "q10_phred": round(float(q10[position]), 2),
                "median_phred": round(float(median_q[position]), 2),
                "q90_phred": round(float(q90[position]), 2),
                "fraction_q30": round(float(np.mean(observed >= 30)), 6),
                "sample_records_examined": len(records),
                "sample_min_length": int(lengths.min()),
                "sample_median_length": float(statistics.median(lengths.tolist())),
                "sample_max_length": int(lengths.max()),
                "scope": "first_records_without_group_based_selection",
            })
        print("Quality summary", row["sample_id"], direction, len(records), flush=True)
write_tsv(args.output, report)
print("Saved", args.output, "rows", len(report))
