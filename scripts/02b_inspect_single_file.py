"""Inspect one-FASTQ-per-run libraries without assuming single or interleaved layout."""
import argparse
import itertools
import re
import statistics
from pathlib import Path
from pig_io import read_manifest, load_config, write_tsv, fastq_records, primer_regex

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--manifest", required=True)
parser.add_argument("--config", required=True)
parser.add_argument("--reads", type=int, default=10000)
parser.add_argument("--output", required=True)
args = parser.parse_args()
if args.reads < 2:
    parser.error("--reads must be at least 2")
cfg = load_config(args.config)
fwd = primer_regex(cfg["forward_primer"])
rev = primer_regex(cfg["reverse_primer"])
complement = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
rev_rc = cfg["reverse_primer"].translate(complement)[::-1]
rev_rc_regex = re.compile("".join({"A":"A","C":"C","G":"G","T":"T","R":"[AG]","Y":"[CT]","S":"[CG]","W":"[AT]","K":"[GT]","M":"[AC]","B":"[CGT]","D":"[AGT]","H":"[ACT]","V":"[ACG]","N":"[ACGT]"}[c] for c in rev_rc) + "$")

def root_id(header):
    token = header.split()[0].removeprefix("@")
    return re.sub(r"(?:/|\.)[12]$", "", token)

rows = read_manifest(args.manifest)
report = []
for row in rows:
    path = row["fastq_1"]
    records = []
    iterator = fastq_records(path)
    try:
        for rec in itertools.islice(iterator, args.reads):
            records.append(rec)
    finally:
        iterator.close()
    if len(records) < 2:
        raise ValueError("Insufficient FASTQ records: " + path)
    lengths = [len(r[1]) for r in records]
    qmeans = [statistics.mean(ord(x) - 33 for x in r[2]) for r in records]
    pair_total = len(records) // 2
    pair_matches = sum(root_id(records[i][0]) == root_id(records[i + 1][0]) for i in range(0, 2 * pair_total, 2))
    odd = records[0::2]
    even = records[1::2]
    fraction = lambda numerator, denominator: round(numerator / denominator, 6) if denominator else ""
    report.append({
        "sample_id": row["sample_id"], "study_id": row["study_id"], "group": row["group"],
        "layout_archived": row.get("layout_archived", ""), "records_examined": len(records),
        "min_length": min(lengths), "median_length": statistics.median(lengths), "max_length": max(lengths),
        "mean_phred_sampled": round(statistics.mean(qmeans), 3),
        "first_header": records[0][0], "second_header": records[1][0],
        "adjacent_pair_root_matches": pair_matches, "adjacent_pair_root_match_fraction": fraction(pair_matches, pair_total),
        "odd_record_median_length": statistics.median([len(r[1]) for r in odd]),
        "even_record_median_length": statistics.median([len(r[1]) for r in even]),
        "forward_start_all_fraction": fraction(sum(bool(fwd.match(r[1].upper())) for r in records), len(records)),
        "reverse_start_all_fraction": fraction(sum(bool(rev.match(r[1].upper())) for r in records), len(records)),
        "reverse_complement_reverse_end_all_fraction": fraction(sum(bool(rev_rc_regex.search(r[1].upper())) for r in records), len(records)),
        "forward_start_odd_fraction": fraction(sum(bool(fwd.match(r[1].upper())) for r in odd), len(odd)),
        "reverse_start_even_fraction": fraction(sum(bool(rev.match(r[1].upper())) for r in even), len(even)),
        "scope": f"first_up_to_{args.reads}_records_single_file_layout_not_assumed",
    })
write_tsv(args.output, report)
print("Saved", args.output)
print("Adjacent matching read roots support but do not alone prove interleaving; inspect headers, lengths and primer orientation together.")
