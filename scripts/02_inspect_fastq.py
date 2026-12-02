"""Sample FASTQ structure and exact IUPAC primer starts; no automatic trimming decision."""
import argparse
import itertools
import statistics
from pathlib import Path
from pig_io import read_manifest, load_config, write_tsv, fastq_records, read_id, primer_regex

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--manifest", default="metadata/pilot_manifest.tsv")
p.add_argument("--config", default="config/pilot.json")
p.add_argument("--reads", type=int, default=10000)
p.add_argument("--output", default="qc/fastq_structure.tsv")
a = p.parse_args()
if a.reads <= 0:
    p.error("--reads must be positive")
cfg = load_config(a.config)
primers = [primer_regex(cfg["forward_primer"]),primer_regex(cfg["reverse_primer"])]
rows = read_manifest(a.manifest)
report = []
for row in rows:
    its = [fastq_records(row[f"fastq_{end}"]) for end in (1,2)]
    lengths, qmeans, matches = [[],[]], [[],[]], [0,0]
    mismatch = 0
    count = 0
    try:
        paired = itertools.islice(itertools.zip_longest(*its), a.reads)
        for pair in paired:
            if any(x is None for x in pair):
                raise ValueError("R1/R2 contain different numbers of records in inspected region")
            count += 1
            if read_id(pair[0][0]) != read_id(pair[1][0]):
                mismatch += 1
            for k,(_,seq,qual) in enumerate(pair):
                lengths[k].append(len(seq))
                qmeans[k].append(statistics.mean(ord(x)-33 for x in qual))
                matches[k] += bool(primers[k].match(seq.upper()))
    finally:
        for it in its:
            it.close()
    if not count:
        raise ValueError("No FASTQ records: " + row["sample_id"])
    for k in range(2):
        report.append(dict(sample_id=row["sample_id"],group=row["group"],end=k+1,records_examined=count,min_length=min(lengths[k]),median_length=statistics.median(lengths[k]),max_length=max(lengths[k]),mean_phred_sampled=round(statistics.mean(qmeans[k]),2),primer_exact_start_count=matches[k],primer_exact_start_fraction=round(matches[k]/count,4),paired_id_mismatches=mismatch,scope=f"first_up_to_{a.reads}_pairs"))
write_tsv(a.output,report)
print("Saved",a.output)
print("This samples the beginning of each FASTQ. Exact primer non-matches do not establish that primers were already removed.")
if any(r["paired_id_mismatches"] for r in report):
    raise SystemExit("STOP: at least one sample has unmatched IDs. Inspect header conventions and pairing before processing.")
