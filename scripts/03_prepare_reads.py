"""Prepare paired reads only after explicit review of primer location and previous processing."""
import argparse
import json
import subprocess
from pathlib import Path
from pig_io import read_manifest, load_config, write_tsv, primer_regex, md5_file

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("config", nargs="?", default="config/pilot.json")
a = p.parse_args()
cfg = load_config(a.config)
if cfg.get("read_layout") != "paired":
    raise SystemExit("This pilot script accepts confirmed separate R1/R2 paired files only.")
if cfg.get("primers_reviewed") is not True or not cfg.get("primer_evidence", "").strip():
    raise SystemExit("STOP: review raw structure, primer matching and quality; then record primer_evidence and primers_reviewed=true.")
action = cfg.get("primer_action")
if action not in ("trim", "already_removed"):
    raise SystemExit("STOP: primer_action must be trim or already_removed after evidence review.")
rows = read_manifest(cfg["manifest"])
if {row["study_id"] for row in rows} != {cfg.get("study_id")}:
    raise SystemExit("STOP: manifest study_id must match config.study_id.")
manifest_md5=md5_file(cfg["manifest"])
prep_dir=cfg.get("prepared_dir","trimmed")
prep_key="|".join([action,cfg["forward_primer"],cfg["reverse_primer"],prep_dir])
prepared=[]
for row in rows:
    row = dict(row)
    if action == "trim":
        for field in ("forward_primer", "reverse_primer"):
            primer_regex(cfg[field])
        sid = row["sample_id"]
        fwd, rev = Path(prep_dir)/f"{sid}_1.fastq.gz",Path(prep_dir)/f"{sid}_2.fastq.gz"
        for dest in (fwd,rev):
            dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists():
                raise SystemExit(f"Output already exists: {dest}. Archive an earlier processing run before creating a new one.")
        log = Path("logs")/f"cutadapt_{sid}.txt"
        jlog = Path("logs")/f"cutadapt_{sid}.json"
        log.parent.mkdir(exist_ok=True)
        cmd=["cutadapt","-j",str(cfg.get("threads",2)),"-g","^"+cfg["forward_primer"],"-G","^"+cfg["reverse_primer"],"--discard-untrimmed","--pair-filter=any","--json",str(jlog),"-o",str(fwd),"-p",str(rev),row["fastq_1"],row["fastq_2"]]
        print("Preparing",sid,flush=True)
        with log.open("w",encoding="utf-8") as f:
            f.write("Command arguments: "+json.dumps(cmd)+"\n")
            f.flush()
            subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
        row["fastq_1"],row["fastq_2"]=str(fwd),str(rev)
    else:
        # Stream and validate EVERY record and read-name pair without creating altered reads.
        # This is platform-independent and avoids sending two outputs to /dev/null on Windows.
        import itertools
        from pig_io import fastq_records, read_id
        sid = row["sample_id"]
        log = Path("logs") / f"pair_validation_{sid}.json"
        log.parent.mkdir(exist_ok=True)
        count = 0
        sentinel = object()
        left, right = fastq_records(row["fastq_1"]), fastq_records(row["fastq_2"])
        try:
            for first, second in itertools.zip_longest(left, right, fillvalue=sentinel):
                if first is sentinel or second is sentinel:
                    raise ValueError(f"Unequal paired FASTQ record counts: {sid}")
                count += 1
                if read_id(first[0]) != read_id(second[0]):
                    raise ValueError(f"Paired read ID mismatch at record {count}: {sid}")
        finally:
            left.close()
            right.close()
        if count == 0:
            raise ValueError(f"No paired records: {sid}")
        log.write_text(json.dumps({"sample_id": sid, "paired_records": count,
                                   "id_mismatches": 0, "fastq_structure": "passed",
                                   "method": "streaming_python_full_record_validation"}, indent=2), encoding="utf-8")
    # Keep raw URL/MD5 as archive provenance; they do not describe the processed bytes.
    row["input_processing"] = action
    row["archive_md5_scope"] = "original_ENA_files_only"
    row["pair_validation_scope"] = "all_records_cutadapt_passed" if action == "trim" else "all_records_python_pair_passed"
    row["source_manifest_md5"] = manifest_md5
    row["preparation_key"] = prep_key
    row["processed_md5_1"] = md5_file(row["fastq_1"])
    row["processed_md5_2"] = md5_file(row["fastq_2"])
    prepared.append(row)
write_tsv(cfg["processed_manifest"],prepared)
print("Saved",cfg["processed_manifest"])
print("Next inspect processed FASTQ and quality profiles. Do not start DADA2 with unreviewed truncation lengths.")
