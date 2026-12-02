"""Build per-study primary-comparison manifests from the audited 142-library table."""
import csv
from pathlib import Path

SOURCE = Path("metadata/colon_142_archive_manifest.tsv")
OUT = Path("metadata/primary_by_study")
EXCLUDE_STUDIES = {"PRJNA1110050"}  # Its separately audited pilot manifest is retained.

with SOURCE.open(encoding="utf-8-sig", newline="") as handle:
    source_rows = list(csv.DictReader(handle, delimiter="\t"))

for study in sorted({r["project_accession"] for r in source_rows} - EXCLUDE_STUDIES):
    selected = [r for r in source_rows if r["project_accession"] == study and r["primary_include"] == "1"]
    if not selected:
        continue
    output = []
    for r in selected:
        urls = r["fastq_ftp"].split(";") if r["fastq_ftp"] else []
        md5s = r["fastq_md5"].split(";") if r["fastq_md5"] else []
        sizes = r["fastq_bytes"].split(";") if r["fastq_bytes"] else []
        if not (len(urls) == len(md5s) == len(sizes)) or len(urls) not in (1, 2):
            raise ValueError(f"Unexpected FASTQ fields for {r['run_accession']}")
        run = r["run_accession"]
        one_file = len(urls) == 1
        paths = [f"raw_data/{study}/{run}.fastq.gz"] if one_file else [
            f"raw_data/{study}/{run}_{end}.fastq.gz" for end in (1, 2)
        ]
        row = {
            "sample_id": run,
            "study_id": study,
            "group": r["primary_role"],
            "run_accession": run,
            "library_label_original": r["library_name"] or r["sample_alias"],
            "sample_alias_original": r["sample_alias"],
            "biosample": r["sample_accession"],
            "animal_id_verified": "",
            "layout_archived": r["layout_archived"],
            "instrument_archived": r["instrument_archived"],
            "file_count": str(len(urls)),
            "retrieved_at_utc": r["retrieved_at_utc"],
            "ena_source_url": r["ena_source_url"],
        }
        for end in (1, 2):
            idx = end - 1
            row[f"fastq_{end}"] = paths[idx] if idx < len(paths) else ""
            row[f"url_{end}"] = "https://" + urls[idx] if idx < len(urls) else ""
            row[f"md5_{end}"] = md5s[idx].lower() if idx < len(md5s) else ""
            row[f"bytes_{end}"] = sizes[idx] if idx < len(sizes) else ""
        output.append(row)
    destination = OUT / f"{study}_primary.tsv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(output)
    print(study, len(output), destination)
