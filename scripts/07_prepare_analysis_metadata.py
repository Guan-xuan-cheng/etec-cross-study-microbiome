#!/usr/bin/env python3
"""Build the available-library primary manifest before sequence-QC approval.

This script does not assign qc_pass=1. Terminal bacterial-depth and read-retention
review must be recorded separately before statistical analysis.
"""
from pathlib import Path
import csv
import re

ROOT = Path(__file__).resolve().parents[1]
STUDIES = {
    "PRJEB36303": {
        "manifest": "metadata/primary_by_study/PRJEB36303_primary.tsv",
        "experiment_id": "Li_2020_PRJEB36303",
        "unit_prefix": "Li_colonic_library_",
        "basis": "One terminal colonic library per numbered individually housed pig; original NC/PC labels were harmonized to control/ETEC.",
        "note": "Library labels colonic61-colonic80 are archive sample labels and are used as unit keys, not renumbered as biological evidence.",
    },
    "PRJNA875031": {
        "manifest": "metadata/primary_by_study/PRJNA875031_primary.tsv",
        "experiment_id": "Nie_2024_PRJNA875031",
        "unit_prefix": "Nie_replicate_",
        "basis": "Original article states that each replicate (n=8) was the experimental unit and one piglet was selected from each replicate for terminal sampling; CO.CT/CO.ETEC numbers map to replicate keys.",
        "note": "The independent unit is the original replicate, not the sequencing run or an inferred animal number.",
    },
    "PRJNA1185907": {
        "manifest": "metadata/primary_by_study/PRJNA1185907_primary.tsv",
        "experiment_id": "Miao_2024_PRJNA1185907",
        "unit_prefix": "Miao_cage_",
        "basis": "Original article describes individual cages and seven terminal samples per CON/ECON group; CON/ECON numbers map to cage-level sample keys.",
        "note": "Only the day-24 terminal control and ETEC-challenged groups are included.",
    },
    "PRJNA1110050": {
        "manifest": "metadata/pilot_manifest_qc_available.tsv",
        "experiment_id": "Du_2025_PRJNA1110050",
        "unit_prefix": "Du_management_library_",
        "basis": "One available terminal library per distinct BD+Saline or BD+ETEC management number; the article reports six animals per treatment, but archive BioSample IDs are shared and pen-level independence is not fully recoverable.",
        "note": "Management numbers are analysis keys, not verified original animal IDs. SRR29048627 is absent because its R2 download was invalid; R1-only substitution was not allowed.",
    },
}


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def unit_number(study, row):
    label = row["library_label_original"]
    if study == "PRJEB36303":
        match = re.fullmatch(r"colonic(\d+)", label)
    elif study == "PRJNA875031":
        match = re.fullmatch(r"CO\.(?:CT|ETEC)(\d+)", label)
    elif study == "PRJNA1185907":
        match = re.fullmatch(r"(?:CON|ECON)-(\d+)", label)
    else:
        match = re.fullmatch(r"BD\+(?:Saline|ETEC) (\d+)", label)
    if not match:
        raise ValueError(f"Unrecognized library label for {study}: {label}")
    return match.group(1)


rows = []
for study, spec in STUDIES.items():
    source = read_tsv(ROOT / spec["manifest"])
    for row in source:
        number = unit_number(study, row)
        rows.append({
            "sample_id": row["sample_id"],
            "study_id": study,
            "experiment_id": spec["experiment_id"],
            "independent_unit_id": spec["unit_prefix"] + row["group"] + "_" + number,
            "group": row["group"],
            "primary_include": "1",
            "qc_pass": "0",
            "run_accession": row["run_accession"],
            "library_label_original": row["library_label_original"],
            "biosample": row["biosample"],
            "animal_id_verified": row.get("animal_id_verified", ""),
            "unit_mapping_basis": spec["basis"],
            "qc_exclusion_reason": "pending_terminal_sequence_QC",
            "notes": spec["note"],
        })

if len(rows) != 61:
    raise ValueError(f"Expected 61 available candidate libraries, found {len(rows)}")
keys = [(r["study_id"], r["independent_unit_id"]) for r in rows]
if len(keys) != len(set(keys)):
    raise ValueError("Duplicate study/unit keys")
for study in STUDIES:
    subset = [r for r in rows if r["study_id"] == study]
    if set(r["group"] for r in subset) != {"control", "ETEC"}:
        raise ValueError(f"Missing primary contrast in {study}")

out = ROOT / "metadata" / "primary_sample_manifest.tsv"
fields = list(rows[0])
with out.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print(f"Saved {out.relative_to(ROOT)} with {len(rows)} available libraries; all qc_pass=0 pending terminal QC.")
