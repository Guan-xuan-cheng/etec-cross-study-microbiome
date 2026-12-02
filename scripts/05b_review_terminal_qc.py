"""Collate technical QC metrics after DADA2 and taxonomy, without treatment tests.

This script does not approve samples or alter thresholds. It creates one complete
per-library audit and study-level technical summaries for group-blind review.
"""
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STUDIES = ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]
OUT = ROOT / "results" / "qc"
OUT.mkdir(parents=True, exist_ok=True)
manifest = pd.read_csv(ROOT / "metadata/primary_sample_manifest.tsv", sep="\t", dtype=str).fillna("")
rows = []
for study in STUDIES:
    tax_path = ROOT / f"results/{study}/taxonomy/sample_taxonomy_tracking.tsv"
    read_path = ROOT / f"results/{study}/dada2/read_tracking.tsv"
    tax = pd.read_csv(tax_path, sep="\t")
    reads = pd.read_csv(read_path, sep="\t")
    key = ["sample_id", "study_id", "group"]
    if tax.sample_id.duplicated().any() or reads.sample_id.duplicated().any():
        raise ValueError(f"Duplicate sample IDs: {study}")
    if set(tax.sample_id) != set(reads.sample_id):
        raise ValueError(f"Read/taxonomy sample mismatch: {study}")
    merged = reads.merge(tax.drop(columns=["study_id", "group"]), on="sample_id", validate="one_to_one")
    expected = manifest.loc[manifest.study_id.eq(study), "sample_id"]
    if set(merged.sample_id) != set(expected):
        raise ValueError(f"Candidate manifest mismatch: {study}")
    merged["bacterial_fraction_of_nonchim"] = merged.total_bacterial_reads / merged.total_nonchim_reads.replace(0, np.nan)
    merged["genus_fraction_of_nonchim"] = merged.assigned_genus_reads / merged.total_nonchim_reads.replace(0, np.nan)
    rows.append(merged)
metrics = pd.concat(rows, ignore_index=True)
if len(metrics) != len(manifest) or metrics.sample_id.duplicated().any():
    raise ValueError("Terminal QC table does not match the candidate manifest")
metrics["processed_input"] = metrics["input_processed_reads"].combine_first(metrics["input_processed_pairs"])
metrics.to_csv(OUT / "terminal_qc_metrics.tsv", sep="\t", index=False)

# Study summaries deliberately omit treatment-group contrasts.
summary = metrics.groupby("study_id", sort=False).agg(
    libraries=("sample_id", "size"),
    processed_input_median=("processed_input", "median"),
    processed_input_min=("processed_input", "min"),
    nonchim_median=("nonchim_pairs", "median"),
    nonchim_min=("nonchim_pairs", "min"),
    nonchim_retention_median=("nonchim_fraction_of_processed", "median"),
    nonchim_retention_min=("nonchim_fraction_of_processed", "min"),
    bacterial_depth_median=("total_bacterial_reads", "median"),
    bacterial_depth_min=("total_bacterial_reads", "min"),
    genus_depth_median=("assigned_genus_reads", "median"),
    genus_depth_min=("assigned_genus_reads", "min"),
    bacterial_fraction_median=("bacterial_fraction_of_nonchim", "median"),
    bacterial_fraction_min=("bacterial_fraction_of_nonchim", "min"),
    genus_assignment_fraction_median=("genus_assignment_fraction_of_bacterial", "median"),
    genus_assignment_fraction_min=("genus_assignment_fraction_of_bacterial", "min"),
).reset_index()
summary.to_csv(OUT / "terminal_qc_study_summary.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
print("TERMINAL_QC_REVIEW_TABLES_OK", len(metrics), "libraries; no samples approved")
