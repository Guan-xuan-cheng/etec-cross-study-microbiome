"""Summarize realized ASV, length, taxonomy and read outputs by study."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STUDIES = ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]
rows = []
for study in STUDIES:
    base = ROOT / f"results/{study}"
    key = pd.read_csv(base / "dada2/asv_key.tsv", sep="\t")
    lengths = pd.read_csv(base / "dada2/nonchim_sequence_length_distribution.tsv", sep="\t")
    tax = pd.read_csv(base / "dada2/../taxonomy/asv_taxonomy.tsv", sep="\t")
    genus = pd.read_csv(base / "taxonomy/genus_taxonomy.tsv", sep="\t")
    reads = pd.read_csv(base / "dada2/read_tracking.tsv", sep="\t")
    tracking = pd.read_csv(base / "taxonomy/sample_taxonomy_tracking.tsv", sep="\t")
    if len(key) != len(tax) or set(key.asv_id) != set(tax.asv_id):
        raise ValueError(f"ASV/taxonomy mismatch: {study}")
    bacterial = tax.included_bacterial.astype(str).str.lower().eq("true")
    genus_assigned = tax.included_genus.astype(str).str.lower().eq("true")
    dominant = lengths.loc[lengths.read_count.idxmax()]
    rows.append({
        "study_id": study,
        "libraries": len(reads),
        "nonchimeric_asvs": len(key),
        "bacterial_asvs": int(bacterial.sum()),
        "genus_assigned_asvs": int(genus_assigned.sum()),
        "assigned_genus_rows": len(genus),
        "asv_length_min_bp": int(key.length_bp.min()),
        "asv_length_max_bp": int(key.length_bp.max()),
        "dominant_asv_length_bp": int(dominant.length_bp),
        "dominant_length_read_fraction": float(dominant.read_count / lengths.read_count.sum()),
        "nonchimeric_reads_total": int(reads.nonchim_pairs.sum()),
        "bacterial_reads_total": int(tracking.total_bacterial_reads.sum()),
        "genus_assigned_reads_total": int(tracking.assigned_genus_reads.sum()),
        "median_nonchimeric_fraction": float(reads.nonchim_fraction_of_processed.median()),
        "minimum_nonchimeric_fraction": float(reads.nonchim_fraction_of_processed.min()),
    })
out = ROOT / "results/qc"
out.mkdir(parents=True, exist_ok=True)
result = pd.DataFrame(rows)
result.to_csv(out / "study_sequence_summary.tsv", sep="\t", index=False)
print(result.to_string(index=False))
print("SEQUENCE_OUTPUT_SUMMARY_OK")
