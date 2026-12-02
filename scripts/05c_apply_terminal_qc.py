"""Apply prespecified technical QC thresholds; never examines treatment effects."""
from pathlib import Path
import argparse
import hashlib
import json
from datetime import datetime, timezone
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--minimum-bacterial-depth", type=int, required=True)
p.add_argument("--minimum-genus-depth", type=int, required=True)
p.add_argument("--minimum-bacterial-fraction", type=float, required=True)
p.add_argument("--decision-id", required=True)
a = p.parse_args()
if a.minimum_bacterial_depth < 1 or a.minimum_genus_depth < 1 or not 0 < a.minimum_bacterial_fraction <= 1:
    raise ValueError("Invalid QC thresholds")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/qc"
metrics_path = OUT / "terminal_qc_metrics.tsv"
manifest_path = ROOT / "metadata/primary_sample_manifest.tsv"
decision_path = ROOT / "metadata/decision_log.tsv"
metrics = pd.read_csv(metrics_path, sep="\t")
meta = pd.read_csv(manifest_path, sep="\t", dtype=str).fillna("")
decisions = pd.read_csv(decision_path, sep="\t", dtype=str).fillna("")
selected = decisions[decisions.decision_id.eq(a.decision_id) & decisions.status.str.startswith("Frozen")]
if len(selected) != 1 or not selected.group_effects_inspected.eq("no").all():
    raise ValueError("Freeze exactly one group-blind decision-log entry before applying QC")
for field, value in [("bacterial", a.minimum_bacterial_depth), ("genus", a.minimum_genus_depth)]:
    if str(value) not in selected.decision.iloc[0]:
        raise ValueError(f"Decision log does not contain the requested {field} threshold")
if f"{a.minimum_bacterial_fraction:.2f}" not in selected.decision.iloc[0] and f"{a.minimum_bacterial_fraction:.1f}" not in selected.decision.iloc[0]:
    raise ValueError("Decision log does not contain the requested bacterial fraction")
if not meta.qc_pass.eq("0").all() or not meta.qc_exclusion_reason.eq("pending_terminal_sequence_QC").all():
    raise ValueError("Manifest is not in the untouched pre-terminal-QC state")
if set(metrics.sample_id) != set(meta.sample_id) or len(metrics) != len(meta):
    raise ValueError("QC metrics and candidate manifest differ")
backup = ROOT / "metadata/primary_sample_manifest_pre_terminal_qc.tsv"
if backup.exists():
    raise ValueError("A pre-QC backup already exists; do not overwrite an earlier decision")
backup.write_text(manifest_path.read_text(encoding="utf-8"), encoding="utf-8")

m = meta.merge(metrics[["sample_id", "total_nonchim_reads", "total_bacterial_reads",
                       "assigned_genus_reads", "bacterial_fraction_of_nonchim"]],
               on="sample_id", validate="one_to_one")
reasons = []
for _, r in m.iterrows():
    failed = []
    if r.total_nonchim_reads <= 0:
        failed.append("zero_nonchim_reads")
    if r.total_bacterial_reads < a.minimum_bacterial_depth:
        failed.append(f"bacterial_depth_below_{a.minimum_bacterial_depth}")
    if r.assigned_genus_reads < a.minimum_genus_depth:
        failed.append(f"genus_assigned_depth_below_{a.minimum_genus_depth}")
    if pd.isna(r.bacterial_fraction_of_nonchim) or r.bacterial_fraction_of_nonchim < a.minimum_bacterial_fraction:
        failed.append(f"bacterial_fraction_below_{a.minimum_bacterial_fraction:.2f}")
    reasons.append(";".join(failed))
m["qc_exclusion_reason"] = reasons
m["qc_pass"] = m.qc_exclusion_reason.eq("").astype(int).astype(str)
m.loc[m.qc_pass.eq("1"), "qc_exclusion_reason"] = "none"
final = meta.drop(columns=["qc_pass", "qc_exclusion_reason"]).merge(
    m[["sample_id", "qc_pass", "qc_exclusion_reason"]], on="sample_id", validate="one_to_one")
final = final[["sample_id", "study_id", "experiment_id", "independent_unit_id", "group",
               "primary_include", "qc_pass", "run_accession", "library_label_original",
               "biosample", "animal_id_verified", "unit_mapping_basis", "qc_exclusion_reason", "notes"]]
final.to_csv(manifest_path, sep="\t", index=False)
metrics.merge(final[["sample_id", "qc_pass", "qc_exclusion_reason"]], on="sample_id", validate="one_to_one").to_csv(
    OUT / "terminal_qc_decisions.tsv", sep="\t", index=False)
counts = final.groupby(["study_id", "group", "qc_pass"]).size().unstack(fill_value=0).reset_index()
counts.to_csv(OUT / "terminal_qc_group_counts.tsv", sep="\t", index=False)
parameters = {
    "decision_id": a.decision_id,
    "minimum_bacterial_depth": a.minimum_bacterial_depth,
    "minimum_genus_assigned_depth": a.minimum_genus_depth,
    "minimum_bacterial_fraction_of_nonchimeric": a.minimum_bacterial_fraction,
    "zero_nonchimeric_allowed": False,
    "treatment_effects_inspected_before_threshold_freeze": False,
    "source_metrics_md5": hashlib.md5(metrics_path.read_bytes()).hexdigest(),
    "pre_qc_manifest_md5": hashlib.md5(backup.read_bytes()).hexdigest(),
    "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
}
(OUT / "terminal_qc_parameters.json").write_text(json.dumps(parameters, indent=2), encoding="utf-8")
print(counts.to_string(index=False))
print("TERMINAL_QC_APPLIED", int(final.qc_pass.astype(int).sum()), "of", len(final), "candidate libraries approved")
