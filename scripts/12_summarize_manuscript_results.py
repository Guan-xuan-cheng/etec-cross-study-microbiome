"""Create manuscript tables and a numeric audit summary from realized outputs only."""
from pathlib import Path
import json
import re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results" / "meta_analysis"
COMM = ROOT / "results" / "community"
TABLES = ROOT / "tables"
TABLES.mkdir(exist_ok=True)
LABELS = {"PRJEB36303": "Li 2020", "PRJNA875031": "Nie 2024",
          "PRJNA1185907": "Miao 2024", "PRJNA1110050": "Du 2025"}

def genus_name(identifier):
    match = re.search(r"(?:^|\|)Genus=([^|]+)", str(identifier))
    return match.group(1) if match else str(identifier)

def plain_records(frame):
    return json.loads(frame.to_json(orient="records"))

sequence = pd.read_csv(ROOT / "results/qc/study_sequence_summary.tsv", sep="\t")
sequence.insert(0, "study", sequence.study_id.map(LABELS))
sequence["asv_length_range_bp"] = sequence.asv_length_min_bp.astype(str) + "–" + sequence.asv_length_max_bp.astype(str)
sequence["median_nonchimeric_fraction_percent"] = 100 * sequence.median_nonchimeric_fraction
sequence["minimum_nonchimeric_fraction_percent"] = 100 * sequence.minimum_nonchimeric_fraction
seq_columns = ["study", "study_id", "libraries", "nonchimeric_asvs", "bacterial_asvs",
               "genus_assigned_asvs", "assigned_genus_rows", "asv_length_range_bp",
               "nonchimeric_reads_total", "bacterial_reads_total", "genus_assigned_reads_total",
               "median_nonchimeric_fraction_percent", "minimum_nonchimeric_fraction_percent"]
sequence[seq_columns].to_csv(TABLES / "Table_2_sequence_summary.tsv", sep="\t", index=False)

primary = pd.read_csv(COMM / "meta_results_compact.tsv", sep="\t")
primary.to_csv(TABLES / "Table_3_clr_meta_results.tsv", sep="\t", index=False)
sensitivity = pd.read_csv(COMM / "sensitivity_summary.tsv", sep="\t")
sensitivity.to_csv(TABLES / "Table_4_sensitivity_summary.tsv", sep="\t", index=False)

analyses = {}
for key, directory in [("primary", BASE / "primary"),
                       ("exclude_Nie", BASE / "exclude_PRJNA875031"),
                       ("exclude_Du", BASE / "exclude_PRJNA1110050")]:
    meta = pd.read_csv(directory / "meta_results.tsv", sep="\t")
    effects = pd.read_csv(directory / "logratio_effects.tsv", sep="\t")
    ref = pd.read_csv(directory / "reference_taxa.tsv", sep="\t")
    estimated = meta[meta.status.eq("estimated")].copy()
    estimated["genus"] = estimated.genus_id.map(genus_name)
    counts = pd.read_csv(directory / "study_sample_counts.tsv", sep="\t")
    pseudo = pd.read_csv(directory / "pseudocount_sensitivity_meta.tsv", sep="\t")
    analyses[key] = {
        "samples": int(counts.control.sum() + counts.ETEC.sum()),
        "control_samples": int(counts.control.sum()),
        "ETEC_samples": int(counts.ETEC.sum()),
        "studies": int(len(counts)),
        "reference_genera": int(len(ref)),
        "estimable_genera": int(len(estimated)),
        "study_effects_checked": int(len(effects)),
        "BH_q_lt_0.05": int((estimated.q_BH < 0.05).sum()),
        "BY_q_lt_0.05": int((estimated.q_BY_sensitivity < 0.05).sum()),
        "adhoc_p_lt_0.05": int((estimated.p_adhoc < 0.05).sum()),
        "nominal_HKSJ_p_lt_0.05": int((estimated.p_hksj < 0.05).sum()),
        "minimum_BH_q": float(estimated.q_BH.min()),
        "median_I2_percent": float(estimated.I2.median()),
        "genera_I2_gt_50_percent": int((estimated.I2 > 50).sum()),
        "all_study_direction_agree": int(estimated.all_studies_direction_agree.astype(bool).sum()),
        "nominal_genera": plain_records(estimated.loc[estimated.p_hksj < 0.05,
            ["genus", "k", "effect_ln_ratio", "ci_low", "ci_high", "p_hksj", "q_BH", "tau2", "I2", "p_Q",
             "n_direction_agree", "p_adhoc"]].sort_values("p_hksj")),
        "smallest_q_genera": plain_records(estimated.nsmallest(8, "q_BH")[
            ["genus", "k", "effect_ln_ratio", "ci_low", "ci_high", "p_hksj", "q_BH", "q_BY_sensitivity",
             "tau2", "I2", "p_Q", "n_direction_agree", "p_adhoc"]]),
        "pseudocount_BH_q_lt_0.05": {str(pc): int((x.q_BH < 0.05).sum())
                                      for pc, x in pseudo[pseudo.status.eq("estimated")].groupby("pseudocount")},
    }

# Genus-matched comparisons for the four nominally significant primary genera.
primary_top = primary.loc[primary.p_hksj < 0.05, ["genus_id", "genus", "effect_ln_ratio"]]
comparison = {}
for key, directory in [("exclude_Nie", BASE / "exclude_PRJNA875031"),
                       ("exclude_Du", BASE / "exclude_PRJNA1110050")]:
    other = pd.read_csv(directory / "meta_results.tsv", sep="\t")
    other["genus"] = other.genus_id.map(genus_name)
    merged = primary_top.merge(other[["genus_id", "effect_ln_ratio", "ci_low", "ci_high", "p_hksj", "q_BH", "tau2", "I2"]],
                               on="genus_id", suffixes=("_primary", "_sensitivity"), how="left")
    comparison[key] = plain_records(merged)

alpha = pd.read_csv(COMM / "alpha_group_descriptives.tsv", sep="\t")
key = {
    "eligible_libraries": 61,
    "eligible_control": 31,
    "eligible_ETEC": 30,
    "shared_complete_lineage_genera_before_prevalence": 115,
    "analyses": analyses,
    "primary_nominal_genera_in_rebuilt_reference_sensitivities": comparison,
    "sensitivity_summary": plain_records(sensitivity),
    "alpha_group_descriptives": plain_records(alpha),
}
(COMM / "key_analysis_summary.json").write_text(json.dumps(key, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps({k: {x: v[x] for x in ["samples", "reference_genera", "estimable_genera", "BH_q_lt_0.05",
    "nominal_HKSJ_p_lt_0.05", "minimum_BH_q", "median_I2_percent", "genera_I2_gt_50_percent",
    "all_study_direction_agree", "pseudocount_BH_q_lt_0.05"]} for k, v in analyses.items()}, indent=2))
print("MANUSCRIPT_NUMERIC_TABLES_OK")
