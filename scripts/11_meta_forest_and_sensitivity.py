"""Create a reproducibility forest figure and numerical sensitivity summaries."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/meta_analysis"
OUT = ROOT / "results/community"
FIG = ROOT / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(exist_ok=True)
STUDIES = ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]
LABELS = {"PRJEB36303": "Li 2020", "PRJNA875031": "Nie 2024",
          "PRJNA1185907": "Miao 2024", "PRJNA1110050": "Du 2025"}

def genus_name(identifier):
    match = re.search(r"(?:^|\|)Genus=([^|]+)", str(identifier))
    return match.group(1) if match else str(identifier)

primary = pd.read_csv(BASE / "primary/meta_results.tsv", sep="\t")
effects = pd.read_csv(BASE / "primary/logratio_effects.tsv", sep="\t")
estimated = primary[primary.status.eq("estimated")].copy()
if estimated.empty:
    raise ValueError("No estimable genus meta-analysis")
estimated["genus"] = estimated.genus_id.map(genus_name)
compact_columns = ["genus_id", "genus", "k", "effect_ln_ratio", "se", "ci_low", "ci_high",
                   "p_hksj", "q_BH", "q_BY_sensitivity", "tau2", "I2", "p_Q",
                   "n_direction_agree", "all_studies_direction_agree",
                   "ci_low_adhoc", "ci_high_adhoc", "p_adhoc"]
estimated[compact_columns].to_csv(OUT / "meta_results_compact.tsv", sep="\t", index=False)

selected = estimated.nsmallest(min(8, len(estimated)), "q_BH").copy()
selected = selected.iloc[::-1]
fig, axes = plt.subplots(2, 4, figsize=(18, 9))
if len(selected) == 1:
    axes = np.array([[axes.item(), None], [None, None]], dtype=object)
for ax, (_, row) in zip(axes.flat, selected.iterrows()):
    d = effects[(effects.genus_id.eq(row.genus_id)) & effects.eligible_for_meta & np.isfinite(effects.se)].copy()
    d["study_id"] = pd.Categorical(d.study_id, categories=STUDIES, ordered=True)
    d = d.sort_values("study_id")
    ys = np.arange(len(d), 0, -1)
    ax.errorbar(d.effect_ln_ratio, ys,
                xerr=[d.effect_ln_ratio - d.ci_low, d.ci_high - d.effect_ln_ratio],
                fmt="o", color="#315A75", ecolor="#315A75", capsize=3)
    ax.errorbar(row.effect_ln_ratio, 0,
                xerr=[[row.effect_ln_ratio-row.ci_low], [row.ci_high-row.effect_ln_ratio]],
                fmt="D", color="#B45136", ecolor="#B45136", capsize=3)
    ax.axvline(0, color="#777777", ls="--", lw=.8)
    ax.set_yticks(list(ys) + [0], [LABELS[s] for s in d.study_id] + ["REML / HKSJ"])
    ax.set_title(f"{row.genus}\nBH q = {row.q_BH:.3g}; $I^2$ = {row.I2:.1f}%", fontsize=10)
    ax.set_xlabel("CLR mean difference\n(ETEC − control)")
    ax.grid(axis="x", alpha=.15)
for ax in list(axes.flat)[len(selected):]:
    ax.axis("off")
fig.suptitle(f"Study-specific and pooled genus effects: {len(selected)} genera with the smallest BH-adjusted values")
fig.tight_layout(rect=[0, 0, 1, .96])
fig.savefig(FIG / "Figure_4_genus_meta_forest.png", dpi=320, bbox_inches="tight")
fig.savefig(FIG / "Figure_4_genus_meta_forest.pdf", bbox_inches="tight")
plt.close(fig)

summary = []
for pseudocount in [0.1, 1.0]:
    path = BASE / "primary/pseudocount_sensitivity_meta.tsv"
    sens = pd.read_csv(path, sep="\t")
    sens = sens[sens.pseudocount.eq(pseudocount) & sens.status.eq("estimated")]
    both = estimated[["genus_id", "effect_ln_ratio"]].merge(
        sens[["genus_id", "effect_ln_ratio"]], on="genus_id", suffixes=("_primary", "_sensitivity"))
    summary.append({"analysis": f"pseudocount_{pseudocount}", "shared_estimated_genera": len(both),
                    "direction_concordance": np.mean(np.sign(both.effect_ln_ratio_primary) == np.sign(both.effect_ln_ratio_sensitivity)),
                    "median_absolute_effect_change": np.median(np.abs(both.effect_ln_ratio_primary-both.effect_ln_ratio_sensitivity)),
                    "spearman_effect_correlation": spearmanr(both.effect_ln_ratio_primary, both.effect_ln_ratio_sensitivity).statistic})
for excluded_study, short_name in [("PRJNA875031", "Nie"), ("PRJNA1110050", "Du")]:
    exclude = BASE / f"exclude_{excluded_study}/meta_results.tsv"
    if not exclude.exists():
        continue
    sens = pd.read_csv(exclude, sep="\t")
    sens = sens[sens.status.eq("estimated")]
    both = estimated[["genus_id", "effect_ln_ratio"]].merge(
        sens[["genus_id", "effect_ln_ratio"]], on="genus_id", suffixes=("_primary", "_sensitivity"))
    summary.append({"analysis": f"exclude_{short_name}_rebuilt_reference", "shared_estimated_genera": len(both),
                    "direction_concordance": np.mean(np.sign(both.effect_ln_ratio_primary) == np.sign(both.effect_ln_ratio_sensitivity)),
                    "median_absolute_effect_change": np.median(np.abs(both.effect_ln_ratio_primary-both.effect_ln_ratio_sensitivity)),
                    "spearman_effect_correlation": spearmanr(both.effect_ln_ratio_primary, both.effect_ln_ratio_sensitivity).statistic})
    both["direction_concordant"] = np.sign(both.effect_ln_ratio_primary) == np.sign(both.effect_ln_ratio_sensitivity)
    both.to_csv(OUT / f"exclude_{short_name}_effect_comparison.tsv", sep="\t", index=False)
pd.DataFrame(summary).to_csv(OUT / "sensitivity_summary.tsv", sep="\t", index=False)
print("META_FIGURES_AND_SENSITIVITY_OK", len(estimated), "estimable genera")
