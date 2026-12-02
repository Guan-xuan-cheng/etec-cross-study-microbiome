"""Independently recompute every study CLR effect and SE; report all maxima."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("analysis_dir")
p.add_argument("--counts", help="Optional analysis-specific raw genus-count table; defaults to the parent-directory primary input")
a = p.parse_args()
d = Path(a.analysis_dir)
counts = pd.read_csv(d / "clr_values.tsv", sep="\t", index_col=0)
meta = pd.read_csv(d / "primary_manifest_used.tsv", sep="\t", dtype=str)
effects = pd.read_csv(d / "logratio_effects.tsv", sep="\t")
reference = pd.read_csv(d / "reference_taxa.tsv", sep="\t")
raw_path = Path(a.counts) if a.counts else d.parent / "analysis_inputs_genus_counts.tsv"
raw = pd.read_csv(raw_path, sep="\t", index_col=0)
# Recompute CLR from raw counts rather than accepting the R clr_values file.
lc = np.log(raw.loc[reference.genus_id, meta.sample_id].astype(float) + 0.5)
clr = lc.sub(lc.mean(axis=0), axis=1)
if not np.allclose(clr.to_numpy(), counts.loc[clr.index, clr.columns].to_numpy(), atol=1e-10, rtol=0):
    raise ValueError("Independent CLR matrix does not match R output")
rows = []
for _, row in effects.iterrows():
    m = meta[meta.study_id.eq(row.study_id)]
    control = m.loc[m.group.eq("control"), "sample_id"]
    etec = m.loc[m.group.eq("ETEC"), "sample_id"]
    xc = clr.loc[row.genus_id, control].to_numpy(float)
    xe = clr.loc[row.genus_id, etec].to_numpy(float)
    effect = xe.mean() - xc.mean()
    variance = xe.var(ddof=1) / len(xe) + xc.var(ddof=1) / len(xc)
    se = np.sqrt(variance) if variance > 0 else np.nan
    rows.append((effect, se))
check = np.asarray(rows)
max_effect = np.nanmax(np.abs(check[:, 0] - effects.effect_ln_ratio.to_numpy(float)))
valid = np.isfinite(check[:, 1]) & np.isfinite(effects.se.to_numpy(float))
max_se = np.nanmax(np.abs(check[valid, 1] - effects.se.to_numpy(float)[valid]))
if max_effect > 1e-10 or max_se > 1e-10:
    raise ValueError(f"Independent check failed: effect {max_effect}; SE {max_se}")
result = pd.DataFrame({"metric": ["effects_checked", "maximum_absolute_effect_difference", "maximum_absolute_se_difference"],
                       "value": [len(effects), max_effect, max_se]})
result.to_csv(d / "independent_effect_verification.tsv", sep="\t", index=False)
example = effects.loc[effects.eligible_for_meta.astype(bool)].iloc[0]
print(result.to_string(index=False))
print("EXAMPLE_GENUS", example.genus_id)
print("EXAMPLE_STUDY", example.study_id)
print("EXAMPLE_EFFECT", example.effect_ln_ratio)
print("EXAMPLE_SE", example.se)
print("INDEPENDENT_VERIFICATION_OK")
