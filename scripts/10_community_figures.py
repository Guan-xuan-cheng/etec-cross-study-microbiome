"""Generate unrarefied community summaries and descriptive study-level figures.

Run only after terminal QC and taxonomy. Alpha/beta summaries are descriptive;
no unrestricted permutation or cross-amplicon ASV pooling is performed.
"""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.spatial.distance import pdist, squareform

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "community"
FIG = ROOT / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(exist_ok=True)
STUDIES = ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]
LABELS = {"PRJEB36303": "Li 2020", "PRJNA875031": "Nie 2024",
          "PRJNA1185907": "Miao 2024", "PRJNA1110050": "Du 2025"}
COLORS = {"control": "#167C80", "ETEC": "#C65D3B"}
meta = pd.read_csv(ROOT / "metadata/primary_sample_manifest.tsv", sep="\t", dtype=str).fillna("")
approved = meta[(meta.qc_pass == "1") & (meta.primary_include == "1")].copy()
if set(approved.study_id) != set(STUDIES):
    raise ValueError("This figure workflow requires all four QC-approved studies")

def genus_name(identifier):
    match = re.search(r"(?:^|\|)Genus=([^|]+)", identifier)
    return match.group(1) if match else identifier

def save_figure(fig, stem):
    fig.savefig(FIG / f"{stem}.png", dpi=320, bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)

def bray_pcoa(proportions):
    distance = squareform(pdist(proportions, metric="braycurtis"))
    n = distance.shape[0]
    center = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * center @ (distance ** 2) @ center
    eigenvalues, eigenvectors = np.linalg.eigh(gram)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]
    positive = eigenvalues[eigenvalues > 0]
    coords = eigenvectors[:, :2] * np.sqrt(np.maximum(eigenvalues[:2], 0))
    explained = eigenvalues[:2] / positive.sum() if positive.size else np.repeat(np.nan, 2)
    return coords, explained, distance

alpha_rows = []
pcoa_rows = []
pcoa_distances = []
for study in STUDIES:
    m = approved[approved.study_id.eq(study)]
    ids = m.sample_id.tolist()
    asv = pd.read_csv(ROOT / f"results/{study}/taxonomy/bacterial_asv_counts.tsv", sep="\t", index_col=0)[ids]
    if asv.sum().le(0).any():
        raise ValueError(f"Zero bacterial ASV depth: {study}")
    for sample in ids:
        counts = asv[sample].to_numpy(float)
        p = counts[counts > 0] / counts.sum()
        shannon = float(-(p * np.log(p)).sum())
        richness = int(len(p))
        alpha_rows.append({"sample_id": sample, "study_id": study,
                           "group": m.loc[m.sample_id.eq(sample), "group"].iloc[0],
                           "bacterial_asv_depth": int(counts.sum()), "observed_bacterial_asvs": richness,
                           "shannon": shannon, "inverse_simpson": float(1 / (p ** 2).sum()),
                           "pielou_evenness": shannon / np.log(richness) if richness > 1 else np.nan})
    genus = pd.read_csv(ROOT / f"results/{study}/taxonomy/genus_relative_to_total_bacterial.tsv", sep="\t", index_col=0)[ids]
    prop = genus.T.fillna(0).to_numpy(float)
    coords, explained, distance = bray_pcoa(prop)
    for i, sample in enumerate(ids):
        pcoa_rows.append({"sample_id": sample, "study_id": study,
                          "group": m.loc[m.sample_id.eq(sample), "group"].iloc[0],
                          "PCoA1": coords[i, 0], "PCoA2": coords[i, 1],
                          "axis1_fraction": explained[0], "axis2_fraction": explained[1]})
    pcoa_distances.append(pd.DataFrame(distance, index=ids, columns=ids).assign(study_id=study))

alpha = pd.DataFrame(alpha_rows)
pcoa = pd.DataFrame(pcoa_rows)
alpha.to_csv(OUT / "unrarefied_alpha_diversity.tsv", sep="\t", index=False)
pcoa.to_csv(OUT / "within_study_bray_pcoa.tsv", sep="\t", index=False)
alpha.groupby(["study_id", "group"]).agg(n=("sample_id", "size"),
    shannon_median=("shannon", "median"), shannon_q1=("shannon", lambda x: x.quantile(.25)),
    shannon_q3=("shannon", lambda x: x.quantile(.75)),
    observed_asv_median=("observed_bacterial_asvs", "median"),
    bacterial_depth_median=("bacterial_asv_depth", "median")).reset_index().to_csv(
    OUT / "alpha_group_descriptives.tsv", sep="\t", index=False)

fig, axes = plt.subplots(2, 4, figsize=(17, 8))
for j, study in enumerate(STUDIES):
    a = alpha[alpha.study_id.eq(study)]
    for pos, group in enumerate(["control", "ETEC"]):
        values = a.loc[a.group.eq(group), "shannon"].to_numpy()
        axes[0, j].boxplot(values, positions=[pos], widths=.5, showfliers=False,
                           medianprops={"color": "black"}, boxprops={"color": COLORS[group]},
                           whiskerprops={"color": COLORS[group]}, capprops={"color": COLORS[group]})
        jitter = np.linspace(-.10, .10, len(values)) if len(values) > 1 else [0]
        axes[0, j].scatter(np.full(len(values), pos) + jitter, values, s=22,
                           color=COLORS[group], alpha=.85, edgecolor="white", linewidth=.3)
    axes[0, j].set_xticks([0, 1], ["Control", "ETEC"])
    axes[0, j].set_title(LABELS[study])
    if j == 0: axes[0, j].set_ylabel("Shannon diversity (unrarefied bacterial ASVs)")
    p = pcoa[pcoa.study_id.eq(study)]
    for group in ["control", "ETEC"]:
        q = p[p.group.eq(group)]
        axes[1, j].scatter(q.PCoA1, q.PCoA2, s=30, label=group, color=COLORS[group], alpha=.85)
    axes[1, j].axhline(0, color="#DDDDDD", lw=.6)
    axes[1, j].axvline(0, color="#DDDDDD", lw=.6)
    axes[1, j].set_xlabel(f"PCoA1 ({100*p.axis1_fraction.iloc[0]:.1f}%)")
    axes[1, j].set_ylabel(f"PCoA2 ({100*p.axis2_fraction.iloc[0]:.1f}%)")
axes[1, 3].legend(frameon=False, loc="best")
fig.suptitle("Within-study alpha diversity and Bray–Curtis ordination; ordination is descriptive", y=1.01)
fig.tight_layout()
save_figure(fig, "Figure_2_within_study_diversity")

# Stacked genus composition uses all retained bacterial reads as denominator.
totals = {}
for study in STUDIES:
    ids = approved.loc[approved.study_id.eq(study), "sample_id"].tolist()
    g = pd.read_csv(ROOT / f"results/{study}/taxonomy/genus_relative_to_total_bacterial.tsv", sep="\t", index_col=0)[ids]
    totals[study] = g
combined = pd.concat(totals.values(), axis=1, join="outer")
top = combined.sum(axis=1).nlargest(10).index.tolist()
palette = list(plt.cm.tab20.colors)
fig, axes = plt.subplots(2, 2, figsize=(18, 11))
for ax, study in zip(axes.flat, STUDIES):
    m = approved[approved.study_id.eq(study)].copy()
    m["group_order"] = m.group.map({"control": 0, "ETEC": 1})
    m = m.sort_values(["group_order", "sample_id"])
    ids = m.sample_id.tolist()
    g = totals[study][ids]
    assigned_unassigned = 1 - g.sum(axis=0)
    top_frame = g.reindex(top, fill_value=0).T
    top_frame["Other assigned genera"] = g.drop(index=top, errors="ignore").sum(axis=0).to_numpy()
    top_frame["Unassigned bacterial genera"] = assigned_unassigned.to_numpy()
    bottom = np.zeros(len(ids))
    for k, column in enumerate(top_frame.columns):
        color = "#BBBBBB" if column == "Other assigned genera" else "#555555" if column.startswith("Unassigned") else palette[k]
        ax.bar(np.arange(len(ids)), top_frame[column], bottom=bottom, width=.88, color=color,
               label=genus_name(column) if column in top else column)
        bottom += top_frame[column].to_numpy()
    boundaries = np.cumsum([(m.group == group).sum() for group in ["control", "ETEC"]])
    for boundary in boundaries[:-1]: ax.axvline(boundary - .5, color="black", lw=1)
    ax.set_xticks(np.arange(len(ids)), ids, rotation=90, fontsize=6)
    ax.set_ylim(0, 1)
    ax.set_title(f"{LABELS[study]} ({study})")
    ax.set_ylabel("Fraction of retained bacterial reads")
handles, labels = axes.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, ncol=4, loc="lower center", frameon=False, fontsize=9)
fig.suptitle("Genus-level composition within each independent experiment")
fig.tight_layout(rect=[0, .13, 1, .97])
save_figure(fig, "Figure_3_genus_composition")

# Retention plot includes all candidate libraries with valid sequence files.
track = []
for study in STUDIES:
    d = pd.read_csv(ROOT / f"results/{study}/dada2/read_tracking.tsv", sep="\t")
    d["study_id"] = study
    track.append(d)
track = pd.concat(track, ignore_index=True)
track.to_csv(OUT / "all_candidate_read_tracking.tsv", sep="\t", index=False)
fig, ax = plt.subplots(figsize=(13, 5))
for pos, (study, d) in enumerate(track.groupby("study_id", sort=False)):
    vals = d.nonchim_fraction_of_processed.to_numpy()
    ax.scatter(np.full(len(vals), pos) + np.linspace(-.17, .17, len(vals)), vals * 100,
               s=35, color="#335C81", alpha=.8)
    ax.hlines(np.median(vals) * 100, pos - .25, pos + .25, color="black", lw=1.3)
ax.set_xticks(range(len(STUDIES)), [LABELS[s] for s in STUDIES])
ax.set_ylabel("Nonchimeric reads (% of processed input)")
ax.set_xlabel("Independent experiment")
ax.set_title("Sequence-processing retention before terminal QC")
ax.grid(axis="y", alpha=.2)
fig.tight_layout()
save_figure(fig, "Figure_1_sequence_retention")
print("COMMUNITY_FIGURES_OK", len(alpha), "samples")
