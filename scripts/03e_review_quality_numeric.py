"""Review existing read-level numeric QC without selecting by experimental group."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ROOT = Path(__file__).resolve().parents[1]
FILES = [
    "PRJEB36303_quality_numeric.tsv",
    "PRJNA875031_quality_numeric.tsv",
    "PRJNA1185907_quality_numeric.tsv",
    "PRJNA1110050_processed_quality_numeric.tsv",
]
frames = []
for name in FILES:
    frame = pd.read_csv(ROOT / "qc" / name, sep="\t")
    frame["numeric_source"] = name
    frames.append(frame)
data = pd.concat(frames, ignore_index=True)
if data.duplicated(["study_id", "sample_id", "mode", "direction", "position_1based"]).any():
    raise ValueError("Duplicate QC position rows")
out = ROOT / "qc" / "parameter_review"
out.mkdir(parents=True, exist_ok=True)
rows = []
with PdfPages(out / "study_quality_profiles.pdf") as pdf:
    for (study, mode, direction), frame in data.groupby(["study_id", "mode", "direction"], sort=True):
        agg = frame.groupby("position_1based").agg(
            mean_phred=("mean_phred", "mean"),
            median_phred=("median_phred", "median"),
            q10_phred=("q10_phred", "median"),
            q90_phred=("q90_phred", "median"),
            minimum_reads_observed=("reads_observed", "min"),
            minimum_fraction_q30=("fraction_q30", "min"),
            median_fraction_q30=("fraction_q30", "median"),
            libraries=("sample_id", "nunique"),
        ).reset_index()
        agg.insert(0, "direction", direction)
        agg.insert(0, "mode", mode)
        agg.insert(0, "study_id", study)
        rows.append(agg)
        fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 1]})
        x = agg.position_1based.to_numpy()
        axes[0].fill_between(x, agg.q10_phred, agg.q90_phred, alpha=.25,
                             label="Median of library-specific 10th–90th percentiles")
        axes[0].plot(x, agg.mean_phred, color="#16324f", lw=1.6,
                     label="Mean of library mean Phred")
        axes[0].axhline(30, ls="--", lw=.8, color="#888888")
        axes[0].axhline(20, ls=":", lw=.8, color="#888888")
        axes[0].set_ylabel("Phred quality score")
        axes[0].set_ylim(0, 42)
        axes[0].legend(frameon=False, fontsize=8, loc="lower left")
        axes[0].set_title(f"{study} | {mode} | {direction} | {int(agg.libraries.iloc[0])} libraries")
        axes[1].plot(x, agg.minimum_reads_observed, color="#b3572c", lw=1.2)
        axes[1].set_ylabel("Minimum reads\nobserved per library")
        axes[1].set_xlabel("Read position (bp)")
        axes[1].set_ylim(bottom=0)
        fig.text(.01, .01, "Numeric QC is based on the first 10,000 records per library; no treatment-based selection was used.", fontsize=8)
        fig.tight_layout(rect=[0, .03, 1, 1])
        pdf.savefig(fig)
        fig.savefig(out / f"quality_{study}_{mode}_{direction}.png", dpi=160)
        plt.close(fig)
summary = pd.concat(rows, ignore_index=True)
summary.to_csv(out / "quality_profile_summary.tsv", sep="\t", index=False)
positions = {
    "PRJEB36303": [200, 220, 240],
    "PRJNA875031": [200, 220, 225, 230, 235, 240],
    "PRJNA1185907": [350, 375, 380, 385, 390, 400],
    "PRJNA1110050": [180, 200, 210, 220, 225],
}
selected = []
for (study, mode, direction), frame in summary.groupby(["study_id", "mode", "direction"]):
    selected.append(frame[frame.position_1based.isin(positions[study])])
selected = pd.concat(selected, ignore_index=True)
selected.to_csv(out / "candidate_truncation_metrics.tsv", sep="\t", index=False)
print(selected.to_string(index=False))
print("QC_REVIEW_OUTPUT", out)
