"""Assemble the realized English manuscript, DOCX block model and supplementary files."""
from pathlib import Path
import json
import re
import shutil
import zipfile
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "manuscript_work"
OUT = ROOT / "deliverables"
TABLE_OUT = OUT / "tables"
FIG_OUT = OUT / "figures"
SUPP = OUT / "supplementary"
for directory in [OUT, TABLE_OUT, FIG_OUT, SUPP]:
    directory.mkdir(parents=True, exist_ok=True)

def read_work(name):
    return (WORK / name).read_text(encoding="utf-8").strip()

def paragraph_blocks(markdown, source):
    blocks = []
    for raw in re.split(r"\n\s*\n", markdown.strip()):
        text = " ".join(line.strip() for line in raw.splitlines()).strip()
        if not text:
            continue
        if text.startswith("### "):
            blocks.append({"type": "heading", "level": 2, "text": text[4:]})
        elif text.startswith("## "):
            blocks.append({"type": "heading", "level": 1, "text": text[3:]})
        elif text.startswith("# "):
            continue
        else:
            blocks.append({"type": "paragraph", "text": text})
    return blocks

title_text = read_work("title.md")
title = re.search(r"^# (.+)$", title_text, re.M).group(1)
running = re.search(r"## Running title\s+(.+)", title_text).group(1).strip()
article_type = re.search(r"## Article type\s+(.+)", title_text).group(1).strip()
authors = re.search(r"## Authors and affiliations\s+(.+)", title_text).group(1).strip()
corresponding = re.search(r"## Corresponding author\s+(.+)", title_text).group(1).strip()

section_files = ["abstract.md", "introduction.md", "methods.md", "results.md", "discussion.md",
                 "limitations.md", "conclusions.md", "declarations.md", "references.md"]
section_texts = {name: read_work(name) for name in section_files}
blocks = [
    {"type": "title", "text": title},
    {"type": "meta", "text": f"Running title: {running}", "align": "center"},
    {"type": "meta", "text": article_type, "align": "center"},
    {"type": "meta", "text": f"Authors and affiliations: {authors}", "align": "center"},
    {"type": "meta", "text": f"Corresponding author: {corresponding}", "align": "center"},
]
for name in section_files:
    if name == "introduction.md":
        blocks.append({"type": "pagebreak"})
    blocks.extend(paragraph_blocks(section_texts[name], name))

legends = read_work("figure_legends.md")
figure_legends = {}
table_legends = {}
for raw in re.split(r"\n\s*\n", legends):
    text = " ".join(line.strip() for line in raw.splitlines()).strip()
    mfig = re.match(r"\*\*Figure (\d+)\.", text)
    mtab = re.match(r"\*\*Table (\d+)\.", text)
    if mfig:
        figure_legends[int(mfig.group(1))] = text
    if mtab:
        table_legends[int(mtab.group(1))] = text
supplementary_legends = "## Supplementary material legends" + legends.split("## Supplementary material legends", 1)[1]

# Compact main tables; full numerical fields remain in the supplementary TSV files.
t1 = pd.read_csv(ROOT / "tables/Table_1_study_design.tsv", sep="\t")
t1c = pd.DataFrame({
    "Study": t1.study,
    "BioProject": t1.bioproject,
    "Challenge and terminal sampling": t1.challenge_model + "; " + t1.terminal_sampling,
    "Amplicon and read route": t1.amplicon + "; " + t1.analysis_read_route,
    "Control/ETEC n": t1.control_candidate_n.astype(str) + "/" + t1.ETEC_candidate_n.astype(str),
    "Experimental-unit evidence": t1.experimental_unit,
})

t2 = pd.read_csv(ROOT / "tables/Table_2_sequence_summary.tsv", sep="\t")
t2c = pd.DataFrame({
    "Study": t2.study,
    "Libraries": t2.libraries,
    "Nonchimeric ASVs": t2.nonchimeric_asvs,
    "Bacterial ASVs": t2.bacterial_asvs,
    "Genus-assigned ASVs": t2.genus_assigned_asvs,
    "Genus rows": t2.assigned_genus_rows,
    "ASV length (bp)": t2.asv_length_range_bp,
    "Nonchimeric retention: median (minimum), %": [f"{m:.2f} ({n:.2f})" for m, n in zip(t2.median_nonchimeric_fraction_percent, t2.minimum_nonchimeric_fraction_percent)],
})

t3 = pd.read_csv(ROOT / "tables/Table_3_clr_meta_results.tsv", sep="\t")
def pformat(value):
    return f"{value:.3g}"
t3c = pd.DataFrame({
    "Genus": ["*" + x + "*" for x in t3.genus],
    "k": t3.k,
    "CLR effect (95% CI)": [f"{e:.3f} ({lo:.3f} to {hi:.3f})" for e, lo, hi in zip(t3.effect_ln_ratio, t3.ci_low, t3.ci_high)],
    "HKSJ P": [pformat(x) for x in t3.p_hksj],
    "BH q": [pformat(x) for x in t3.q_BH],
    "I² (%)": [f"{x:.1f}" for x in t3.I2],
    "Direction n/k": [f"{int(n)}/{int(k)}" for n, k in zip(t3.n_direction_agree, t3.k)],
    "Modified-Hartung P": [pformat(x) for x in t3.p_adhoc],
})

t4 = pd.read_csv(ROOT / "tables/Table_4_sensitivity_summary.tsv", sep="\t")
labels = {"pseudocount_0.1": "Pseudocount 0.1", "pseudocount_1.0": "Pseudocount 1.0",
          "exclude_Nie_rebuilt_reference": "Exclude Nie; rebuilt reference",
          "exclude_Du_rebuilt_reference": "Exclude Du; rebuilt reference"}
t4c = pd.DataFrame({
    "Analysis": t4.analysis.map(labels),
    "Shared estimable genera": t4.shared_estimated_genera,
    "Direction concordance (%)": [f"{100*x:.2f}" for x in t4.direction_concordance],
    "Median absolute effect change": [f"{x:.4f}" for x in t4.median_absolute_effect_change],
    "Spearman ρ": [f"{x:.4f}" for x in t4.spearman_effect_correlation],
})

table_models = {
    1: (t1c, [900, 1100, 2350, 1900, 750, 2000], 14),
    2: (t2c, [1000, 700, 1050, 1000, 1100, 850, 1100, 2200], 15),
    3: (t3c, [1900, 500, 1900, 850, 800, 750, 1100, 1200], 14),
    4: (t4c, [2600, 1400, 1600, 1800, 1600], 16),
}
blocks.append({"type": "pagebreak"})
blocks.append({"type": "heading", "level": 1, "text": "Tables"})
markdown_tables = ["## Tables"]
for number, (frame, widths, font_size) in table_models.items():
    caption = table_legends[number]
    blocks.append({"type": "caption", "text": caption})
    blocks.append({"type": "table", "columns": frame.columns.tolist(), "rows": frame.astype(str).values.tolist(),
                   "widths": widths, "fontSize": font_size, "alignNumeric": False})
    markdown_tables.extend(["", caption, "", frame.to_markdown(index=False)])

blocks.append({"type": "pagebreak"})
blocks.append({"type": "heading", "level": 1, "text": "Figures"})
markdown_figures = ["## Figures"]
figure_files = {1: "Figure_1_sequence_retention", 2: "Figure_2_within_study_diversity",
                3: "Figure_3_genus_composition", 4: "Figure_4_genus_meta_forest"}
for number, stem in figure_files.items():
    for extension in ["png", "pdf"]:
        shutil.copy2(ROOT / f"figures/{stem}.{extension}", FIG_OUT / f"{stem}.{extension}")
    caption = figure_legends[number]
    blocks.append({"type": "caption", "text": caption})
    blocks.append({"type": "image", "path": str(FIG_OUT / f"{stem}.png"), "widthInches": 6.25})
    markdown_figures.extend(["", caption, "", f"![Figure {number}](figures/{stem}.png)"])

# Supplementary tables and complete forest files.
supplementary_files = {
    "Table_S1_candidate_manifest.tsv": ROOT / "metadata/primary_sample_manifest.tsv",
    "Table_S2_terminal_qc_metrics.tsv": ROOT / "results/qc/terminal_qc_decisions.tsv",
    "Table_S4a_unrarefied_alpha_diversity.tsv": ROOT / "results/community/unrarefied_alpha_diversity.tsv",
    "Table_S4b_alpha_group_descriptives.tsv": ROOT / "results/community/alpha_group_descriptives.tsv",
    "Table_S5_primary_within_study_effects.tsv": ROOT / "results/meta_analysis/primary/logratio_effects.tsv",
    "Table_S6a_primary_meta_results.tsv": ROOT / "results/meta_analysis/primary/meta_results.tsv",
    "Table_S6b_pseudocount_sensitivity.tsv": ROOT / "results/meta_analysis/primary/pseudocount_sensitivity_meta.tsv",
    "Table_S7a_primary_fixed_reference_LOSO.tsv": ROOT / "results/meta_analysis/primary/loso_results.tsv",
    "Table_S7b_exclude_Nie_meta_results.tsv": ROOT / "results/meta_analysis/exclude_PRJNA875031/meta_results.tsv",
    "Table_S7c_exclude_Du_meta_results.tsv": ROOT / "results/meta_analysis/exclude_PRJNA1110050/meta_results.tsv",
    "Supplementary_File_1_primary_all_genera_forest.pdf": ROOT / "results/meta_analysis/primary/forest_all_common_genera.pdf",
    "Supplementary_File_3_exclude_Nie_all_genera_forest.pdf": ROOT / "results/meta_analysis/exclude_PRJNA875031/forest_all_common_genera.pdf",
    "Supplementary_File_4_exclude_Du_all_genera_forest.pdf": ROOT / "results/meta_analysis/exclude_PRJNA1110050/forest_all_common_genera.pdf",
    "Numeric_analysis_audit_summary.json": ROOT / "results/community/key_analysis_summary.json",
    "Final_figure_verification.tsv": ROOT / "results/qc/final_figure_verification.tsv",
    "Supplementary_File_5_code_and_derived_data.zip": ROOT / "repository/etec-cross-study-microbiome.zip",
}
for target, source in supplementary_files.items():
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(source)
    shutil.copy2(source, SUPP / target)

length_frames = []
for study in ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]:
    for stage, filename in [("merged_before_chimera", "merged_sequence_length_distribution.tsv"),
                            ("nonchimeric", "nonchim_sequence_length_distribution.tsv")]:
        path = ROOT / f"results/{study}/dada2/{filename}"
        if path.exists():
            frame = pd.read_csv(path, sep="\t")
            frame.insert(0, "stage", stage)
            frame.insert(0, "study_id", study)
            length_frames.append(frame)
pd.concat(length_frames, ignore_index=True).to_csv(SUPP / "Table_S3_asv_length_distributions.tsv", sep="\t", index=False)

for path in (ROOT / "tables").glob("Table_*.tsv"):
    shutil.copy2(path, TABLE_OUT / path.name)
for analysis in ["primary", "exclude_PRJNA875031", "exclude_PRJNA1110050"]:
    shutil.copy2(ROOT / f"results/meta_analysis/{analysis}/independent_effect_verification.tsv",
                 SUPP / f"Independent_effect_verification_{analysis}.tsv")

quality_zip = SUPP / "Supplementary_File_2_quality_and_error_models.zip"
quality_files = []
for study in ["PRJEB36303", "PRJNA875031", "PRJNA1185907", "PRJNA1110050"]:
    quality_files.extend((ROOT / f"results/{study}/quality").rglob("*.pdf"))
    base = ROOT / f"results/{study}/dada2"
    quality_files.extend(base.glob("error_model*.png"))
    quality_files.extend(base.glob("error_models.pdf"))
with zipfile.ZipFile(quality_zip, "w", compression=zipfile.ZIP_DEFLATED) as archive:
    for path in sorted(set(quality_files)):
        archive.write(path, arcname=str(path.relative_to(ROOT)))

# Markdown is itself a requested readable deliverable, with relative figure links.
manuscript_parts = [title_text, section_texts["abstract.md"], section_texts["introduction.md"],
                    section_texts["methods.md"], section_texts["results.md"], section_texts["discussion.md"],
                    section_texts["limitations.md"], section_texts["conclusions.md"], section_texts["declarations.md"],
                    section_texts["references.md"], "\n".join(markdown_tables), "\n".join(markdown_figures), supplementary_legends]
(OUT / "ETEC_cross_study_manuscript.md").write_text("\n\n".join(manuscript_parts) + "\n", encoding="utf-8")

content = {"title": title, "runningTitle": running, "blocks": blocks}
(WORK / "manuscript_content.json").write_text(json.dumps(content, ensure_ascii=False, indent=2), encoding="utf-8")
print("ASSEMBLED_MANUSCRIPT_OK")
print("DOCX blocks:", len(blocks))
print("Main Table 3 rows:", len(t3c))
print("Quality/error-model files archived:", len(set(quality_files)))
