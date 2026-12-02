# ETEC cross-study microbiome analysis

Reproducible code and derived data for **Cross-study reproducibility and heterogeneity of colonic microbial alterations in ETEC-challenged weaned piglets**.

## Study scope

This repository supports a secondary analysis of four public ETEC-challenge experiments comprising 61 eligible terminal colonic 16S rRNA-gene libraries (31 control and 30 ETEC). ASVs were inferred independently within each study. Genus-level within-study centred log-ratio (CLR) effects were synthesized using random-effects REML with Hartung–Knapp–Sidik–Jonkman inference.

The primary analysis estimated effects for 52 common-reference genera. None passed Benjamini–Hochberg adjustment (minimum q = 0.4758). Study-omission and rebuilt-reference analyses are stability/sensitivity analyses, not independent external validation.

## Public source data

| Study | BioProject | Archived read route used |
|---|---|---|
| Li 2020 | PRJEB36303 | Primer-trimmed paired-end reads |
| Nie 2024 | PRJNA875031 | Deposited forward reads only; no paired-end merging |
| Miao 2024 | PRJNA1185907 | Deposited merged, primer-trimmed single amplicons |
| Du 2025 (volume 2024) | PRJNA1110050 | Anchored primer trimming and paired-end merging |

PRJNA885119 was evaluated but excluded because treatment mappings could not be reconstructed unambiguously. Du run SRR29048627 was excluded before sequence QC because its declared reverse-read download did not contain valid FASTQ data. No new sequencing data were generated.

Original FASTQ files must be re-downloaded from ENA using the URLs and archive MD5 values in `metadata/`. They are not redistributed here.

## Repository contents

- `scripts/`: download, integrity checks, read-specific DADA2 processing, taxonomy, QC, CLR meta-analysis, independent numerical verification, figures and manuscript assembly code.
- `metadata/`: run-level source manifests, experimental-unit mappings, processing decisions and the primary sample manifest.
- `config/`: frozen study-specific processing settings and the statistical audit.
- `results/`: ASV/genus count tables, ASV keys and sequences, taxonomy assignments, QC tables, statistical outputs, complete forest plots, logs and software-session records.
- `tables/`, `figures/`: realized main-manuscript tables and figures.
- `manuscript_work/`: editable manuscript text and its assembled block representation.
- `environment.yml`: base Conda environment; downstream Python packages are listed below.

Large raw/filtered FASTQ files, RDS objects, the SILVA training database and local temporary files are intentionally excluded. Portable relative paths replace local absolute paths in archived provenance files.

## Software and reference versions

The realized analysis used R 4.5.2, DADA2 1.36.0, metafor 5.2-1, SILVA 138.2 DADA2 toGenus, Cutadapt 5.2 and random seed 20261122. Full session records are in the corresponding `results/**/sessionInfo.txt` files.

Create the base environment from the repository root:

```bash
conda env create -f environment.yml
conda activate pig16s
```

The downstream audit and figure scripts additionally use pandas, NumPy, SciPy, Matplotlib, Pillow, pypdf and python-docx. The environment file includes these dependencies.

Download `silva_nr99_v138.2_toGenus_trainset.fa.gz` from the official SILVA 138.2 DADA2 1.36.0 SSU distribution and place it at `reference/silva_nr99_v138.2_toGenus_trainset.fa.gz`. The required MD5 is `41f1d231ce5079b88f4c01742c288ba9`; the official source directory and checksum are also recorded in each `taxonomy_provenance.tsv`.

## Reproduce study-specific sequence processing

Run commands from the repository root. Processing settings are already frozen in `config/`; do not tune them based on treatment significance.

```bash
# Li and Du: paired-end routes
python scripts/01b_download_flexible.py --manifest metadata/primary_by_study/PRJEB36303_primary.tsv
python scripts/03_prepare_reads.py config/PRJEB36303.json
Rscript scripts/04_dada2_paired.R config/PRJEB36303.json
Rscript scripts/05_taxonomy_genus.R config/PRJEB36303.json

python scripts/01b_download_flexible.py --manifest metadata/pilot_manifest_qc_available.tsv
python scripts/03_prepare_reads.py config/pilot.json
Rscript scripts/04_dada2_paired.R config/pilot.json
Rscript scripts/05_taxonomy_genus.R config/pilot.json

# Nie: forward-read-only route
python scripts/01b_download_flexible.py --manifest metadata/primary_by_study/PRJNA875031_primary.tsv
python scripts/03c_prepare_single_amplicon.py config/PRJNA875031.json
Rscript scripts/04b_dada2_single_amplicon.R config/PRJNA875031.json
Rscript scripts/05_taxonomy_genus.R config/PRJNA875031.json

# Miao: deposited merged-amplicon route
python scripts/01b_download_flexible.py --manifest metadata/primary_by_study/PRJNA1185907_primary.tsv
python scripts/03c_prepare_single_amplicon.py config/PRJNA1185907.json
Rscript scripts/04b_dada2_single_amplicon.R config/PRJNA1185907.json
Rscript scripts/05_taxonomy_genus.R config/PRJNA1185907.json
```

The scripts stop if completed DADA2 output already exists. To rerun the full raw-read workflow, direct `output_dir` to a new location and retain the original outputs and logs. Quality-profile scripts are `03_quality_report.R` for paired reads and `03d_quality_single_amplicon.R` for single-read routes. Numeric review and terminal-QC decisions are preserved under `results/qc/`.

## Reproduce the statistical synthesis from the supplied genus tables

This route does not require FASTQ files. It starts from the publicly archived derived tables included here.

```bash
python scripts/08b_prepare_clr_inputs.py \
  results/study_outputs.tsv metadata/primary_sample_manifest.tsv \
  results/meta_analysis/reproduced_inputs

Rscript scripts/08_clr_meta_template.R \
  results/meta_analysis/reproduced_inputs_genus_counts.tsv \
  results/meta_analysis/reproduced_inputs_sample_manifest.tsv \
  config/statistical_audit.json results/meta_analysis/reproduced_primary

# Rebuild the reference after complete study exclusion.
python scripts/08b_prepare_clr_inputs.py \
  results/study_outputs.tsv metadata/primary_sample_manifest.tsv \
  results/meta_analysis/reproduced_exclude_Nie_inputs --exclude-study PRJNA875031
Rscript scripts/08_clr_meta_template.R \
  results/meta_analysis/reproduced_exclude_Nie_inputs_genus_counts.tsv \
  results/meta_analysis/reproduced_exclude_Nie_inputs_sample_manifest.tsv \
  config/statistical_audit.json results/meta_analysis/reproduced_exclude_Nie

python scripts/08b_prepare_clr_inputs.py \
  results/study_outputs.tsv metadata/primary_sample_manifest.tsv \
  results/meta_analysis/reproduced_exclude_Du_inputs --exclude-study PRJNA1110050
Rscript scripts/08_clr_meta_template.R \
  results/meta_analysis/reproduced_exclude_Du_inputs_genus_counts.tsv \
  results/meta_analysis/reproduced_exclude_Du_inputs_sample_manifest.tsv \
  config/statistical_audit.json results/meta_analysis/reproduced_exclude_Du
```

The primary CLR effect is ETEC minus control relative to the geometric mean of the common-reference genera; it is not an absolute bacterial-load change. Missing genus rows are not imputed as zero across studies. Pseudocount sensitivity, fixed-reference leave-one-study-out results and rebuilt-reference study-exclusion results are included under `results/meta_analysis/`.

## Interpretation boundaries

Only terminal colonic control and ETEC groups were analysed. Dietary interventions, other intestinal sites, longitudinal responses, animal-level barrier correlations and causal mediation were outside the synthesis. Du's original animal identifiers and pen-level allocation were incompletely recovered, so its inclusion is conditional and is explicitly tested by exclusion. Nie and Miao require their distinct archived-read workflows; reads must not be concatenated or fabricated to imitate paired-end data.
