## Figure legends

**Figure 1. Sequence-processing retention across the four independent experiments.** Each point represents one candidate terminal colonic library with valid sequence files. Retention is the number of nonchimeric sequences divided by the number of processed input reads for single-read workflows or processed input pairs for paired-end workflows. Horizontal lines indicate study-specific medians. Du library SRR29048627 was excluded before sequence QC because its declared reverse-read file was invalid and is therefore not plotted. The figure summarizes technical processing only and does not represent treatment effects.

**Figure 2. Within-study bacterial alpha diversity and genus-level Bray–Curtis ordination.** Upper panels show Shannon diversity calculated from unrarefied bacterial ASV counts; boxes show medians and interquartile ranges and all eligible terminal libraries are shown as points. Lower panels show principal coordinates analysis of genus-level Bray–Curtis distances calculated independently within each study. Axis labels report the fractions of positive eigenvalue sums explained by the first two axes. Ordinations and diversity summaries are descriptive; no cross-amplicon ordination or unrestricted treatment-label permutation was performed.

**Figure 3. Genus-level composition within each independent experiment.** Bars represent individual eligible terminal libraries, ordered as control followed by ETEC within each study and separated by a vertical line. The denominator is total retained bacterial reads. The ten genera with the largest equally weighted across-library relative-abundance sums are shown individually; all other assigned genera and bacterial reads without a usable genus assignment remain visible as separate categories. Different amplicon intervals and read routes preclude interpreting panel-to-panel differences as study effects.

**Figure 4. Study-specific and pooled CLR effects for the eight estimable genera with the smallest primary BH-adjusted values.** Points and horizontal lines show within-study CLR mean differences (ETEC minus control) and Welch 95% confidence intervals. Diamonds show pooled REML estimates with Hartung–Knapp–Sidik–Jonkman 95% confidence intervals. Positive values indicate higher abundance relative to the geometric mean of the fixed common-reference genera, not higher absolute bacterial load. Display order is a visualization rule only; all estimable genera, including null findings, are reported in the supplementary results and complete forest-plot file.

## Table legends

**Table 1. Designs, challenge models, amplicon intervals and experimental-unit evidence of the four public ETEC-challenge experiments.**

**Table 2. Study-specific DADA2 sequence outputs and SILVA annotation summaries.** Counts are reported before terminal sample QC; single-read workflows use the same tracking-column names as paired workflows only for schema compatibility and do not imply paired-end merging.

**Table 3. Genus-level CLR random-effects meta-analysis results.** The primary table reports all 52 estimable common-reference genera without selection by significance. Effect estimates are on the natural-log CLR scale. BH adjustment is primary; BY and modified-Hartung inference are sensitivity analyses. Complete numerical fields, including BY-adjusted values and τ², are provided in Table S6.

**Table 4. Effect-estimate stability under alternative pseudocounts and complete exclusion of Nie or Du with reference-set reconstruction.** Direction concordance and Spearman correlations compare the 52 genera shared with the primary analysis. Analyses with different reference sets do not represent an unchanged CLR estimand.

## Supplementary material legends

**Table S1. Candidate-library metadata, experimental-unit mapping, processing routes and terminal-QC decisions.**

**Table S2. Per-library DADA2 read tracking and terminal taxonomic-depth metrics.**

**Table S3. Full study-specific ASV length distributions and read counts.**

**Table S4. Unrarefied per-library bacterial alpha-diversity values and study/group descriptive summaries.**

**Table S5. All within-study genus CLR effects, standard errors, confidence intervals, prevalence and estimability decisions.**

**Table S6. Complete primary meta-analysis results and pseudocount sensitivity analyses.**

**Table S7. Fixed-reference leave-one-study-out results and separately rebuilt-reference analyses excluding Nie or Du.**

**Supplementary File 1. Forest plots for every estimable common-reference genus in the primary analysis.**

**Supplementary File 2. Per-library sequence-quality profiles and study-specific DADA2 error-model plots.**

**Supplementary File 3. Forest plots for all 54 estimable genera after excluding Nie and rebuilding the common reference set.**

**Supplementary File 4. Forest plots for all 67 estimable genera after excluding Du and rebuilding the common reference set.**

**Supplementary File 5. Reproducible analysis code and derived data archive, including scripts, sample manifests, ASV and genus tables, taxonomy assignments, statistical outputs, software-session records and a file-checksum manifest.**
