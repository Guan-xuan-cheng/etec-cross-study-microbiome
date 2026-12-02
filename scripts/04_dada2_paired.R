#!/usr/bin/env Rscript
# Public-data training template. Not run on real pig FASTQ data in this workspace.
# Usage: Rscript scripts/04_dada2_paired.R config/pilot.json
# Both trim and already_removed modes consume processed_manifest. The preceding
# Python step must generate it; already_removed may point to reviewed raw files.
# Sources: https://benjjneb.github.io/dada2/tutorial.html
#          https://github.com/benjjneb/dada2/blob/master/man/filterAndTrim.Rd

options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/04_dada2_paired.R config/pilot.json", call. = FALSE)
for (pkg in c("jsonlite", "dada2", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg, ". Activate pig16s.", call. = FALSE)
}
config_path <- normalizePath(args[[1]], mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(config_path), ".."), mustWork = TRUE)
cfg <- jsonlite::fromJSON(config_path, simplifyVector = TRUE)
resolve_path <- function(x, must_exist = FALSE) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) stop("A required configuration path is missing.", call. = FALSE)
  p <- if (grepl("^(/|[A-Za-z]:[/\\\\])", x)) x else file.path(project_root, x)
  if (must_exist) normalizePath(p, mustWork = TRUE) else p
}
whole_number <- function(x, name, minimum = 0) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x < minimum || x > .Machine$integer.max || x != floor(x)) {
    stop(name, " must be an explicitly supplied whole number >= ", minimum, "; JSON null is not zero.", call. = FALSE)
  }
  as.integer(x)
}
if (!identical(cfg$read_layout, "paired")) stop("This script only handles confirmed paired-end FASTQ files.", call. = FALSE)
if (!isTRUE(cfg$primers_reviewed)) stop("Set primers_reviewed=true only after reviewing real reads and primer reports.", call. = FALSE)
if (!is.character(cfg$primer_action) || length(cfg$primer_action) != 1L || !cfg$primer_action %in% c("trim", "already_removed")) {
  stop("primer_action must be trim or already_removed, based on the reviewed data.", call. = FALSE)
}
if (!isTRUE(cfg$truncation_reviewed)) stop("Review quality, amplicon length and overlap before setting truncation_reviewed=true.", call. = FALSE)
trunc_len <- c(whole_number(cfg$trunc_len_f, "trunc_len_f"), whole_number(cfg$trunc_len_r, "trunc_len_r"))
min_overlap <- whole_number(cfg$min_overlap, "min_overlap", 1)
trunc_q <- whole_number(cfg$trunc_q, "trunc_q", 0)
threads <- whole_number(cfg$threads, "threads", 1)
max_ee <- cfg$max_ee
if (!is.numeric(max_ee) || length(max_ee) != 2L || anyNA(max_ee) || any(!is.finite(max_ee)) || any(max_ee <= 0)) {
  stop("max_ee must contain two finite positive numbers, e.g. [2,2].", call. = FALSE)
}
has_min <- !is.null(cfg$expected_amplicon_min)
has_max <- !is.null(cfg$expected_amplicon_max)
if (xor(has_min, has_max)) stop("Specify both expected_amplicon_min/max, or leave both null to report without length filtering.", call. = FALSE)
if (has_min) {
  amp_min <- whole_number(cfg$expected_amplicon_min, "expected_amplicon_min", 1)
  amp_max <- whole_number(cfg$expected_amplicon_max, "expected_amplicon_max", 1)
  if (amp_min > amp_max) stop("expected_amplicon_min exceeds max.", call. = FALSE)
  if (all(trunc_len > 0) && sum(trunc_len) < amp_max + min_overlap) {
    stop("Configured read lengths cannot overlap across the full expected amplicon range. Recheck the parameters; do not automatically lower min_overlap.", call. = FALSE)
  }
}
manifest_path <- resolve_path(cfg$processed_manifest, TRUE)
meta <- read.delim(manifest_path, sep = "\t", header = TRUE, quote = "", comment.char = "",
                   colClasses = "character", check.names = FALSE, na.strings = character())
required <- c("sample_id", "study_id", "group", "run_accession", "fastq_1", "fastq_2")
if (!all(required %in% names(meta))) stop("Manifest lacks: ", paste(setdiff(required, names(meta)), collapse = ", "), call. = FALSE)
if (nrow(meta) < 2L || anyNA(meta[required]) || any(!nzchar(trimws(as.matrix(meta[required]))))) stop("Manifest needs >=2 samples and no blank required fields.", call. = FALSE)
if (anyDuplicated(meta$sample_id) || anyDuplicated(meta$run_accession)) stop("Duplicate sample_id or run_accession.", call. = FALSE)
if (any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", meta$sample_id))) stop("sample_id must use letters, digits, underscore, dot or hyphen only.", call. = FALSE)
if (length(unique(meta$study_id)) != 1L) stop("Do not fit a common error model to multiple studies. Use one study per run.", call. = FALSE)
study_id <- unique(meta$study_id)
if (!identical(study_id, cfg$study_id)) stop("Manifest study_id does not match config study_id.", call. = FALSE)
prep_fields <- c("input_processing", "pair_validation_scope", "source_manifest_md5", "preparation_key", "processed_md5_1", "processed_md5_2")
if (!all(prep_fields %in% names(meta))) stop("Re-run 03_prepare_reads.py: processed manifest lacks preparation validation fields.", call. = FALSE)
prep_dir <- if (is.null(cfg$prepared_dir)) "trimmed" else cfg$prepared_dir
expected_key <- paste(cfg$primer_action, cfg$forward_primer, cfg$reverse_primer, prep_dir, sep="|")
if (any(meta$input_processing != cfg$primer_action) || any(meta$preparation_key != expected_key) ||
    any(!meta$pair_validation_scope %in% c("all_records_cutadapt_passed", "all_records_python_pair_passed"))) stop("Processed manifest does not match this primer preparation or lacks full pair validation.", call. = FALSE)
source_md5 <- unname(tools::md5sum(resolve_path(cfg$manifest, TRUE)))
if (any(meta$source_manifest_md5 != source_md5)) stop("Source manifest changed after read preparation. Review and prepare again.", call. = FALSE)
fnF <- vapply(meta$fastq_1, resolve_path, character(1), must_exist = TRUE)
fnR <- vapply(meta$fastq_2, resolve_path, character(1), must_exist = TRUE)
if (any(unname(tools::md5sum(fnF)) != meta$processed_md5_1) ||
    any(unname(tools::md5sum(fnR)) != meta$processed_md5_2)) stop("Processed FASTQ bytes changed after full validation.", call. = FALSE)
if (anyDuplicated(c(fnF, fnR))) stop("A FASTQ file is assigned more than once.", call. = FALSE)
if (any(file.info(c(fnF, fnR))$size <= 0)) stop("An input FASTQ file is empty.", call. = FALSE)
sample_ids <- meta$sample_id
names(fnF) <- names(fnR) <- sample_ids
out_dir <- file.path(resolve_path(cfg$output_dir), "dada2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out_dir, "seqtab_nochim.rds"))) {
  stop("Completed seqtab_nochim.rds already exists. For a new parameter run, use a new output_dir to preserve the previous result.", call. = FALSE)
}
filtered_dir <- file.path(out_dir, "filtered")
dir.create(filtered_dir, recursive = TRUE, showWarnings = FALSE)
filtF <- file.path(filtered_dir, paste0(sample_ids, "_R1_filtered.fastq.gz"))
filtR <- file.path(filtered_dir, paste0(sample_ids, "_R2_filtered.fastq.gz"))
names(filtF) <- names(filtR) <- sample_ids
if (length(intersect(normalizePath(c(fnF, fnR), mustWork = TRUE), c(filtF, filtR))) > 0L) stop("Filtered paths must not overwrite input FASTQ files.", call. = FALSE)
write_tsv <- function(x, filename) write.table(x, file.path(out_dir, filename), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write_tsv(meta, "metadata_used.tsv")
file.copy(config_path, file.path(out_dir, "config_used.json"), overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_start.txt"))
set.seed(20261122)
message("Filtering ", nrow(meta), " samples from ", study_id, ". No group-specific parameter settings are used.")
filt_out <- dada2::filterAndTrim(
  fnF, filtF, fnR, filtR,
  truncLen = trunc_len, trimLeft = c(0, 0), maxN = 0,
  maxEE = max_ee, truncQ = trunc_q, rm.phix = TRUE,
  compress = TRUE, multithread = threads, verbose = TRUE
)
if (!is.matrix(filt_out) || nrow(filt_out) != nrow(meta) || !all(c("reads.in", "reads.out") %in% colnames(filt_out))) {
  stop("Unexpected filterAndTrim output. Review the log before continuing.", call. = FALSE)
}
rownames(filt_out) <- sample_ids
write_tsv(data.frame(sample_id = sample_ids, filt_out, check.names = FALSE), "filter_tracking.tsv")
if (any(filt_out[, "reads.out"] == 0)) {
  stop("Zero reads survived for: ", paste(sample_ids[filt_out[, "reads.out"] == 0], collapse = ", "),
       ". Review length/quality/primer settings; this script does not silently drop samples.", call. = FALSE)
}
errF <- dada2::learnErrors(filtF, randomize = TRUE, multithread = threads, verbose = 1)
errR <- dada2::learnErrors(filtR, randomize = TRUE, multithread = threads, verbose = 1)
saveRDS(list(forward = errF, reverse = errR), file.path(out_dir, "error_models.rds"))
save_errors <- function() {
  p_forward <- dada2::plotErrors(errF, nominalQ = TRUE) + ggplot2::labs(title = paste(study_id, "forward error model"))
  p_reverse <- dada2::plotErrors(errR, nominalQ = TRUE) + ggplot2::labs(title = paste(study_id, "reverse error model"))
  grDevices::pdf(file.path(out_dir, "error_models.pdf"), width = 10, height = 8, onefile = TRUE)
  print(p_forward)
  print(p_reverse)
  grDevices::dev.off()
  ggplot2::ggsave(file.path(out_dir, "error_model_forward.png"), p_forward, width = 10, height = 8, dpi = 160)
  ggplot2::ggsave(file.path(out_dir, "error_model_reverse.png"), p_reverse, width = 10, height = 8, dpi = 160)
}
save_errors()
dadaF <- dada2::dada(filtF, err = errF, pool = FALSE, multithread = threads)
dadaR <- dada2::dada(filtR, err = errR, pool = FALSE, multithread = threads)
if (length(dadaF) != nrow(meta) || length(dadaR) != nrow(meta)) stop("Unexpected denoising sample count.", call. = FALSE)
names(dadaF) <- names(dadaR) <- sample_ids
mergers <- dada2::mergePairs(dadaF, filtF, dadaR, filtR, minOverlap = min_overlap,
                             maxMismatch = 0, justConcatenate = FALSE, verbose = TRUE)
names(mergers) <- sample_ids
seqtab_merged <- dada2::makeSequenceTable(mergers)
if (ncol(seqtab_merged) == 0L) stop("No merged sequences. Review read pairing, primers and overlap; do not force concatenation.", call. = FALSE)
if (!setequal(rownames(seqtab_merged), sample_ids)) stop("Sample IDs in the ASV table do not match the manifest.", call. = FALSE)
seqtab_merged <- seqtab_merged[sample_ids, , drop = FALSE]
length_table <- function(tab) {
  lens <- nchar(colnames(tab))
  lengths <- sort(unique(lens))
  data.frame(length_bp = lengths,
             asv_count = vapply(lengths, function(z) sum(lens == z), integer(1)),
             read_count = vapply(lengths, function(z) sum(tab[, lens == z, drop = FALSE]), numeric(1)))
}
write_tsv(length_table(seqtab_merged), "merged_sequence_length_distribution.tsv")
seqtab <- seqtab_merged
if (has_min) {
  keep_length <- nchar(colnames(seqtab)) >= amp_min & nchar(colnames(seqtab)) <= amp_max
  if (!any(keep_length)) stop("No ASV fits the configured amplicon-length range. Review its evidence.", call. = FALSE)
  seqtab <- seqtab[, keep_length, drop = FALSE]
}
seqtab_nochim <- dada2::removeBimeraDenovo(seqtab, method = "consensus", multithread = threads, verbose = TRUE)
if (ncol(seqtab_nochim) == 0L) stop("No nonchimeric ASVs. Review primer removal and upstream processing.", call. = FALSE)
get_n <- function(x) as.numeric(sum(dada2::getUniques(x)))
tracking <- data.frame(
  sample_id = sample_ids, study_id = meta$study_id, group = meta$group,
  input_processed_pairs = as.numeric(filt_out[, "reads.in"]),
  filtered_pairs = as.numeric(filt_out[, "reads.out"]),
  denoised_forward_reads = vapply(dadaF, get_n, numeric(1)),
  denoised_reverse_reads = vapply(dadaR, get_n, numeric(1)),
  merged_pairs = as.numeric(rowSums(seqtab_merged)),
  length_kept_pairs = as.numeric(rowSums(seqtab)),
  nonchim_pairs = as.numeric(rowSums(seqtab_nochim)), check.names = FALSE
)
tracking$nonchim_fraction_of_processed <- tracking$nonchim_pairs / tracking$input_processed_pairs
tracking$zero_nonchim_reads <- tracking$nonchim_pairs == 0
write_tsv(tracking, "read_tracking.tsv")
write_tsv(length_table(seqtab_nochim), "nonchim_sequence_length_distribution.tsv")
asv_ids <- paste0(study_id, "_ASV", sprintf("%06d", seq_len(ncol(seqtab_nochim))))
asv_key <- data.frame(asv_id = asv_ids, sequence = colnames(seqtab_nochim), length_bp = nchar(colnames(seqtab_nochim)))
write_tsv(asv_key, "asv_key.tsv")
counts <- as.data.frame(t(seqtab_nochim), check.names = FALSE)
write_tsv(data.frame(asv_id = asv_ids, counts, check.names = FALSE), "asv_counts.tsv")
fasta_lines <- as.vector(rbind(paste0(">", asv_ids), colnames(seqtab_nochim)))
writeLines(fasta_lines, file.path(out_dir, "asv_sequences.fasta"))
saveRDS(seqtab_nochim, file.path(out_dir, "seqtab_nochim.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  "Input counts in read_tracking.tsv are processed read pairs, not reads before primer removal.",
  "Inspect the preceding Python download/primer reports to account for earlier losses.",
  "A completed script is not a scientific QC approval: review error_models.pdf, length distributions and per-sample retention.",
  "minimum_depth is not applied here. Taxonomy tracking will report bacterial counts separately; no sample is automatically dropped.",
  "No length range was assumed: filtering occurs only if both expected_amplicon_min and expected_amplicon_max were explicitly supplied.",
  "ASV IDs are study-specific. Do not merge different amplicon regions by their ASV labels."
), file.path(out_dir, "READ_ME.txt"))
if (any(tracking$zero_nonchim_reads)) warning("Some samples have zero nonchimeric reads. Review read_tracking.tsv before any statistical analysis.")
message("DADA2 output written to: ", out_dir)
