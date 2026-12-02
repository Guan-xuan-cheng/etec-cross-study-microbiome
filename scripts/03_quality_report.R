#!/usr/bin/env Rscript
# Public-data study workflow; quality reports were generated from the real pig FASTQ files.
# Run from any directory; relative paths are resolved against the parent of config/.
# Usage: Rscript scripts/03_quality_report.R config/pilot.json raw
#        Rscript scripts/03_quality_report.R config/pilot.json processed

options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) {
  stop("Usage: Rscript scripts/03_quality_report.R config/pilot.json [raw|processed]", call. = FALSE)
}
for (pkg in c("jsonlite", "dada2", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing R package: ", pkg, ". Activate the pig16s environment first.", call. = FALSE)
  }
}
config_path <- normalizePath(args[[1]], mustWork = TRUE)
project_root <- normalizePath(file.path(dirname(config_path), ".."), mustWork = TRUE)
cfg <- jsonlite::fromJSON(config_path, simplifyVector = TRUE)
mode <- if (length(args) == 2L) args[[2]] else "raw"
if (!mode %in% c("raw", "processed")) stop("Mode must be raw or processed.", call. = FALSE)
if (!identical(cfg$read_layout, "paired")) {
  stop("This template is for confirmed paired-end data only.", call. = FALSE)
}
resolve_path <- function(x, must_exist = FALSE) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    stop("A required path is missing from the configuration.", call. = FALSE)
  }
  p <- if (grepl("^(/|[A-Za-z]:[/\\\\])", x)) x else file.path(project_root, x)
  if (must_exist) normalizePath(p, mustWork = TRUE) else p
}
manifest_path <- resolve_path(if (mode == "raw") cfg$manifest else cfg$processed_manifest, TRUE)
meta <- read.delim(manifest_path, sep = "\t", header = TRUE, quote = "", comment.char = "",
                   colClasses = "character", check.names = FALSE, na.strings = character())
required <- c("sample_id", "study_id", "group", "run_accession", "fastq_1", "fastq_2")
if (!all(required %in% names(meta))) stop("Manifest lacks: ", paste(setdiff(required, names(meta)), collapse = ", "), call. = FALSE)
if (nrow(meta) == 0L || anyNA(meta[required]) || any(!nzchar(trimws(as.matrix(meta[required]))))) {
  stop("Manifest is empty or contains blank required fields.", call. = FALSE)
}
if (anyDuplicated(meta$sample_id) || anyDuplicated(meta$run_accession)) stop("Duplicate sample_id or run_accession.", call. = FALSE)
if (length(unique(meta$study_id)) != 1L) stop("Use a separate manifest and output_dir for each study.", call. = FALSE)
if (!identical(unique(meta$study_id), cfg$study_id)) stop("Manifest study_id does not match config study_id.", call. = FALSE)
fnF <- vapply(meta$fastq_1, resolve_path, character(1), must_exist = TRUE)
fnR <- vapply(meta$fastq_2, resolve_path, character(1), must_exist = TRUE)
if (anyDuplicated(c(fnF, fnR))) stop("A FASTQ file is assigned to more than one sample/direction.", call. = FALSE)
if (any(file.info(c(fnF, fnR))$size <= 0)) stop("An input FASTQ file is empty.", call. = FALSE)
out_dir <- file.path(resolve_path(cfg$output_dir), "quality", mode)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.table(meta, file.path(out_dir, "metadata_used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
file.copy(config_path, file.path(out_dir, "config_used.json"), overwrite = TRUE)
set.seed(20261122)

save_quality <- function(paths, direction) {
  destination <- file.path(out_dir, paste0("quality_", mode, "_", direction, ".pdf"))
  grDevices::pdf(destination, width = 11, height = 7, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (i in seq_along(paths)) {
    message("Quality report: ", meta$sample_id[[i]], " ", direction)
    p <- dada2::plotQualityProfile(paths[[i]], n = 10000)
    p <- p + ggplot2::labs(title = paste(meta$study_id[[i]], meta$sample_id[[i]], direction, mode, sep = " | "))
    print(p)
  }
  invisible(destination)
}
save_quality(fnF, "R1")
save_quality(fnR, "R2")
report <- data.frame(sample_id = rep(meta$sample_id, each = 2L),
                     direction = rep(c("R1", "R2"), times = nrow(meta)),
                     file = as.vector(rbind(fnF, fnR)), stringsAsFactors = FALSE)
report$bytes <- file.info(report$file)$size
write.table(report, file.path(out_dir, "quality_report_files.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  "This step only creates read-quality plots; it does not select truncation lengths or perform differential analysis.",
  "Read the FASTQ-structure/primer report as well as these plots before setting trunc_len_f and trunc_len_r.",
  "Do not copy the DADA2 tutorial's V4 truncation lengths into a different amplicon dataset.",
  "Source: https://benjjneb.github.io/dada2/tutorial.html"
), file.path(out_dir, "READ_ME.txt"))
message("Quality reports written to: ", out_dir)
