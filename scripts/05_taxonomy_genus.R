#!/usr/bin/env Rscript
# SILVA genus annotation for study-specific nonchimeric ASV tables.
# Usage: Rscript scripts/05_taxonomy_genus.R config/pilot.json
# Genus table: rows = full-lineage genus_id, columns = sample_id; raw integer counts.
# This project targets Bacteria only. Archaea, unknown domains and organelles are
# retained in audit tables but excluded from the bacterial genus count matrix.
# References: https://benjjneb.github.io/dada2/training.html
#             https://zenodo.org/records/14169026

options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/05_taxonomy_genus.R config/pilot.json", call. = FALSE)
for (pkg in c("jsonlite", "dada2")) {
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
threads <- cfg$threads
if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) || !is.finite(threads) || threads < 1 || threads > .Machine$integer.max || threads != floor(threads)) stop("threads must be a positive whole number.", call. = FALSE)
threads <- as.integer(threads)
depth <- cfg$minimum_depth
if (!is.null(depth) && (!is.numeric(depth) || length(depth) != 1L || is.na(depth) || !is.finite(depth) || depth < 1 || depth != floor(depth))) {
  stop("minimum_depth must be null or a positive whole number. It is a reporting flag here, not an automatic exclusion.", call. = FALSE)
}
training_file <- resolve_path(cfg$taxonomy_trainset, TRUE)
if (!identical(basename(training_file), "silva_nr99_v138.2_toGenus_trainset.fa.gz")) {
  stop("This template expects the official SILVA 138.2 toGenus file named silva_nr99_v138.2_toGenus_trainset.fa.gz. Do not rename another database to bypass this check.", call. = FALSE)
}
# Accept only the two independently verified official distributions of this exact
# SILVA 138.2 toGenus training set: the DADA2/Zenodo release and the current SILVA
# archive release. Their gzip bytes differ, so provenance records the actual source.
official_training <- list(
  "1764e2a36b4500ccb1c7d5261948a414" = list(
    source_url = "https://zenodo.org/records/14169026", distribution = "DADA2_Zenodo_2024"),
  "41f1d231ce5079b88f4c01742c288ba9" = list(
    source_url = "https://www.arb-silva.de/archive/release_138.2/DADA2/1.36.0/SSU", distribution = "SILVA_archive_2025")
)
training_md5 <- tolower(unname(tools::md5sum(training_file)))
if (is.na(training_md5) || !training_md5 %in% names(official_training)) {
  stop("The SILVA training file does not match either pinned official MD5. Verify the source before classification.", call. = FALSE)
}
training_source <- official_training[[training_md5]]
study_output <- resolve_path(cfg$output_dir)
dada_dir <- file.path(study_output, "dada2")
seqtab_file <- file.path(dada_dir, "seqtab_nochim.rds")
meta_file <- file.path(dada_dir, "metadata_used.tsv")
key_file <- file.path(dada_dir, "asv_key.tsv")
if (!all(file.exists(c(seqtab_file, meta_file, key_file)))) stop("Complete step 04 first; seqtab_nochim.rds, metadata_used.tsv or asv_key.tsv is missing.", call. = FALSE)
seqtab <- readRDS(seqtab_file)
meta <- read.delim(meta_file, sep = "\t", quote = "", comment.char = "", colClasses = "character", check.names = FALSE, na.strings = character())
key <- read.delim(key_file, sep = "\t", quote = "", comment.char = "", colClasses = "character", check.names = FALSE, na.strings = character())
if (!is.matrix(seqtab) || nrow(seqtab) == 0L || ncol(seqtab) == 0L || anyNA(seqtab) || any(seqtab < 0) || any(seqtab != floor(seqtab))) stop("ASV count matrix is empty, noninteger or invalid.", call. = FALSE)
if (!all(c("sample_id", "study_id", "group") %in% names(meta)) || anyDuplicated(meta$sample_id) || length(unique(meta$study_id)) != 1L) stop("Invalid study metadata.", call. = FALSE)
if (!identical(unique(meta$study_id), cfg$study_id)) stop("Saved DADA2 study_id does not match current config study_id.", call. = FALSE)
if (anyDuplicated(rownames(seqtab)) || anyDuplicated(colnames(seqtab)) || !setequal(rownames(seqtab), meta$sample_id)) stop("Sample/sequence identifiers are missing, duplicated or inconsistent.", call. = FALSE)
seqtab <- seqtab[meta$sample_id, , drop = FALSE]
if (!all(c("asv_id", "sequence") %in% names(key)) || anyDuplicated(key$asv_id) || anyDuplicated(key$sequence) || !setequal(key$sequence, colnames(seqtab))) stop("ASV key does not exactly match the sequence table.", call. = FALSE)
key <- key[match(colnames(seqtab), key$sequence), , drop = FALSE]
out_dir <- file.path(study_output, "taxonomy")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, filename) write.table(x, file.path(out_dir, filename), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write_tsv(meta, "metadata_used.tsv")
file.copy(config_path, file.path(out_dir, "config_used.json"), overwrite = TRUE)
set.seed(20261122)
ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
assigned <- dada2::assignTaxonomy(colnames(seqtab), training_file, minBoot = 50,
                                  tryRC = TRUE, outputBootstraps = TRUE,
                                  taxLevels = ranks, multithread = threads, verbose = TRUE)
# DADA2 1.36.0 with outputBootstraps=TRUE returns fields named "tax" and "boot".
tax <- assigned$tax
boot <- assigned$boot
if (!is.matrix(tax) || !all(ranks %in% colnames(tax)) || !setequal(rownames(tax), colnames(seqtab))) stop("Unexpected taxonomy output; no counts have been aggregated.", call. = FALSE)
tax_order <- match(colnames(seqtab), rownames(tax))
if (!is.matrix(boot) || nrow(boot) != nrow(tax) || !all(ranks %in% colnames(boot))) stop("Unexpected bootstrap matrix dimensions.", call. = FALSE)
tax <- tax[tax_order, ranks, drop = FALSE]
if (is.null(rownames(boot))) {
  # assignTaxonomy returns taxa and boot for the same input sequence order.
  boot <- boot[tax_order, ranks, drop = FALSE]
  rownames(boot) <- colnames(seqtab)
} else {
  if (!setequal(rownames(boot), colnames(seqtab))) stop("Bootstrap sequence identifiers do not match taxonomy.", call. = FALSE)
  boot <- boot[match(colnames(seqtab), rownames(boot)), ranks, drop = FALSE]
}
saveRDS(list(taxa = tax, boot = boot), file.path(out_dir, "taxonomy_bootstrap.rds"))
is_bacteria <- !is.na(tax[, "Kingdom"]) & tax[, "Kingdom"] == "Bacteria"
# Match explicit organelle taxon labels at any rank, not arbitrary substrings.
is_organelle <- apply(tax, 1L, function(x) any(tolower(trimws(x[!is.na(x)])) %in% c("mitochondria", "mitochondrion", "chloroplast", "chloroplasts")))
keep_bacterial <- is_bacteria & !is_organelle
genus_label <- tax[, "Genus"]
unknown_pattern <- "^(uncultured|unclassified|unidentified|unknown|norank|metagenome|environmental)([ _-]|$)"
known_genus <- !is.na(genus_label) & nzchar(trimws(genus_label)) &
  !tolower(trimws(genus_label)) %in% c("na", "n/a", "none") &
  !grepl(unknown_pattern, genus_label, ignore.case = TRUE)
keep_genus <- keep_bacterial & known_genus
lineage_key <- function(x) {
  values <- ifelse(is.na(x) | !nzchar(trimws(x)), "<unassigned>", x)
  paste(paste0(ranks, "=", values), collapse = "|")
}
full_lineage <- apply(tax, 1L, lineage_key)
genus_id <- ifelse(keep_genus, paste0("SILVA138.2|", full_lineage), NA_character_)
decision <- ifelse(is_organelle, "excluded_organelle",
                    ifelse(!is_bacteria, "excluded_nonbacterial_or_unknown_domain",
                           ifelse(!known_genus, "bacterial_unassigned_genus", "included_bacterial_genus")))
tax_table <- data.frame(asv_id = key$asv_id, as.data.frame(tax, check.names = FALSE),
                        full_lineage = full_lineage, genus_id = genus_id,
                        included_bacterial = keep_bacterial, included_genus = keep_genus,
                        decision = decision, check.names = FALSE)
write_tsv(tax_table, "asv_taxonomy.tsv")
write_tsv(data.frame(asv_id = key$asv_id, as.data.frame(boot, check.names = FALSE), check.names = FALSE), "taxonomy_bootstrap.tsv")
sample_totals <- function(mask) as.numeric(rowSums(seqtab[, mask, drop = FALSE]))
total_nonchim <- as.numeric(rowSums(seqtab))
total_bacterial <- sample_totals(keep_bacterial)
assigned_genus <- sample_totals(keep_genus)
tracking <- data.frame(sample_id = meta$sample_id, study_id = meta$study_id, group = meta$group,
                        total_nonchim_reads = total_nonchim,
                        total_bacterial_reads = total_bacterial,
                        assigned_genus_reads = assigned_genus,
                        bacterial_unassigned_genus_reads = total_bacterial - assigned_genus,
                        excluded_non_target_reads = total_nonchim - total_bacterial,
                        genus_assignment_fraction_of_bacterial = ifelse(total_bacterial > 0, assigned_genus / total_bacterial, NA_real_),
                        minimum_depth = if (is.null(depth)) rep(NA_real_, nrow(meta)) else rep(depth, nrow(meta)),
                        depth_basis = "total_bacterial_reads", stringsAsFactors = FALSE)
tracking$depth_flag <- if (is.null(depth)) "not_configured" else ifelse(total_bacterial >= depth, "pass", "below_minimum")
tracking$depth_flag[total_bacterial == 0] <- "zero_bacterial_reads"
tracking$zero_assigned_genus_reads <- assigned_genus == 0
write_tsv(tracking, "sample_taxonomy_tracking.tsv")
write_counts <- function(mat, ids, filename, id_column) {
  frame <- as.data.frame(mat, check.names = FALSE)
  id_frame <- data.frame(ids, stringsAsFactors = FALSE)
  names(id_frame) <- id_column
  write_tsv(cbind(id_frame, frame), filename)
}
write_counts(t(seqtab[, keep_bacterial, drop = FALSE]), key$asv_id[keep_bacterial], "bacterial_asv_counts.tsv", "asv_id")
unknown_bacterial <- keep_bacterial & !known_genus
write_counts(t(seqtab[, unknown_bacterial, drop = FALSE]), key$asv_id[unknown_bacterial], "unclassified_bacterial_asv_counts.tsv", "asv_id")
if (any(keep_genus)) {
  genus_counts <- rowsum(t(seqtab[, keep_genus, drop = FALSE]), group = genus_id[keep_genus], reorder = TRUE)
  genus_counts <- genus_counts[order(rownames(genus_counts)), meta$sample_id, drop = FALSE]
} else {
  genus_counts <- matrix(numeric(), nrow = 0L, ncol = nrow(meta), dimnames = list(character(), meta$sample_id))
}
if (!isTRUE(all.equal(as.numeric(colSums(genus_counts)), assigned_genus, check.attributes = FALSE))) stop("Genus aggregation failed the read-count conservation check.", call. = FALSE)
write_counts(genus_counts, rownames(genus_counts), "genus_counts.tsv", "genus_id")
genus_tax <- tax_table[match(rownames(genus_counts), tax_table$genus_id), c("genus_id", ranks, "full_lineage"), drop = FALSE]
rownames(genus_tax) <- NULL
write_tsv(genus_tax, "genus_taxonomy.tsv")
relative <- sweep(genus_counts, 2L, total_bacterial, "/")
relative[, total_bacterial == 0] <- NA_real_
write_counts(relative, rownames(genus_counts), "genus_relative_to_total_bacterial.tsv", "genus_id")
provenance <- data.frame(database = "SILVA 138.2 DADA2 toGenus", training_file = training_file,
                          training_file_md5 = training_md5,
                          source_url = training_source$source_url,
                          official_distribution = training_source$distribution,
                          min_bootstrap = 50, try_reverse_complement = TRUE,
                          dada2_version = as.character(utils::packageVersion("dada2")),
                          timestamp_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
write_tsv(provenance, "taxonomy_provenance.tsv")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  "genus_counts.tsv: first column genus_id, remaining columns sample_id; counts are unrarefied integers.",
  "genus_id includes the complete assigned lineage and database version, so unidentified labels are not merged into one fake genus.",
  "Only explicitly assigned Bacteria without explicit organelle labels enter bacterial tables. This is the prespecified target for this project, not a universal rule for microbiome studies.",
  "Bacterial ASVs without a usable genus label are retained separately with their ASV IDs and full parent taxonomy. They are excluded from genus_counts.tsv.",
  "genus_relative_to_total_bacterial.tsv uses all retained bacterial reads as denominator. Columns can sum to less than one because unassigned bacterial genera are not hidden or renormalized away.",
  "minimum_depth flags use total_bacterial_reads. This script does not remove samples; review and document exclusions before downstream modelling.",
  paste("The training file MD5 and official distribution were:", training_md5, training_source$distribution),
  "No species calls, absolute-abundance inference or clinical/barrier predictions are performed."
), file.path(out_dir, "READ_ME.txt"))
if (!any(keep_genus)) stop("No bacterial genera were assigned. Audit files were saved; review orientation, reference and sequence content before proceeding.", call. = FALSE)
if (any(tracking$zero_assigned_genus_reads)) warning("At least one sample has no assigned genus counts. Review sample_taxonomy_tracking.tsv before modelling.")
message("Taxonomy and genus tables written to: ", out_dir)
