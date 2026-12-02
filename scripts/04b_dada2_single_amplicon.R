#!/usr/bin/env Rscript
# DADA2 for reviewed single-read FASTQ data; no paired-end merging.
# read_layout=single_amplicon: deposited merged amplicons.
# read_layout=single_end: one unmerged mate; ASVs cover only that mate.
options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/04b_dada2_single_amplicon.R config.json")
for (pkg in c("jsonlite", "dada2", "ggplot2")) if (!requireNamespace(pkg, quietly=TRUE)) stop("Missing package: ", pkg)
config_path <- normalizePath(args[[1]], mustWork=TRUE)
project_root <- normalizePath(file.path(dirname(config_path), ".."), mustWork=TRUE)
cfg <- jsonlite::fromJSON(config_path, simplifyVector=TRUE)
resolve_path <- function(x, must_exist=FALSE) {
  if (!is.character(x) || length(x)!=1L || is.na(x) || !nzchar(x)) stop("Missing path")
  p <- if (grepl("^(/|[A-Za-z]:[/\\\\])",x)) x else file.path(project_root,x)
  if (must_exist) normalizePath(p,mustWork=TRUE) else p
}
whole <- function(x,name,min=0) {
  if (!is.numeric(x)||length(x)!=1L||is.na(x)||!is.finite(x)||x<min||x!=floor(x)) stop(name," must be a whole number")
  as.integer(x)
}
if (!cfg$read_layout %in% c("single_amplicon","single_end") || !isTRUE(cfg$primers_reviewed) || !identical(cfg$primer_action,"already_removed")) stop("Reviewed single-read, already-primer-trimmed input is required")
if (!isTRUE(cfg$truncation_reviewed)) stop("Review quality before setting truncation_reviewed=true")
trunc_len <- whole(cfg$trunc_len,"trunc_len")
trunc_q <- whole(cfg$trunc_q,"trunc_q")
threads <- whole(cfg$threads,"threads",1)
if (!is.numeric(cfg$max_ee)||length(cfg$max_ee)!=1L||!is.finite(cfg$max_ee)||cfg$max_ee<=0) stop("max_ee must be positive")
has_min <- !is.null(cfg$expected_amplicon_min); has_max <- !is.null(cfg$expected_amplicon_max)
if (xor(has_min,has_max)) stop("Specify both expected_amplicon_min/max or neither")
meta_path <- resolve_path(cfg$processed_manifest,TRUE)
meta <- read.delim(meta_path,sep="\t",quote="",comment.char="",colClasses="character",check.names=FALSE,na.strings=character())
required <- c("sample_id","study_id","group","run_accession","fastq_1")
if (!all(required %in% names(meta)) || nrow(meta)<2L || anyDuplicated(meta$sample_id) || anyDuplicated(meta$run_accession)) stop("Invalid metadata")
if (length(unique(meta$study_id))!=1L || !identical(unique(meta$study_id),cfg$study_id)) stop("One matching study is required")
prep_fields <- c("input_processing","pair_validation_scope","source_manifest_md5","preparation_key","processed_md5_1")
if (!all(prep_fields %in% names(meta))) stop("Preparation fields are missing")
expected_key <- paste("already_removed",cfg$forward_primer,cfg$reverse_primer,cfg$prepared_dir,sep="|")
if (any(meta$input_processing!="already_removed") || any(meta$preparation_key!=expected_key) || any(meta$pair_validation_scope!="all_records_single_fastq_passed")) stop("Preparation mismatch")
if (any(meta$source_manifest_md5 != unname(tools::md5sum(resolve_path(cfg$manifest,TRUE))))) stop("Source manifest changed")
fn <- vapply(meta$fastq_1,resolve_path,character(1),must_exist=TRUE)
if (any(unname(tools::md5sum(fn)) != meta$processed_md5_1)) stop("Processed FASTQ bytes changed")
names(fn) <- meta$sample_id
out_dir <- file.path(resolve_path(cfg$output_dir),"dada2")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
if (file.exists(file.path(out_dir,"seqtab_nochim.rds"))) stop("Completed output exists; use a new output_dir")
filtered_dir <- file.path(out_dir,"filtered"); dir.create(filtered_dir,showWarnings=FALSE)
filt <- file.path(filtered_dir,paste0(meta$sample_id,"_filtered.fastq.gz")); names(filt) <- meta$sample_id
write_tsv <- function(x,name) write.table(x,file.path(out_dir,name),sep="\t",quote=FALSE,row.names=FALSE,na="")
write_tsv(meta,"metadata_used.tsv"); file.copy(config_path,file.path(out_dir,"config_used.json"),overwrite=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"sessionInfo_start.txt")); set.seed(20261122)
filt_out <- dada2::filterAndTrim(fn,filt,truncLen=trunc_len,trimLeft=0,maxN=0,maxEE=cfg$max_ee,truncQ=trunc_q,rm.phix=TRUE,compress=TRUE,multithread=threads,verbose=TRUE)
filt_out <- as.matrix(filt_out); if (nrow(filt_out)==1L) filt_out <- t(filt_out)
rownames(filt_out) <- meta$sample_id
write_tsv(data.frame(sample_id=meta$sample_id,filt_out,check.names=FALSE),"filter_tracking.tsv")
if (any(filt_out[,"reads.out"]==0)) stop("Zero reads survived filtering")
err <- dada2::learnErrors(filt,randomize=TRUE,multithread=threads,verbose=1)
saveRDS(err,file.path(out_dir,"error_models.rds"))
p_err <- dada2::plotErrors(err,nominalQ=TRUE)+ggplot2::labs(title=paste(cfg$study_id,"single-amplicon error model"))
pdf(file.path(out_dir,"error_models.pdf"),width=10,height=8); print(p_err); dev.off()
ggplot2::ggsave(file.path(out_dir,"error_model_single.png"),p_err,width=10,height=8,dpi=160)
dd <- dada2::dada(filt,err=err,pool=FALSE,multithread=threads)
seqtab_merged <- dada2::makeSequenceTable(dd)
if (ncol(seqtab_merged)==0L) stop("No denoised sequences")
seqtab_merged <- seqtab_merged[meta$sample_id,,drop=FALSE]
length_table <- function(tab) { lens<-nchar(colnames(tab)); z<-sort(unique(lens)); data.frame(length_bp=z,asv_count=vapply(z,function(i)sum(lens==i),integer(1)),read_count=vapply(z,function(i)sum(tab[,lens==i,drop=FALSE]),numeric(1))) }
write_tsv(length_table(seqtab_merged),"merged_sequence_length_distribution.tsv")
seqtab <- seqtab_merged
if (has_min) { keep<-nchar(colnames(seqtab))>=cfg$expected_amplicon_min & nchar(colnames(seqtab))<=cfg$expected_amplicon_max; if(!any(keep))stop("No sequences in length range"); seqtab<-seqtab[,keep,drop=FALSE] }
seqtab_nochim <- dada2::removeBimeraDenovo(seqtab,method="consensus",multithread=threads,verbose=TRUE)
get_n <- function(x) as.numeric(sum(dada2::getUniques(x)))
tracking <- data.frame(sample_id=meta$sample_id,study_id=meta$study_id,group=meta$group,input_processed_reads=as.numeric(filt_out[,"reads.in"]),filtered_reads=as.numeric(filt_out[,"reads.out"]),denoised_reads=vapply(dd,get_n,numeric(1)),merged_pairs=as.numeric(rowSums(seqtab_merged)),length_kept_pairs=as.numeric(rowSums(seqtab)),nonchim_pairs=as.numeric(rowSums(seqtab_nochim)),check.names=FALSE)
tracking$nonchim_fraction_of_processed <- tracking$nonchim_pairs/tracking$input_processed_reads
tracking$zero_nonchim_reads <- tracking$nonchim_pairs==0
write_tsv(tracking,"read_tracking.tsv"); write_tsv(length_table(seqtab_nochim),"nonchim_sequence_length_distribution.tsv")
asv_ids <- paste0(cfg$study_id,"_ASV",sprintf("%06d",seq_len(ncol(seqtab_nochim))))
write_tsv(data.frame(asv_id=asv_ids,sequence=colnames(seqtab_nochim),length_bp=nchar(colnames(seqtab_nochim))),"asv_key.tsv")
write_tsv(data.frame(asv_id=asv_ids,as.data.frame(t(seqtab_nochim),check.names=FALSE),check.names=FALSE),"asv_counts.tsv")
writeLines(as.vector(rbind(paste0(">",asv_ids),colnames(seqtab_nochim))),file.path(out_dir,"asv_sequences.fasta"))
saveRDS(seqtab_nochim,file.path(out_dir,"seqtab_nochim.rds")); writeLines(capture.output(sessionInfo()),file.path(out_dir,"sessionInfo.txt"))
writeLines(c(paste("Input read_layout:",cfg$read_layout), "No paired-end merging was performed. For single_end input, ASVs cover only the deposited forward mate.","merged_pairs and nonchim_pairs column names are retained only for downstream schema compatibility and denote single reads here.","Review error model, lengths and sample retention before statistical analysis."),file.path(out_dir,"READ_ME.txt"))
message("DADA2 single-amplicon output written to: ",out_dir)
