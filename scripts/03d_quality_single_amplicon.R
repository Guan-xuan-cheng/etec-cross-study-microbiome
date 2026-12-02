#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop("Usage: Rscript scripts/03d_quality_single_amplicon.R config.json")
for(pkg in c("jsonlite","dada2","ggplot2"))if(!requireNamespace(pkg,quietly=TRUE))stop("Missing package: ",pkg)
config_path<-normalizePath(args[[1]],mustWork=TRUE); project_root<-normalizePath(file.path(dirname(config_path),".."),mustWork=TRUE)
cfg<-jsonlite::fromJSON(config_path,simplifyVector=TRUE)
resolve<-function(x){p<-if(grepl("^(/|[A-Za-z]:[/\\\\])",x))x else file.path(project_root,x);normalizePath(p,mustWork=TRUE)}
if(!cfg$read_layout %in% c("single_amplicon","single_end"))stop("Single-amplicon or unmerged single-end config required")
meta<-read.delim(resolve(cfg$manifest),sep="\t",quote="",comment.char="",colClasses="character",check.names=FALSE)
paths<-vapply(meta$fastq_1,resolve,character(1)); out<-file.path(dirname(resolve(cfg$manifest)),"..","..","results",cfg$study_id,"quality","raw"); out<-normalizePath(out,mustWork=FALSE); dir.create(out,recursive=TRUE,showWarnings=FALSE)
pdf(file.path(out,"quality_raw_single_amplicon.pdf"),width=11,height=7,onefile=TRUE)
for(i in seq_along(paths)){message("Quality report: ",meta$sample_id[i]);print(dada2::plotQualityProfile(paths[i],n=10000)+ggplot2::labs(title=paste(cfg$study_id,meta$sample_id[i],"single amplicon",sep=" | ")))}
dev.off(); write.table(meta,file.path(out,"metadata_used.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
file.copy(config_path,file.path(out,"config_used.json"),overwrite=TRUE);writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
message("Quality reports written to: ",out)
