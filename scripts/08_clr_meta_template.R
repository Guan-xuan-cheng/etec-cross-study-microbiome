# Pig ETEC public-data project: exploratory CLR effect meta-analysis.
# Requires completed experimental-unit and sequencing-QC audits.
# Usage: Rscript 08_clr_meta_template.R genus_counts.tsv sample_manifest.tsv audit.json out_dir
# Packages to install once: install.packages(c("jsonlite", "metafor"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Expected: genus_counts.tsv sample_manifest.tsv audit.json out_dir")
for (pkg in c("jsonlite", "metafor")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install required package: ", pkg)
}
out_dir <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, name) {
  utils::write.table(x, file.path(out_dir, name), sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

audit <- jsonlite::fromJSON(args[3])
required_checks <- c(
  "metadata_audit_passed", "no_repeated_or_shared_units_in_primary",
  "experiment_id_mapping_verified", "genus_assignment_harmonized",
  "sequence_qc_passed", "design_compatible_with_unadjusted_independent_groups"
)
failed <- required_checks[!vapply(required_checks, function(nm) isTRUE(audit[[nm]]), logical(1))]
conditional_independence <- isTRUE(audit$conditional_independence_reviewed) &&
  length(audit$conditional_inclusion_studies) > 0L &&
  is.character(audit$independence_limitations) && length(audit$independence_limitations) == 1L &&
  nzchar(audit$independence_limitations)
if (!isTRUE(audit$independent_units_verified) && !conditional_independence) {
  failed <- c(failed, "independent_units_verified_or_explicit_conditional_independence_review")
}
if (length(failed)) stop("Resolve data/design checks first: ", paste(failed, collapse = ", "))
if (is.null(audit$analysis_notes) || !nzchar(audit$analysis_notes) || grepl("TO_REVIEW",audit$analysis_notes,fixed=TRUE)) {
  stop("audit.json must describe the evidence for the experimental unit and group mapping.")
}

# These are explicit project choices, NOT universally validated thresholds.
cfg <- list(prevalence = 0.50, min_reference_taxa = 10L,
            min_n_per_group = 5L, min_studies = 3L,
            pseudocount = 0.5, sensitivity_pseudocounts = c(0.1, 1),
            permutation_exact_limit = 200000L, permutation_B = 9999L,
            seed = 20261122L)
jsonlite::write_json(cfg, file.path(out_dir, "analysis_parameters.json"), pretty = TRUE, auto_unbox = TRUE)
file.copy(args[3], file.path(out_dir, "audit_used.json"), overwrite = TRUE)

tab <- utils::read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
meta <- utils::read.delim(args[2], check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(tab) < 3L || names(tab)[1] != "genus_id") stop("Counts: first column must be genus_id.")
req_meta <- c("sample_id", "study_id", "experiment_id", "independent_unit_id",
              "group", "primary_include", "qc_pass")
if (!all(req_meta %in% names(meta))) stop("Missing metadata columns: ", paste(setdiff(req_meta, names(meta)), collapse = ", "))
if (anyDuplicated(tab$genus_id) || anyDuplicated(names(tab)[-1]) || anyDuplicated(meta$sample_id)) {
  stop("Duplicate taxon or sample identifiers; resolve before analysis.")
}
if (any(!nzchar(tab$genus_id)) || any(!nzchar(meta$sample_id))) stop("Blank taxon or sample identifiers.")
if (anyNA(tab) || anyNA(meta[, req_meta])) stop("Missing values in counts or required metadata.")
if (!all(vapply(tab[-1], is.numeric, logical(1)))) stop("All count columns must be numeric.")
counts <- as.matrix(tab[-1]); rownames(counts) <- tab$genus_id
if (any(!is.finite(counts)) || any(counts < 0) || any(abs(counts - round(counts)) > 1e-8)) {
  stop("Input must contain nonnegative integer counts, not relative abundances or CLR values.")
}
if (!all(meta$primary_include %in% c(0, 1)) || !all(meta$qc_pass %in% c(0, 1))) {
  stop("primary_include and qc_pass must be 0/1.")
}
meta <- meta[meta$primary_include == 1 & meta$qc_pass == 1, , drop = FALSE]
if (!all(meta$group %in% c("control", "ETEC"))) stop("Primary rows must be control or ETEC.")
if (!all(meta$sample_id %in% colnames(counts))) stop("Some primary samples have no count column.")
if (any(!nzchar(meta$independent_unit_id))) stop("Every primary sample needs an audited independent_unit_id.")
if (anyDuplicated(paste(meta$study_id, meta$independent_unit_id, sep = "::"))) {
  stop("Repeated experimental units detected. This template assumes independent terminal samples.")
}
mapping <- unique(meta[, c("study_id", "experiment_id")])
if (anyDuplicated(mapping$study_id) || anyDuplicated(mapping$experiment_id)) {
  stop("Use one study_id per independent experiment. Resolve shared experiments across accessions.")
}
counts <- counts[, meta$sample_id, drop = FALSE]
if (any(colSums(counts) == 0)) stop("At least one sample has zero genus-assigned reads.")
studies <- sort(unique(meta$study_id))
if (length(studies) < cfg$min_studies) stop("Fewer than three eligible independent experiments.")
n_table <- as.data.frame.matrix(table(factor(meta$study_id, levels = studies),
                                     factor(meta$group, levels = c("control", "ETEC"))))
n_table$study_id <- rownames(n_table); rownames(n_table) <- NULL
write_tsv(n_table, "study_sample_counts.tsv")
if (any(n_table$control < cfg$min_n_per_group | n_table$ETEC < cfg$min_n_per_group)) {
  stop("At least one group has fewer than five independent units. Review protocol before proceeding.")
}

# Selection uses pooled primary samples within each study, WITHOUT treatment labels.
# The same reference set is used in every primary-study CLR transformation.
prev <- vapply(studies, function(st) rowMeans(counts[, meta$study_id == st, drop = FALSE] > 0),
               numeric(nrow(counts)))
rownames(prev) <- rownames(counts); colnames(prev) <- paste0("prevalence_", studies)
keep <- apply(prev >= cfg$prevalence, 1, all)
filter_log <- data.frame(genus_id = rownames(counts), prev, retained_reference = keep, check.names = FALSE)
write_tsv(filter_log, "genus_filter_log.tsv")
reference <- rownames(counts)[keep]
write_tsv(data.frame(genus_id = reference), "reference_taxa.tsv")
if (length(reference) < cfg$min_reference_taxa) {
  stop("Fewer than ten common genera. Inspect taxonomy/sparsity; do not relax filters to gain significance.")
}
counts_ref <- counts[reference, , drop = FALSE]
write_tsv(meta, "primary_manifest_used.tsv")

make_clr <- function(pseudo) {
  log_counts <- log(counts_ref + pseudo) # natural logarithm
  sweep(log_counts, 2, colMeans(log_counts), FUN = "-")
}

# Optional independent-label permutation. This tests exchangeability / a sharp randomization null.
# It does NOT calibrate the subsequent HKSJ meta-analysis P value.
allow_perm <- isTRUE(audit$allow_unrestricted_permutation)
if (allow_perm && "randomization_block" %in% names(meta) && any(!is.na(meta$randomization_block) & nzchar(meta$randomization_block))) {
  stop("Known randomization blocks require restricted permutations; unrestricted template cannot be used.")
}
set.seed(cfg$seed)
permutation_indices <- lapply(studies, function(st) {
  m <- meta[meta$study_id == st, , drop = FALSE]
  if (!allow_perm) return(NULL)
  n <- nrow(m); ne <- sum(m$group == "ETEC")
  if (choose(n, ne) <= cfg$permutation_exact_limit) {
    list(idx = combn(n, ne), exact = TRUE)
  } else {
    list(idx = replicate(cfg$permutation_B, sample.int(n, ne)), exact = FALSE)
  }
})
names(permutation_indices) <- studies

study_effects <- function(clr, do_perm = FALSE) {
  rows <- list(); rr <- 1L
  for (st in studies) {
    ids <- which(meta$study_id == st)
    grp <- meta$group[ids]
    ie <- which(grp == "ETEC"); ic <- which(grp == "control")
    ne <- length(ie); nc <- length(ic)
    for (g in rownames(clr)) {
      x <- as.numeric(clr[g, ids])
      ve <- stats::var(x[ie]); vc <- stats::var(x[ic])
      d <- mean(x[ie]) - mean(x[ic]); v <- ve/ne + vc/nc
      estimable <- is.finite(v) && v > 0
      se <- if (estimable) sqrt(v) else NA_real_
      df <- if (estimable) v^2 / ((ve/ne)^2/(ne-1) + (vc/nc)^2/(nc-1)) else NA_real_
      ci <- if (estimable) d + c(-1,1)*stats::qt(0.975, df)*se else c(NA_real_,NA_real_)
      p_welch <- if (estimable) 2*stats::pt(-abs(d/se), df) else NA_real_
      p_perm <- NA_real_; perm_method <- "not_run"; perm_n <- 0L
      if (do_perm && allow_perm) {
        pm <- permutation_indices[[st]]
        pm_mean_e <- colMeans(matrix(x[pm$idx], nrow = ne))
        pm_d <- pm_mean_e - (sum(x) - ne*pm_mean_e)/nc
        extreme <- sum(abs(pm_d) >= abs(d) - 1e-12)
        perm_n <- length(pm_d)
        p_perm <- if (pm$exact) extreme/perm_n else (extreme+1)/(perm_n+1)
        perm_method <- if (pm$exact) "exact_unrestricted" else "MC_unrestricted_plus_one"
      }
      ce <- as.numeric(counts_ref[g, ids[ie]]); cc <- as.numeric(counts_ref[g, ids[ic]])
      # A label-aware estimability gate is kept separate from the label-blind reference set.
      # It is an operational safeguard, not proof of biological absence or sufficient power.
      meta_ok <- estimable && sum(cc>0)>=2L && sum(ce>0)>=2L
      rows[[rr]] <- data.frame(study_id=st, genus_id=g, n_control=nc, n_ETEC=ne,
        mean_clr_control=mean(x[ic]), mean_clr_ETEC=mean(x[ie]),
        effect_ln_ratio=d, se=se, variance=v, ci_low=ci[1], ci_high=ci[2],
        welch_df=df, p_welch=p_welch, p_permutation=p_perm,
        permutation_method=perm_method, permutation_count=perm_n,
        prevalence_control=mean(cc>0), prevalence_ETEC=mean(ce>0),
        nonzero_control=sum(cc>0), nonzero_ETEC=sum(ce>0),
        zero_heavy_group=(mean(cc==0)>=0.5 || mean(ce==0)>=0.5),
        estimable=estimable, eligible_for_meta=meta_ok,
        eligibility_reason=if(meta_ok) "eligible" else if(!estimable) "zero_or_invalid_variance" else "fewer_than_two_nonzero_in_a_group",
        stringsAsFactors=FALSE)
      rr <- rr+1L
    }
  }
  do.call(rbind, rows)
}

fit_meta <- function(d) {
  d <- d[d$eligible_for_meta & is.finite(d$effect_ln_ratio) & is.finite(d$se) & d$se > 0, , drop = FALSE]
  if (nrow(d) < cfg$min_studies) return(NULL)
  metafor::rma.uni(yi=d$effect_ln_ratio, sei=d$se, method="REML", test="knha", slab=d$study_id)
}
meta_table <- function(effects) {
  ans <- lapply(reference, function(g) {
    d <- effects[effects$genus_id == g, , drop = FALSE]
    m <- fit_meta(d)
    if (is.null(m)) return(data.frame(genus_id=g,k=sum(d$eligible_for_meta),effect_ln_ratio=NA,se=NA,
      ci_low=NA,ci_high=NA,p_hksj=NA,tau2=NA,I2=NA,p_Q=NA,
      n_direction_agree=NA,all_studies_direction_agree=NA,
      ci_low_adhoc=NA,ci_high_adhoc=NA,p_adhoc=NA,status="k_lt_3"))
    use <- d[d$eligible_for_meta & is.finite(d$se)&d$se>0, , drop=FALSE]
    ma <- metafor::rma.uni(yi=use$effect_ln_ratio, sei=use$se,
                           method="REML", test="adhoc", slab=use$study_id)
    pooled <- as.numeric(m$b)
    nd <- sum(sign(use$effect_ln_ratio)==sign(pooled))
    data.frame(genus_id=g,k=m$k,effect_ln_ratio=pooled,se=m$se,
      ci_low=m$ci.lb,ci_high=m$ci.ub,p_hksj=m$pval,tau2=m$tau2,I2=m$I2,p_Q=m$QEp,
      n_direction_agree=nd,all_studies_direction_agree=(nd==m$k),
      ci_low_adhoc=ma$ci.lb,ci_high_adhoc=ma$ci.ub,p_adhoc=ma$pval,status="estimated")
  })
  ans <- do.call(rbind, ans)
  # One family: all common genera with estimable meta-analysis. Never prefilter by study P values.
  ok <- is.finite(ans$p_hksj)
  ans$q_BH <- NA_real_; ans$q_BY_sensitivity <- NA_real_
  ans$q_BH[ok] <- stats::p.adjust(ans$p_hksj[ok], method="BH")
  ans$q_BY_sensitivity[ok] <- stats::p.adjust(ans$p_hksj[ok], method="BY")
  ans[order(ans$q_BH, na.last=TRUE), ]
}

clr <- make_clr(cfg$pseudocount)
write_tsv(data.frame(genus_id=rownames(clr),clr,check.names=FALSE), "clr_values.tsv")
effects <- study_effects(clr, do_perm = TRUE)
write_tsv(effects, "logratio_effects.tsv")
pooled <- meta_table(effects)
write_tsv(pooled, "meta_results.tsv")

# LOSO stability: keep the main-analysis reference set FIXED. This is NOT held-out validation.
loso <- list(); j <- 1L
for (g in reference) for (omitted in studies) {
  d <- effects[effects$genus_id==g & effects$study_id!=omitted, , drop=FALSE]
  m <- fit_meta(d)
  full <- pooled$effect_ln_ratio[match(g,pooled$genus_id)]
  loso[[j]] <- data.frame(genus_id=g,omitted_study=omitted,k=sum(d$eligible_for_meta),
    effect_ln_ratio=if(is.null(m)) NA_real_ else as.numeric(m$b),
    ci_low=if(is.null(m)) NA_real_ else m$ci.lb,
    ci_high=if(is.null(m)) NA_real_ else m$ci.ub,
    same_direction_as_full=if(is.null(m)) NA else sign(as.numeric(m$b))==sign(full),
    status=if(is.null(m)) "k_lt_3_no_meta" else "estimated")
  j <- j+1L
}
write_tsv(do.call(rbind,loso), "loso_results.tsv")

sens <- lapply(cfg$sensitivity_pseudocounts, function(pc) {
  tmp <- meta_table(study_effects(make_clr(pc), do_perm=FALSE))
  tmp$pseudocount <- pc
  tmp
})
write_tsv(do.call(rbind,sens), "pseudocount_sensitivity_meta.tsv")

# All eligible genera are shown, one per page: no cherry-picking based on significance.
grDevices::pdf(file.path(out_dir,"forest_all_common_genera.pdf"),width=8,height=6,onefile=TRUE)
for (g in reference) {
  d <- effects[effects$genus_id==g,,drop=FALSE]
  m <- fit_meta(d)
  if (is.null(m)) next
  d <- d[d$eligible_for_meta & is.finite(d$se)&d$se>0,,drop=FALSE]
  display_name <- sub("^.*[;|]", "", g)
  metafor::forest(x=d$effect_ln_ratio,ci.lb=d$ci_low,ci.ub=d$ci_high,
    slab=d$study_id,main=display_name,
    xlab="CLR mean difference (ETEC - control; natural log)",
    ylim=c(-2,nrow(d)+3),rows=nrow(d):1,digits=2)
  metafor::addpoly(m,row=-1,mlab="REML / HKSJ; exploratory")
}
grDevices::dev.off()
writeLines(capture.output(utils::sessionInfo()),file.path(out_dir,"sessionInfo.txt"))
writeLines(c(
  "Exploratory analysis; small within-study samples and few studies limit inference.",
  "CLR effects are changes relative to the fixed common-genus geometric mean, not absolute bacterial loads.",
  "Study-level permutation P values do not calibrate the meta-analysis P values.",
  "Primary BH adjustment and BY sensitivity are reported; neither repairs misspecified designs or biased measurements.",
  "LOSO fixes the complete-data reference set for stability; it is not external validation.",
  "Intervention validation is not implemented here: define all feature filters/reference sets on training studies only.",
  "Do not alter filters, pseudocounts or contrasts after inspecting significance."
),file.path(out_dir,"interpretation_limits.txt"))
message("Analysis files written to: ",normalizePath(out_dir))
