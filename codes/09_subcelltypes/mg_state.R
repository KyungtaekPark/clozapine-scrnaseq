# MG states: animal-level composition and within-state differential expression.
# Run mg.R first for the original cluster-level checkpoint and Supplementary Figure 5.
library(Seurat)
library(edgeR)
library(limma)
if (R.Version()$major != "4" || as.character(packageVersion("Seurat")) != "4.4.0")
  stop("Use R 4.x and Seurat 4.4.0 as in the original analysis.")

args <- commandArgs(trailingOnly=FALSE)
f <- grep("^--file=", args, value=TRUE)
script <- if (length(f)) sub("^--file=", "", f[1L]) else if ("-f" %in% args) args[match("-f", args)+1L] else NULL
if (is.null(script)) stop("Run this file using Rscript or R -f.")
code_dir <- dirname(dirname(normalizePath(script, mustWork=TRUE)))
root <- if (basename(code_dir) %in% c("codes", "codes_public")) dirname(code_dir) else code_dir
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT", root), mustWork=TRUE)
setwd(project_dir)

data_root <- Sys.getenv("FIG_DATA_ROOT", Sys.getenv("CLOZ_DATA", ""))
roots <- unique(c(if (nzchar(data_root)) path.expand(data_root), project_dir))
old <- file.path(roots, "05_subcelltype", "schizo_merge_afbc_MG_add_pseudotime.rds")
old <- old[file.exists(old)]
if (!length(old)) stop("Cannot find the MG pseudotime checkpoint from mg.R; check FIG_DATA_ROOT.")
schizo_mg <- readRDS(old[1L])
required <- c("COBRA_snn_res.0.5", "pseudotime", "ind", "pheno", "batch")
if (!all(required %in% names(schizo_mg[[]]))) stop("Missing MG checkpoint metadata: ", paste(setdiff(required, names(schizo_mg[[]])), collapse=", "))
key <- c("2"="M0", "1"="M0", "14"="M0", "3"="M1", "6"="M2")
cl <- as.character(schizo_mg$COBRA_snn_res.0.5)
if (anyNA(cl) || !setequal(unique(cl), names(key))) stop("Expected MG fine clusters 2, 1, 14, 3 and 6.")
# Use a separate state checkpoint. Archived unsuffixed objects may have older
# intermediate labels; the fine-cluster IDs are the authoritative mapping.
schizo_mg$mg_state <- factor(unname(key[cl]), levels=c("M0","M1","M2"))
dir.create("05_subcelltype", recursive=TRUE, showWarnings=FALSE)
saveRDS(schizo_mg, file.path(project_dir,"05_subcelltype","schizo_merge_afbc_MG_add_pseudotime_states.rds"))

# Figure 4C: there is one observation per animal for each state.
states_C <- c("M0", "M1", "M2")
groups_C <- c("Control", "Clozapine")
meta <- schizo_mg@meta.data[, c("ind", "pheno", "batch", "mg_state"), drop=FALSE]
meta[] <- lapply(meta, as.character)
if (!nrow(meta) || anyNA(meta) || any(!nzchar(as.matrix(meta))) ||
    !all(meta$mg_state %in% states_C) || !setequal(meta$pheno, groups_C))
  stop("Check animal IDs, batches, treatment groups and MG state assignments.")
animals <- unique(meta[, c("ind", "pheno", "batch")])
if (anyDuplicated(animals$ind)) stop("An animal is assigned to more than one treatment or batch.")
animals <- animals[order(animals$ind), , drop=FALSE]
animals$batch <- factor(animals$batch)
animals$pheno <- factor(animals$pheno, levels=groups_C)
animals$cloz <- as.integer(animals$pheno == "Clozapine")
if (nlevels(animals$batch) < 2L) stop("At least two batches are required for this batch-adjusted analysis.")
design_C <- model.matrix(~ cloz + batch, animals)
if (qr(design_C)$rank != ncol(design_C) || nrow(design_C) <= ncol(design_C))
  stop("The batch-adjusted treatment effect is not estimable.")

tab <- table(ind=factor(meta$ind, levels=animals$ind), mg_state=factor(meta$mg_state, levels=states_C))
freq <- as.data.frame(tab, responseName="count")
i <- match(as.character(freq$ind), animals$ind)
freq$total <- as.integer(rowSums(tab)[as.character(freq$ind)])
freq$freq <- freq$count / freq$total
freq$pheno <- animals$pheno[i]
freq$batch <- animals$batch[i]
freq$cloz <- animals$cloz[i]
stopifnot(sum(freq$count) == nrow(meta), all(abs(tapply(freq$freq, freq$ind, sum) - 1) < 1e-10))

test_state_C <- function(s) {
  d <- freq[freq$mg_state == s, , drop=FALSE]
  out <- data.frame(cluster=s, beta_pheno=NA_real_, pval=NA_real_, status="constant")
  if (length(unique(d$freq)) < 2L) return(out)
  fit <- MASS::rlm(freq ~ cloz + batch, data=d, maxit=100)
  if (!isTRUE(fit$converged)) { out$status <- "not_converged"; return(out) }
  out$beta_pheno <- unname(coef(fit)["cloz"])
  if (!is.finite(fit$s) || fit$s <= 0) { out$status <- "zero_scale"; return(out) }
  sm <- summary(fit)
  se <- sm$coefficients["cloz", "Std. Error"]
  if (!is.finite(se) || se <= 0) { out$status <- "invalid_se"; return(out) }
  out$pval <- 2 * pt(-abs(out$beta_pheno / se), df=sm$df[2L])
  out$status <- "ok"
  out
}
res_freq <- do.call(rbind, lapply(states_C, test_state_C))
res_freq$fdr <- p.adjust(res_freq$pval, method="BH", n=length(states_C))
res_freq <- res_freq[, c("cluster", "pval", "fdr", "beta_pheno", "status")]
dir.create("results/frequency", recursive=TRUE, showWarnings=FALSE)
write.table(res_freq, "results/frequency/mg_state.txt", sep="\t", quote=FALSE, row.names=FALSE)
write.table(freq[, c("ind","pheno","batch","mg_state","count","total","freq")],
            "results/frequency/mg_state_by_animal.tsv", sep="\t", quote=FALSE, row.names=FALSE)
print(res_freq, row.names=FALSE)

# Figure 4D: sum raw RNA counts by animal and state before fitting any model.
cnt <- GetAssayData(schizo_mg, assay="RNA", slot="counts")
if (!setequal(colnames(cnt), rownames(meta))) stop("Cell IDs in counts and metadata do not match.")
cm <- meta[colnames(cnt), c("ind","mg_state","pheno","batch"), drop=FALSE]
colnames(cm) <- c("individual","subcluster","condition","batch")
cm$pb_id <- paste(cm$individual, cm$subcluster, sep="___")
pb <- factor(cm$pb_id, levels=unique(cm$pb_id))
membership <- Matrix::sparse.model.matrix(~ 0 + pb)
colnames(membership) <- levels(pb)
counts <- cnt %*% membership
sm <- cm[!duplicated(cm$pb_id), c("pb_id","individual","subcluster","condition","batch"), drop=FALSE]
rownames(sm) <- sm$pb_id
stopifnot(identical(colnames(counts), rownames(sm)))
out <- file.path("results","deg_pseudobulk","mg")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
saveRDS(list(counts=counts, coldata=sm), file.path(out, "gene_by_animal_state.rds"))
out <- file.path(out, "limma_voom")
dir.create(out, recursive=TRUE, showWarnings=FALSE)

run_limma_state <- function(state) {
  d <- sm[sm$subcluster == state, , drop=FALSE]
  d$condition <- factor(d$condition, levels=groups_C)
  d$batch <- droplevels(factor(d$batch))
  formula <- if (nlevels(d$batch)>1L) ~ condition + batch else ~ condition
  design <- model.matrix(formula, d)
  if (!all(table(d$condition)>0L) || nrow(design)<=ncol(design) || qr(design)$rank<ncol(design))
    stop(state, ": treatment effect is not estimable.")
  y <- DGEList(counts=as.matrix(counts[, rownames(d), drop=FALSE]))
  keep <- filterByExpr(y, design=design)
  if (!any(keep)) stop(state, ": no testable genes.")
  y <- calcNormFactors(y[keep, , keep.lib.sizes=FALSE], method="TMM")
  v <- voom(y, design=design, plot=FALSE)
  fit <- eBayes(lmFit(v, design=design), robust=TRUE)
  res <- topTable(fit, coef="conditionClozapine", number=Inf, sort.by="none")
  res$gene <- rownames(res)
  res$significant <- is.finite(res$adj.P.Val) & res$adj.P.Val < 0.05 & is.finite(res$logFC) & res$logFC != 0
  res$direction <- ifelse(res$logFC > 0, "Clozapine", "Control")
  res <- res[order(res$adj.P.Val, -abs(res$logFC)), c("gene","logFC","AveExpr","t","P.Value","adj.P.Val","B","significant","direction")]
  deg <- res[res$significant, , drop=FALSE]
  up <- deg[deg$logFC > 0, , drop=FALSE]
  down <- deg[deg$logFC < 0, , drop=FALSE]
  tables <- list(all=res, DEG=deg, Clozapine_up=up, Control_up=down)
  for (nm in names(tables)) write.csv(tables[[nm]], file.path(out, paste0(state,"_limma_",nm,".csv")), row.names=FALSE)
  data.frame(state=state, method="limma_voom_pseudobulk", status="success", message="",
             n_control=sum(d$condition=="Control"), n_clozapine=sum(d$condition=="Clozapine"),
             n_pseudobulk=nrow(d), n_genes_tested=nrow(res), n_clozapine_up=nrow(up), n_control_up=nrow(down))
}

limma_summary <- do.call(rbind, lapply(states_C, function(s) tryCatch(run_limma_state(s), error=function(e)
  data.frame(state=s, method="limma_voom_pseudobulk", status="error", message=conditionMessage(e),
             n_control=NA_integer_, n_clozapine=NA_integer_, n_pseudobulk=NA_integer_,
             n_genes_tested=NA_integer_, n_clozapine_up=NA_integer_, n_control_up=NA_integer_))))
write.csv(limma_summary, file.path(out, "limma_state_summary.csv"), row.names=FALSE)
print(limma_summary, row.names=FALSE)
if (any(limma_summary$status!="success")) stop("Some MG states failed; see limma_state_summary.csv before running GSEA.")
