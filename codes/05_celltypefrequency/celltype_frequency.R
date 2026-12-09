# Animal-level cell-type frequencies and revised frequency tests (Supplementary Figure 2D).
# No arguments: run the complete stage. --check-manuscript: check the two revised tables only.
args <- commandArgs(trailingOnly=TRUE)
check_only <- identical(args, "--check-manuscript")
if (length(args) && !check_only) stop("Optional argument: --check-manuscript")
full <- commandArgs(FALSE)
f <- grep("^--file=",full,value=TRUE)
script <- if (length(f)) sub("^--file=","",f[1L]) else if ("-f" %in% full) full[match("-f",full)+1L] else NULL
if (is.null(script)) stop("Use Rscript or R -f.")
repo <- dirname(dirname(dirname(normalizePath(script,mustWork=TRUE))))
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",repo),mustWork=TRUE)
raw_root <- Sys.getenv("FIG_DATA_ROOT",Sys.getenv("CLOZ_DATA",""))
roots <- unique(c(if (nzchar(raw_root)) path.expand(raw_root), project_dir))
merged <- file.path(roots,"04_batchcorrection","schizo_merge_afbc.rds")
merged <- merged[file.exists(merged)]
if (!length(merged)) stop("Missing final merged checkpoint; set FIG_DATA_ROOT to its project tree.")
if (!requireNamespace("MASS",quietly=TRUE) || !requireNamespace("SeuratObject",quietly=TRUE))
  stop("MASS and SeuratObject are required.")
if (!check_only) {
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  if (getRversion() < "4.0" || getRversion() >= "5.0" || utils::packageVersion("Seurat") != "4.4.0")
    stop("Use R 4.x and Seurat 4.4.0 for this archived analysis.")
}
setwd(project_dir)
message("Using ",merged[1L])
schizo_m <- readRDS(merged[1L])
meta <- schizo_m[[]]

freq_revised_fit <- function(meta, field) {
  required <- c(field, "ind", "pheno", "batch")
  if (!all(required %in% names(meta))) stop("Missing metadata: ", paste(setdiff(required, names(meta)), collapse=", "))
  m <- meta[, required, drop=FALSE]
  if (!nrow(m) || anyNA(m) || any(vapply(m, function(z) any(!nzchar(trimws(as.character(z)))), logical(1))))
    stop("Missing animal, group, batch or annotation in ", field)

  # One row per animal; keep zero counts for categories absent from that animal.
  counts <- table(ind=factor(m$ind), cluster=factor(m[[field]]))
  animals <- unique(data.frame(ind=as.character(m$ind), pheno=as.character(m$pheno),
                                batch=as.character(m$batch), stringsAsFactors=FALSE))
  if (anyDuplicated(animals$ind)) stop("Each animal must have exactly one treatment and one batch.")
  animals <- animals[match(rownames(counts), animals$ind), , drop=FALSE]
  if (!setequal(animals$pheno, c("Control","Clozapine"))) stop("Expected both Control and Clozapine.")
  animals$pheno <- as.integer(animals$pheno=="Clozapine")
  animals$batch <- factor(animals$batch)
  if (nlevels(animals$batch)<2L) stop("A batch-adjusted test requires at least two batches.")
  X <- model.matrix(~ pheno + batch, data=animals)
  if (qr(X)$rank != ncol(X) || nrow(X)<=ncol(X)) stop("Cannot estimate treatment after batch adjustment.")
  props <- sweep(counts, 1L, rowSums(counts), "/")  # retained cells of this animal, all types combined

  p <- vapply(seq_len(ncol(props)), function(j) {
    d <- animals
    d$freq <- as.numeric(props[,j])
    if (length(unique(d$freq))<2L) return(NA_real_)
    # Unweighted, default MASS M-estimator; same two-sided t approximation as the author's script.
    fit <- MASS::rlm(freq ~ pheno + batch, data=d)
    if (!isTRUE(fit$converged)) warning("rlm did not converge for ", field, "=", colnames(counts)[j])
    sm <- summary(fit)
    tval <- unname(sm$coefficients["pheno","t value"])
    if (!is.finite(tval)) {
      warning("Undefined robust t statistic for ", field, "=", colnames(counts)[j])
      return(NA_real_)
    }
    2 * stats::pt(-abs(tval), df=sm$df[2L])
  }, numeric(1))
  data.frame(cluster=colnames(counts), pval=p, fdr=stats::p.adjust(p,method="BH"),
             stringsAsFactors=FALSE, row.names=NULL)
}

freq_revised_write <- function(meta, project, reference=NULL) {
  cell <- freq_revised_fit(meta, "celltype")
  cluster <- freq_revised_fit(meta, "COBRA_snn_res.0.5")  # separate BH family
  if (!is.null(reference)) {
    if (!file.exists(reference)) stop("Missing manuscript reference: ",reference)
    ref <- read.delim(reference, stringsAsFactors=FALSE)
    if (anyDuplicated(ref$cluster) || !setequal(ref$cluster,cell$cluster))
      stop("Cell types differ from the manuscript reference; revised tables NOT written.")
    got <- cell[match(ref$cluster,cell$cluster), , drop=FALSE]
    delta <- abs(as.matrix(got[,c("pval","fdr")])-as.matrix(ref[,c("pval","fdr")]))
    if (any(!is.finite(delta)) || max(delta)>1e-7) {
      print(data.frame(celltype=ref$cluster, pval_fitted=got$pval, pval_reference=ref$pval,
                       fdr_fitted=got$fdr, fdr_reference=ref$fdr),row.names=FALSE)
      stop("S2D reference mismatch; revised tables NOT written. Check checkpoint, batch labels and MASS version.")
    }
    message("S2D reference check passed: ",nrow(ref)," cell types, max |difference| = ",signif(max(delta),3L))
  }
  out <- file.path(project,"results","frequency")
  if (!dir.exists(out) && !dir.create(out,recursive=TRUE)) stop("Cannot create ",out)
  targets <- file.path(out,c("cluster_pvaltable_re.txt","celltype_pvaltable_re.txt"))
  if (!is.null(reference) && any(file.exists(targets)))
    stop("Verification will not replace existing tables; use an empty FIG_PROJECT_ROOT.")
  put <- function(d,filename) {
    target <- file.path(out,filename); temp <- tempfile(tmpdir=out)
    on.exit(unlink(temp),add=TRUE)
    write.table(d,temp,sep="\t",row.names=FALSE,quote=FALSE)
    if (!is.null(reference)) {
      if (!file.link(temp,target)) stop("Cannot publish verification table without replacing a file: ",target)
    } else if (!file.rename(temp,target)) stop("Could not replace ",target)
    message("Wrote ",target)
  }
  put(cluster,"cluster_pvaltable_re.txt")
  put(cell,"celltype_pvaltable_re.txt")
  invisible(list(celltype=cell, cluster=cluster))
}

# Validate against the reference shipped with this release, never the output being tested.
reference <- if (check_only) file.path(repo,"tests","reference","s2d_author_values.tsv") else NULL
freq_revised_write(meta, project_dir, reference)

# Descriptive outputs are part of the complete stage only, not manuscript verification.
if (!check_only) {
  dir.create("plots",recursive=TRUE,showWarnings=FALSE)
  if (!all(c("ind","celltype","pheno","COBRA_snn_res.0.5") %in% names(meta)) ||
      anyNA(meta[,c("ind","celltype","pheno","COBRA_snn_res.0.5")]))
    stop("Missing animal, treatment, cluster, or cell-type annotation in the final checkpoint.")
  meta$ind <- droplevels(factor(meta$ind)); meta$pheno <- droplevels(factor(meta$pheno))
  meta$celltype <- droplevels(factor(meta$celltype))
  if (!setequal(levels(meta$pheno),c("Clozapine","Control")) ||
      any(rowSums(table(meta$ind,meta$pheno)>0L)!=1L))
    stop("Each animal must have exactly one study group.")
  counts <- table(celltype=meta$celltype,pheno=meta$pheno)
  celltype_freq <- as.data.frame(counts, responseName="count")
  celltype_freq$total <- as.numeric(colSums(counts)[as.character(celltype_freq$pheno)])
  celltype_freq$freq <- celltype_freq$count/celltype_freq$total
  celltype_freq <- data.frame(celltype_freq,label=paste0(round(celltype_freq$freq*100,1), '%'))
  write.table(celltype_freq,"results/frequency/celltype.txt",quote=F,row.names=F,sep="\t")

  celltype_freq$label[which(celltype_freq$freq < 0.05)] <- NA

  options(ggrepel.max.overlaps = Inf)

  ggplot(celltype_freq[celltype_freq$pheno=="Control",], aes(x='', y=freq, fill=celltype, color=celltype,label=label))+ geom_bar(stat='identity') + theme_void() + coord_polar('y', start=0,direction=-1) + NoLegend() + geom_text_repel(position=position_stack(vjust=0.5),color='white', size=8)
  ggsave("plots/piechart_ctrl_per_celltype.png",height=5, width=5, dpi=300)

  ggplot(celltype_freq[celltype_freq$pheno=="Clozapine",], aes(x='', y=freq, fill=celltype, color=celltype,label=label))+ geom_bar(stat='identity') + theme_void() + coord_polar('y', start=0,direction=-1) + NoLegend() + geom_text_repel(position=position_stack(vjust=0.5),color='white', size=8)
  ggsave("plots/piechart_cloz_per_celltype.png",height=5, width=5, dpi=300)

  # Include zero cell type/animal combinations in the exported per-animal input.
  df <- as.data.frame(table(ind=meta$ind,celltype=meta$celltype),responseName="n") %>%
    group_by(ind) %>% mutate(total=sum(n),pct=100*n/total,label=ifelse(pct>5,sprintf("%.1f",pct),"")) %>% ungroup()
  df$pheno <- as.character(meta$pheno[match(as.character(df$ind),as.character(meta$ind))])
  write.table(df,"results/frequency/celltype_by_ind.txt",quote=FALSE,row.names=FALSE,sep="\t")

  ggplot(df, aes(x = factor(ind), y = pct, fill = celltype, group = celltype)) + geom_col(width = 0.9) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 6) + labs(x = "Individual", y = "Frequency (%)", fill = "Celltype") + theme_classic(base_size = 14)
  ggsave("plots/barplot_celltype_per_inds.png",height=5, width=15, dpi=300)
}

