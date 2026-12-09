# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",
  if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir),
  mustWork=TRUE)

library(ggplot2)

setwd(project_dir)

indir <- file.path("results", "deg_pseudobulk", "limma_voom")
out <- file.path(indir, "pathway_enrichment", "hallmark_gsea")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
fdr <- 0.05
top_n <- 100L 
preferred <- c("MG","EC","VSMC","PC","NR","ASC","CPC","ARP","MAC")
fields <- c("celltype","ID","NES","p.adjust")
csv <- function(f) read.csv(f, stringsAsFactors=FALSE, check.names=FALSE)

if (!requireNamespace("clusterProfiler", quietly=TRUE)) stop("Install clusterProfiler to run GSEA.")
fits <- csv(file.path(indir,"limma_celltype_summary.csv"))
if (!all(c("celltype","status") %in% names(fits)) || !nrow(fits) ||
    anyNA(fits[c("celltype","status")]) || anyDuplicated(fits$celltype) ||
    any(!nzchar(fits$celltype)) || any(fits$status!="success"))
  stop("Invalid or unsuccessful fits in limma_celltype_summary.csv.")
files <- file.path(indir,paste0(sort(fits$celltype),"_limma_all.csv"))
if (!all(file.exists(files))) stop("Missing a current full mouse limma result in ",indir)
# Reuse the existing mouse-to-human mapping and human Hallmark collection.
mouse_key <- function(x) sub("\\.[0-9]+$", "", trimws(as.character(x)))
m <- csv(file.path(indir, "mouse_to_human_ortholog_mapping.csv"))
stopifnot(all(c("mouse_gene","human_gene") %in% names(m)))
h <- strsplit(as.character(m$human_gene), ";", fixed=TRUE)
m <- unique(data.frame(mouse=rep(mouse_key(m$mouse_gene), lengths(h)), human=trimws(unlist(h, use.names=FALSE))))
m[c("mouse", "human")] <- lapply(m[c("mouse", "human")], as.character)
m <- m[complete.cases(m) & nzchar(m$mouse) & nzchar(m$human), , drop=FALSE]
ambiguous <- function(x) duplicated(x) | duplicated(x, fromLast=TRUE)
m <- m[!ambiguous(m$mouse) & !ambiguous(m$human), , drop=FALSE]
if (!nrow(m)) stop("No unambiguous mouse-human symbol pairs.")
db <- as.data.frame(readRDS("msigdb_human.rds"))
collection <- intersect(c("gs_collection","gs_cat"), names(db))
if (!length(collection) || !all(c("gs_name","gene_symbol") %in% names(db))) stop("Check the MSigDB RDS columns.")
sets <- unique(db[db[[collection[1L]]] %in% "H", c("gs_name","gene_symbol"), drop=FALSE])
sets[] <- lapply(sets, as.character)
sets <- sets[complete.cases(sets) & nzchar(sets$gs_name) & nzchar(sets$gene_symbol), , drop=FALSE]
if (!nrow(sets)) stop("No human Hallmark gene sets in the MSigDB RDS.")

# Rank all mapped genes; do not pre-filter by DEG significance.
run_hallmark_gsea <- function(f) {
  ct <- sub("_limma_all\\.csv$", "", basename(f))
  z <- csv(f)
  stopifnot(all(c("gene","t") %in% names(z)))
  z$human <- m$human[match(mouse_key(z$gene), m$mouse)]
  z <- z[!is.na(z$human) & is.finite(z$t), , drop=FALSE]
  if (!nrow(z)) stop(ct, ": no mapped genes with finite t statistics.")
  z <- z[order(-abs(z$t), z$human, z$gene), , drop=FALSE]
  z <- z[!duplicated(z$human), , drop=FALSE]
  ranks <- sort(setNames(z$t, z$human), decreasing=TRUE)
  sizes <- table(sets$gs_name[sets$gene_symbol %in% names(ranks)])
  if (!any(sizes >= 10 & sizes <= 500)) {
    message(ct, ": no testable Hallmark gene sets.")
    empty <- data.frame(celltype=character(), ID=character(), NES=numeric(), p.adjust=numeric())
    write.csv(empty,file.path(out,paste0(ct,"_Hallmark_GSEA.csv")),row.names=FALSE)
    return(empty)
  }
  message(ct, ": ", length(ranks), " ranked human genes")
  g <- clusterProfiler::GSEA(ranks, TERM2GENE=sets, minGSSize=10, maxGSSize=500,
                             pvalueCutoff=1, pAdjustMethod="BH", verbose=FALSE)
  if (is.null(g)) stop(ct, ": GSEA returned NULL despite testable sets.")
  x <- as.data.frame(g)
  x$celltype <- rep(ct, nrow(x))
  write.csv(x, file.path(out, paste0(ct, "_Hallmark_GSEA.csv")), row.names=FALSE)
  x[, fields, drop=FALSE]
}

set.seed(1234)
dat <- do.call(rbind, lapply(files, run_hallmark_gsea))
db_release <- if ("db_version" %in% names(db)) paste(unique(db$db_version),collapse=";") else "not stored"
writeLines(c(paste("MSigDB db_version:",db_release),
             paste("MSigDB RDS MD5:",unname(tools::md5sum("msigdb_human.rds"))),
             "Random seed: 1234",
             "Ranking: signed limma t, all finite tested mouse genes with unambiguous human symbols",
             capture.output(sessionInfo())),file.path(out,"Hallmark_run_info.txt"))

plot_one <- function(direction) {
  sign <- if (direction == "up") 1 else -1
  d <- dat[!is.na(dat$celltype) & nzchar(dat$celltype) & is.finite(dat$p.adjust) & dat$p.adjust >= 0 &
           dat$p.adjust < fdr & is.finite(dat$NES) & sign * dat$NES > 0, , drop=FALSE]
  stem <- file.path(out, paste0("Hallmark_GSEA_", direction, "_fdr_dotplot"))
  if (!nrow(d)) {
    write.csv(d, paste0(stem, "_data.csv"), row.names=FALSE)
    message(direction, ": no significant pathways; no new plot written.")
    if (any(file.exists(paste0(stem, c(".png",".pdf"))))) warning("Earlier plot files are not current: ", stem)
    return(NULL)
  }
  d <- d[order(d$p.adjust), , drop=FALSE]
  d <- d[!duplicated(d[c("celltype","ID")]), , drop=FALSE]
  ids <- unique(unlist(lapply(split(d$ID, d$celltype), head, n=top_n), use.names=FALSE))
  d <- d[d$ID %in% ids, , drop=FALSE]
  # Keep only cell types with significant pathways in this direction.
  d$celltype <- droplevels(factor(d$celltype, levels=c(preferred, sort(setdiff(d$celltype, preferred)))))
  d <- d[order(d$p.adjust, d$celltype, d$ID), , drop=FALSE]
  d$ID <- factor(d$ID, levels=rev(unique(d$ID)))
  d$logFDR <- -log10(pmax(d$p.adjust, .Machine$double.xmin))
  p <- ggplot(d, aes(celltype, ID)) + geom_point(aes(size=abs(NES), colour=logFDR)) +
    scale_x_discrete(drop=TRUE) +
    scale_y_discrete(labels=function(x) tools::toTitleCase(tolower(gsub("_", " ", sub("^HALLMARK_", "", x))))) +
    scale_colour_gradientn(colours=c("#FFFF00","#FFA500","#FF0000"), breaks=unique(seq(min(d$logFDR), max(d$logFDR), length.out=4)), name="-log10(FDR)") +
    scale_size_continuous(range=c(2,7), name="|NES|") + labs(x=NULL, y=NULL, title=paste0("Hallmark / GSEA (", toupper(direction), ")")) +
    theme_minimal(base_size=12) + theme(axis.text.x=element_text(angle=45, hjust=1), panel.grid.minor=element_blank(), plot.title=element_text(hjust=0.5))
  for (ext in c(".png",".pdf")) ggsave(paste0(stem, ext), p, width=max(6, 4.8 + 0.65*nlevels(d$celltype)), height=max(3, 1.7 + 0.37*nlevels(d$ID)), dpi=300, bg="white")
  write.csv(d, paste0(stem, "_data.csv"), row.names=FALSE)
  message(toupper(direction), ": ", paste(levels(d$celltype), collapse=", "))
}
for (direction in c("up","down")) plot_one(direction)
message("Output: ", out)
