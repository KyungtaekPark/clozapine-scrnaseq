# Figures 6 and S6: endothelial pseudotime and mouse fine-cluster pseudobulk DEGs.
# Run: Rscript codes/09_subcelltypes/ec.R (after sub.R).
args <- commandArgs(FALSE)
f <- grep("^--file=",args,value=TRUE)
script <- if (length(f)) sub("^--file=","",f[1L]) else if ("-f" %in% args) args[match("-f",args)+1L] else NULL
if (is.null(script)) stop("Run this file with Rscript or R -f.")
root <- dirname(dirname(dirname(normalizePath(script,mustWork=TRUE))))
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",root),mustWork=TRUE)
setwd(project_dir)

library(Seurat)
library(monocle3)
library(SeuratWrappers)
library(edgeR)
library(limma)
if (R.Version()$major != "4" || as.character(packageVersion("Seurat")) != "4.4.0")
  stop("Use R 4.x and Seurat 4.4.0 as in the original analysis.")

data_root <- Sys.getenv("FIG_DATA_ROOT",Sys.getenv("CLOZ_DATA",""))
infile <- file.path(unique(c(if(nzchar(data_root)) path.expand(data_root), project_dir)),
                    "05_subcelltype","schizo_merge_afbc_EC.rds")
infile <- infile[file.exists(infile)]
if (!length(infile)) stop("Missing schizo_merge_afbc_EC.rds; run sub.R first or provide FIG_DATA_ROOT.")
schizo_ec <- readRDS(infile[1L])
meta <- schizo_ec[[]]
required <- c("COBRA_snn_res.0.5","ind","pheno","batch")
if (!all(required %in% names(meta)) || anyNA(meta[,required,drop=FALSE]))
  stop("Missing EC subcluster, animal, condition, or batch annotations.")
expected <- c("0","4","5","9","17")
cl <- as.character(meta$COBRA_snn_res.0.5)
if (!setequal(cl,expected)) stop("Expected EC fine clusters 0, 4, 5, 9, 17.")
if (!setequal(as.character(meta$pheno),c("Control","Clozapine")) ||
    anyDuplicated(unique(meta[c("ind","pheno","batch")])$ind))
  stop("Check treatment and batch allocation for each animal.")

# Keep the corrected UMAP and original cell order; use EC0 cells as trajectory roots.
schizo_ec$cluster <- factor(cl,levels=expected)
Idents(schizo_ec) <- "cluster"
cds <- as.cell_data_set(schizo_ec)
SummarizedExperiment::rowData(cds)$gene_short_name <- rownames(cds)
cells <- colnames(cds)
um <- SeuratObject::Embeddings(schizo_ec, "umap")
stopifnot(setequal(rownames(um),cells), identical(colnames(schizo_ec),cells))
parts <- factor(rep(1L,length(cells))); names(parts) <- cells
cds@clusters[["UMAP"]]$partitions <- parts
cds@clusters[["UMAP"]]$clusters <- Idents(schizo_ec)[cells]
SingleCellExperiment::reducedDim(cds,"UMAP") <- um[cells,,drop=FALSE]
cds <- learn_graph(cds,use_partition=FALSE)
cds <- order_cells(cds,reduction_method="UMAP",root_cells=cells[as.character(schizo_ec$cluster)=="0"])
schizo_ec$pseudotime <- pseudotime(cds)[colnames(schizo_ec)]

# Source subcluster annotation, distinct from the CellChat 4+5 regrouping.
# Figures 6 and S6 use the five fine clusters directly, never this binary state.
schizo_ec$ec_state <- factor(ifelse(cl=="5","EC_i","EC_o"),levels=c("EC_i","EC_o"))
schizo_ec$cluster <- factor(cl,levels=expected)
Idents(schizo_ec) <- "cluster"
dir.create("05_subcelltype",recursive=TRUE,showWarnings=FALSE)
saveRDS(schizo_ec,file.path("05_subcelltype","schizo_merge_afbc_EC_add_pseudotime.rds"))

# Historical cell-level pseudotime association. This is not an animal-level DEG test.
df <- as.data.frame(schizo_ec[[]])
df <- df[is.finite(df$pseudotime),,drop=FALSE]
df$treated <- as.integer(df$pheno=="Clozapine")
if (nrow(df) && length(unique(df$treated))==2L) {
  assoc <- glm(treated ~ pseudotime + cluster, data=df, family=binomial())
  write.csv(coef(summary(assoc)), file.path("05_subcelltype","EC_pseudotime_glm.csv"))
}

### Pseudobulk
ASSAY <- "RNA"
ANIMAL_COL <- "ind"
SUBCLUSTER_COL <- "COBRA_snn_res.0.5"
CONDITION_COL <- "pheno"
BATCH_COL <- "batch"

OUTDIR <- file.path("results","deg_pseudobulk","ec")
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)

required_columns <- c(ANIMAL_COL,SUBCLUSTER_COL,CONDITION_COL,BATCH_COL)
stopifnot(all(required_columns %in% names(schizo_ec[[]])))

## raw RNA count: gene × cell
count_mat <- GetAssayData(schizo_ec,assay=ASSAY,slot="counts")
cell_meta <- schizo_ec@meta.data[colnames(count_mat),required_columns,drop=FALSE]
colnames(cell_meta) <- c("individual","subcluster","condition","batch")
cell_meta[] <- lapply(cell_meta,as.character)

cell_meta$pb_id <- paste(cell_meta$individual,cell_meta$subcluster,sep="___")
pb_factor <- factor(cell_meta$pb_id,levels=unique(cell_meta$pb_id))

## cell × pseudobulk membership matrix
aggregation_mat <- Matrix::sparse.model.matrix(~0+pb_factor)
colnames(aggregation_mat) <- levels(pb_factor)

## gene × individual-subcluster raw count matrix
gene_by_animal_subcluster <- count_mat %*% aggregation_mat

pb_meta <- cell_meta[!duplicated(cell_meta$pb_id),c("pb_id","individual","subcluster","condition","batch"),drop=FALSE]
rownames(pb_meta) <- pb_meta$pb_id
pb_meta <- pb_meta[colnames(gene_by_animal_subcluster),,drop=F]

saveRDS(gene_by_animal_subcluster,file.path(OUTDIR,"gene_by_animal_subcluster_counts.rds"))
saveRDS(pb_meta,file.path(OUTDIR,"gene_by_animal_subcluster_metadata.rds"))
saveRDS(list(counts=gene_by_animal_subcluster,coldata=pb_meta),file.path(OUTDIR,"gene_by_animal_subcluster.rds"))
write.csv(pb_meta,file.path(OUTDIR,"gene_by_animal_subcluster_metadata.csv"),row.names=FALSE)

cat("Count matrix:",nrow(gene_by_animal_subcluster),"genes ×",ncol(gene_by_animal_subcluster),"animal-subclusters\n")
cat("Subclusters:",paste(sort(unique(pb_meta$subcluster)),collapse=", "),"\n")

print(gene_by_animal_subcluster[1:5,1:min(5,ncol(gene_by_animal_subcluster))])
print(head(pb_meta))

CONTROL <- "Control"
TREATMENT <- "Clozapine"
FDR_CUTOFF <- 0.05
LOGFC_CUTOFF <- 0
N_CORES <- suppressWarnings(as.integer(Sys.getenv("EC_CORES","1")))
if (is.na(N_CORES) || N_CORES < 1L) stop("EC_CORES must be a positive integer.")

OUTDIR <- file.path("results","deg_pseudobulk","ec","limma_voom")
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)

safe_name <- function(x) gsub("[^A-Za-z0-9._-]+","_",x)
subclusters <- sort(unique(pb_meta$subcluster))

run_limma_subcluster <- function(subcluster) {
  tryCatch({
    sm <- pb_meta[pb_meta$subcluster==subcluster,,drop=FALSE]
    cnt <- as.matrix(gene_by_animal_subcluster[,rownames(sm),drop=FALSE])

    sm$individual <- droplevels(factor(sm$individual))
    sm$condition <- factor(sm$condition,levels=c(CONTROL,TREATMENT))
    sm$batch <- droplevels(factor(sm$batch))

    n_control <- length(unique(sm$individual[sm$condition==CONTROL]))
    n_clozapine <- length(unique(sm$individual[sm$condition==TREATMENT]))

    if(nlevels(sm$batch)>1L) {
      design_formula <- ~ condition + batch
    } else {
      design_formula <- ~ condition
    }

    design <- model.matrix(design_formula,data=sm)
    if (!n_control || !n_clozapine || qr(design)$rank != ncol(design) || nrow(design) <= ncol(design))
      stop("Treatment effect is not estimable for this cluster.")

    condition_coef <- which(colnames(design)==paste0("condition",TREATMENT))

    y <- DGEList(counts=cnt)
    keep_gene <- filterByExpr(y,design=design)

    y <- y[keep_gene,,keep.lib.sizes=FALSE]
    y <- calcNormFactors(y,method="TMM")

    v <- voom(y,design=design,plot=F)
    fit <- lmFit(v,design=design)
    analysis_method <- "limma_voom_pseudobulk"

    fit <- eBayes(fit,robust=TRUE)

    result <- topTable(fit,coef=condition_coef,number=Inf,sort.by="none")
    result$gene <- rownames(result)

    result$significant <- !is.na(result$adj.P.Val) & result$adj.P.Val<FDR_CUTOFF & abs(result$logFC)>LOGFC_CUTOFF

    result$direction <- ifelse(result$logFC>0,TREATMENT,CONTROL)

    result <- result[order(result$adj.P.Val,-abs(result$logFC)),
      c(
        "gene","logFC","AveExpr","t","P.Value",
        "adj.P.Val","B","significant","direction"
      ),
      drop=F
    ]

    deg <- result[result$significant,,drop=F]
    deg_up <- deg[deg$logFC>LOGFC_CUTOFF,,drop=F]
    deg_down <- deg[deg$logFC< -LOGFC_CUTOFF,,drop=F]

    prefix <- paste0("cl",safe_name(subcluster))

    write.csv(result,file.path(OUTDIR,paste0(prefix,"_limma_all.csv")),row.names=F)

    write.csv(deg,file.path(OUTDIR,paste0(prefix,"_limma_DEG.csv")),row.names=F)

    write.csv(deg_up,file.path(OUTDIR,paste0(prefix,"_limma_Clozapine_up.csv")),row.names=F)

    write.csv(deg_down,file.path(OUTDIR,paste0(prefix,"_limma_Control_up.csv")),row.names=F)

    saveRDS(list(result=result,fit=fit,voom=v,design=design,design_formula=design_formula,sample_metadata=sm),file.path(OUTDIR,paste0(prefix,"_limma_model.rds")))

    data.frame(subcluster=subcluster,method=analysis_method,status="success",message="",n_control=n_control,n_clozapine=n_clozapine,n_pseudobulk=nrow(sm),n_genes_tested=nrow(result),n_clozapine_up=nrow(deg_up),n_control_up=nrow(deg_down),stringsAsFactors=F)
  },error=function(e) {data.frame(subcluster=subcluster,method="limma_voom",status="error",message=conditionMessage(e),n_control=NA_integer_,n_clozapine=NA_integer_,n_pseudobulk=NA_integer_,n_genes_tested=NA_integer_,n_clozapine_up=NA_integer_,n_control_up=NA_integer_,stringsAsFactors=F)
  })
}

workers <- if (.Platform$OS.type=="windows") 1L else min(N_CORES,length(subclusters))
limma_summary <- do.call(rbind, parallel::mclapply(subclusters,run_limma_subcluster,mc.cores=workers))

write.csv(limma_summary,file.path(OUTDIR,"limma_subcluster_summary.csv"),row.names=F)
saveRDS(limma_summary,file.path(OUTDIR,"limma_subcluster_summary.rds"))

print(limma_summary)

if (nrow(limma_summary) != length(subclusters) || !all(limma_summary$status %in% "success"))
  stop("Some EC fine-cluster fits failed; see limma_subcluster_summary.csv.")

# Optional focused NF-kappa B subset, using the bundled mouse gene list.
nfkb_file <- file.path("known_genesets","KEGG_nfkb_mouse_genes.txt")
if (file.exists(nfkb_file)) {
  nfkb <- scan(nfkb_file, what=character(), quiet=TRUE)
  rows <- lapply(expected,function(cl) {
    z <- read.csv(file.path(OUTDIR,paste0("cl",cl,"_limma_DEG.csv")),stringsAsFactors=FALSE)
    z <- z[z$gene %in% nfkb,,drop=FALSE]
    z$cluster <- rep(cl,nrow(z)); z
  })
  write.csv(do.call(rbind,rows),file.path(OUTDIR,"EC_NFkB_significant_genes.csv"), row.names=FALSE)
}

