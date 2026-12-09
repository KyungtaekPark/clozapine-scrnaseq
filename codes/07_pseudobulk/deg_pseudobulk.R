# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",
  if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir),
  mustWork=TRUE)
library(Seurat)
library(Matrix)
library(edgeR)
library(limma)
library(parallel)
library(ggplot2)

# Reproducibility environment used in the original analysis:
# R 4.1.1, Seurat 4.4.0
if(as.character(packageVersion("Seurat"))!="4.4.0") warning("This script was written for Seurat 4.4.0.")

setwd(project_dir)

data_root <- Sys.getenv("FIG_DATA_ROOT",Sys.getenv("CLOZ_DATA",""))
roots <- unique(c(if (nzchar(data_root)) path.expand(data_root),project_dir))
merged <- file.path(roots,"04_batchcorrection","schizo_merge_afbc.rds")
merged <- merged[file.exists(merged)]
if (!length(merged)) stop("Missing 04_batchcorrection/schizo_merge_afbc.rds; run 04_merge/merge.R first.")
schizo_m <- readRDS(merged[1L])
dim(schizo_m)
# 24510 82530

ASSAY <- "RNA"
ANIMAL_COL <- "ind"
CELLTYPE_COL <- "celltype"
SUBCLUSTER_COL <- "COBRA_snn_res.0.5"
CONDITION_COL <- "pheno"
BATCH_COL <- "batch"
OUTDIR <- file.path("results","deg_pseudobulk","subcluster")
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)

required_columns <- c(ANIMAL_COL,CELLTYPE_COL,SUBCLUSTER_COL,CONDITION_COL,BATCH_COL)
missing_columns <- setdiff(required_columns,colnames(schizo_m@meta.data))
if (length(missing_columns)) stop("Missing cell metadata: ",paste(missing_columns,collapse=", "))

## raw RNA count: gene × cell
count_mat <- GetAssayData(schizo_m,assay=ASSAY,slot="counts")
cell_meta <- schizo_m@meta.data[colnames(count_mat),required_columns,drop=FALSE]
colnames(cell_meta) <- c("individual","celltype","subcluster","condition","batch")
cell_meta[] <- lapply(cell_meta,as.character)
if (anyNA(cell_meta) || any(!nzchar(trimws(unlist(cell_meta,use.names=FALSE)))))
  stop("Missing animal, cell type, cluster, condition or batch in RNA metadata.")
if (anyDuplicated(unique(cell_meta[c("individual","condition","batch")])$individual))
  stop("An animal appears under more than one condition/batch assignment.")

cell_meta$pb_id <- paste(cell_meta$individual,cell_meta$celltype,cell_meta$subcluster,sep="___")
pb_factor <- factor(cell_meta$pb_id,levels=unique(cell_meta$pb_id))

## cell × pseudobulk membership matrix
aggregation_mat <- Matrix::sparse.model.matrix(~0+pb_factor)
colnames(aggregation_mat) <- levels(pb_factor)

## gene × individual-subcluster raw count matrix
gene_by_animal_subcluster <- count_mat %*% aggregation_mat

pb_meta <- cell_meta[!duplicated(cell_meta$pb_id),c("pb_id","individual","celltype","subcluster","condition","batch"),drop=FALSE]
rownames(pb_meta) <- pb_meta$pb_id
pb_meta <- pb_meta[colnames(gene_by_animal_subcluster),,drop=F]

saveRDS(gene_by_animal_subcluster,file.path(OUTDIR,"gene_by_animal_subcluster_counts.rds"))
saveRDS(pb_meta,file.path(OUTDIR,"gene_by_animal_subcluster_metadata.rds"))
saveRDS(list(counts=gene_by_animal_subcluster,coldata=pb_meta),file.path(OUTDIR,"gene_by_animal_subcluster.rds"))
write.csv(pb_meta,file.path(OUTDIR,"gene_by_animal_subcluster_metadata.csv"),row.names=FALSE)

cat("Count matrix:",nrow(gene_by_animal_subcluster),"genes ×",ncol(gene_by_animal_subcluster),"animal-subclusters\n")
cat("Cell types:",paste(sort(unique(pb_meta$celltype)),collapse=", "),"\n")
cat("Subclusters:",paste(sort(unique(pb_meta$subcluster)),collapse=", "),"\n")

print(gene_by_animal_subcluster[1:5,1:min(5,ncol(gene_by_animal_subcluster))])
print(head(pb_meta))

CONTROL <- "Control"
TREATMENT <- "Clozapine"
FDR_CUTOFF <- 0.05
LOGFC_CUTOFF <- 0
N_CORES <- suppressWarnings(as.integer(Sys.getenv("CLOZ_NCORES","1")))
if (is.na(N_CORES) || N_CORES < 1L) stop("CLOZ_NCORES must be a positive integer.")

OUTDIR <- file.path("results","deg_pseudobulk","limma_voom")
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)

safe_name <- function(x) gsub("[^A-Za-z0-9._-]+","_",x)
celltypes <- sort(unique(pb_meta$celltype))

run_limma_celltype <- function(celltype) {
  tryCatch({
    sm <- pb_meta[pb_meta$celltype==celltype,,drop=FALSE]
    cnt <- as.matrix(gene_by_animal_subcluster[,rownames(sm),drop=FALSE])

    sm$individual <- droplevels(factor(sm$individual))
    sm$condition <- factor(sm$condition,levels=c(CONTROL,TREATMENT))
    sm$batch <- droplevels(factor(sm$batch))
    sm$subcluster <- droplevels(factor(sm$subcluster))

    n_control <- length(unique(sm$individual[sm$condition==CONTROL]))
    n_clozapine <- length(unique(sm$individual[sm$condition==TREATMENT]))
    n_subclusters <- nlevels(sm$subcluster)

    if (anyNA(sm$condition) || nlevels(droplevels(sm$condition))!=2L)
      stop("A cell type must contain both Control and Clozapine animals.")
    if(nlevels(sm$batch)>1L) {
      design_formula <- ~ condition + batch
    } else {
      design_formula <- ~ condition
    }

    design <- model.matrix(design_formula,data=sm)

    if (qr(design)$rank != ncol(design)) stop("Batch and treatment design is not full rank.")
    condition_coef <- which(colnames(design)==paste0("condition",TREATMENT))
    if (length(condition_coef)!=1L) stop("Missing treatment coefficient.")

    y <- DGEList(counts=cnt)
    keep_gene <- filterByExpr(y,design=design)
    if (!any(keep_gene)) stop("No genes remain after filterByExpr.")

    y <- y[keep_gene,,keep.lib.sizes=FALSE]
    y <- calcNormFactors(y,method="TMM")

    use_block <- n_subclusters > 1L && any(table(sm$subcluster) > 1L)

    if(use_block) {
      v1 <- voom(y,design=design,plot=F)
      corfit <- duplicateCorrelation(v1,design=design,block=sm$subcluster)
      rho <- corfit$consensus.correlation
      if (length(rho)!=1L || !is.finite(rho)) stop("Non-finite within-subcluster correlation.")
      
      v2 <- voom(y,design=design,block=sm$subcluster,correlation=rho)
      fit <- lmFit(v2,design=design,block=sm$subcluster,correlation=rho)

      analysis_method <- "limma_voom_duplicateCorrelation"
    } else {
      rho <- NA_real_

      v2 <- voom(y,design=design)

      fit <- lmFit(v2,design=design)

      analysis_method <- "limma_voom_pseudobulk"
    }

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

    prefix <- safe_name(celltype)

    write.csv(result,file.path(OUTDIR,paste0(prefix,"_limma_all.csv")),row.names=F)
    write.csv(deg,file.path(OUTDIR,paste0(prefix,"_limma_DEG.csv")),row.names=F)
    write.csv(deg_up,file.path(OUTDIR,paste0(prefix,"_limma_Clozapine_up.csv")),row.names=F)
    write.csv(deg_down,file.path(OUTDIR,paste0(prefix,"_limma_Control_up.csv")),row.names=F)

    saveRDS(list(result=result,fit=fit,voom=v2,design=design,design_formula=design_formula,sample_metadata=sm,within_subcluster_correlation=rho),file.path(OUTDIR,paste0(prefix,"_limma_model.rds")))

    data.frame(celltype=celltype,method=analysis_method,status="success",message="",n_control=n_control,n_clozapine=n_clozapine,n_subclusters=n_subclusters,n_pseudobulk=nrow(sm),n_genes_tested=nrow(result),n_clozapine_up=nrow(deg_up),n_control_up=nrow(deg_down),within_subcluster_correlation=rho,stringsAsFactors=F)
  },error=function(e) {data.frame(celltype=celltype,method="limma_voom",status="error",message=conditionMessage(e),n_control=NA_integer_,n_clozapine=NA_integer_,n_subclusters=NA_integer_,n_pseudobulk=NA_integer_,n_genes_tested=NA_integer_,n_clozapine_up=NA_integer_,n_control_up=NA_integer_,within_subcluster_correlation=NA_real_,stringsAsFactors=F)
  })
}

workers <- if (.Platform$OS.type=="windows") 1L else min(N_CORES,length(celltypes))
limma_summary <- do.call(rbind, mclapply(celltypes,run_limma_celltype,mc.cores=workers))

write.csv(limma_summary,file.path(OUTDIR,"limma_celltype_summary.csv"),row.names=F)
saveRDS(limma_summary,file.path(OUTDIR,"limma_celltype_summary.rds"))

print(limma_summary)
stopifnot(nrow(limma_summary) == length(celltypes), all(limma_summary$status == "success"))

### Convert DEG mouse to human
stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(file.path(code_dir,"07_pseudobulk","convert_genes_m2h.R"))) == 0L)

