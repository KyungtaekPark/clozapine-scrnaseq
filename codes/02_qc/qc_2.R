# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT", project_dir), mustWork=TRUE)

library(Matrix)
library(Seurat)
library(ggplot2)
library(scds)

if (getRversion() < "4" || getRversion() >= "5" || packageVersion("Seurat") != "4.4.0")
  stop("This analysis was run with R 4.x and Seurat 4.4.0.")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)
dir.create("02_qc", recursive=TRUE, showWarnings=FALSE)
dir.create("plots", recursive=TRUE, showWarnings=FALSE)
if (capabilities("cairo")) options(bitmapType="cairo")

matrix_dir = file.path(project_dir,"01_cellranger/dataset2/aggr/outs/count/filtered_feature_bc_matrix/")
barcode.path <- paste0(matrix_dir, "barcodes.tsv.gz")
features.path <- paste0(matrix_dir, "features.tsv.gz")
matrix.path <- paste0(matrix_dir, "matrix.mtx.gz")
mat <- readMM(file = matrix.path)

feature.names = read.delim(features.path,
                           header = FALSE,
                           stringsAsFactors = FALSE)
barcode.names = read.delim(barcode.path,
                           header = FALSE,
                           stringsAsFactors = FALSE)
colnames(mat) = barcode.names$V1
#rownames(mat) = feature.names$V1 # ensemble id
rownames(mat) = feature.names$V2 # gene id

dim(mat)
# 32285 63609

schizo <- CreateSeuratObject(counts = mat, min.cells = 3, min.features  = 200, project = "schizo", assay = "RNA")
dim(schizo)
# 25254 62499

# add metadata
cov <- read.table(file.path(project_dir,"01_cellranger/dataset2/aggr.csv"),sep=",",head=T)

sample_id <- colnames(schizo@assays[["RNA"]])
ord <- sapply(sample_id,function(x)strsplit(x,"-")[[1]][2])
individual <- sapply(ord,function(x)cov$donor[as.numeric(x)])
pheno <- sapply(ord,function(x)cov$pheno[as.numeric(x)])

schizo <- AddMetaData(object = schizo, metadata = individual, col.name = "individual")
schizo <- AddMetaData(object = schizo, metadata = pheno, col.name = "pheno")

schizo <- PercentageFeatureSet(schizo, pattern = "^mt-", col.name = "percent.mt")
head(schizo@meta.data)

VlnPlot(schizo, features = c("nFeature_RNA", "nCount_RNA","percent.mt"), ncol = 3, pt.size = 0.3)
ggsave("plots/d2_vlnplot_featureset_bfQC.png",height=10,width=30)

# Remove outliers
Get_cutoff <- function(obj,log=T,nmads=5) {
        if(log==T) {
                obj <- log(obj,10)
        }
        obj_mad <- mad(obj,constant=1)
        #obj_nmad <- nmads*obj_mad

        obj_upper <- median(obj) + nmads * obj_mad
        obj_lower <- median(obj) - nmads * obj_mad

        if(log==T) {
                obj_upper <- 10^obj_upper
                obj_lower <- 10^obj_lower
        }

        return(c(obj_lower,obj_upper))

}

total_counts_outliers <- Get_cutoff(schizo$nCount_RNA,log=T,nmads=5)
total_feature_counts_outliers <- Get_cutoff(schizo$nFeature_RNA,log=T,nmads=5)
pct_counts_mt_outliers <- Get_cutoff(schizo$percent.mt,log=F,nmads=10)

schizo <- subset(schizo, subset = nCount_RNA > total_counts_outliers[1] & nCount_RNA < total_counts_outliers[2] & nFeature_RNA > total_feature_counts_outliers[1] & nFeature_RNA < total_feature_counts_outliers[2] & percent.mt > pct_counts_mt_outliers[1] & percent.mt < pct_counts_mt_outliers[2] )

dim(schizo)
# 25254 57767

VlnPlot(schizo, features = c("nFeature_RNA", "nCount_RNA","percent.mt"), ncol = 3, pt.size = 0.3)
ggsave("plots/d2_vlnplot_featureset_afQC.png",height=10,width=30)

# Remove doublet by scds package
schizo_sce <- Seurat::as.SingleCellExperiment(schizo)

set.seed(2023)
schizo_sce <- cxds_bcds_hybrid(schizo_sce)
hybrid_score <- SummarizedExperiment::colData(schizo_sce)$hybrid_score

doublet_cell <- colnames(schizo_sce)[which(hybrid_score > 0.8)]
length(doublet_cell)
# 4973

schizo <- schizo[,!colnames(schizo) %in% doublet_cell]
dim(schizo)
# 25254 52794

saveRDS(schizo,file.path(project_dir,"02_qc/d2_afqc.rds"))

