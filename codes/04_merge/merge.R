# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",project_dir),mustWork=TRUE)

library(Seurat) 
library(COBRA) 
library(Matrix)
library(ggplot2)

if (getRversion() < "4.0" || getRversion() >= "5.0" || utils::packageVersion("Seurat") != "4.4.0")
  stop("Use R 4.x and Seurat 4.4.0 for the archived COBRA/cluster annotation workflow.")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)
for (p in c("04_batchcorrection","plots")) {
  if (!dir.exists(p) && !dir.create(p,recursive=TRUE)) stop("Cannot create ",p)
}

schizo_1 <- readRDS(file.path(project_dir,"03_celltypeannotation/d1_annot.rds"))
schizo_2 <- readRDS(file.path(project_dir,"03_celltypeannotation/d2_annot.rds"))

batch <- rep("batch1",ncol(schizo_1))
schizo_1 <- AddMetaData(schizo_1,batch,"batch")

ind <- as.character(schizo_2$individual)
ind[which(ind=="S6")] <- "Cloz5"
ind[which(ind=="S7")] <- "Cloz6"
ind[which(ind=="S8")] <- "Cloz7"
ind[which(ind=="S9")] <- "Cloz8"
ind[which(ind=="S2")] <- "Ctrl5"
ind[which(ind=="S3")] <- "Ctrl6"
ind[which(ind=="S4")] <- "Ctrl7"
ind[which(ind=="S5")] <- "Ctrl8"
ind <- factor(ind,level=c(paste0("Cloz",5:8),paste0("Ctrl",5:8)))
if (anyNA(ind)) stop("Batch 2 requires donor labels S2 through S9.")
schizo_2 <- AddMetaData(schizo_2,ind,"ind")
batch <- rep("batch2",length(ind))
schizo_2 <- AddMetaData(schizo_2,batch,"batch")

pheno <- as.character(schizo_2$pheno)
pheno[grepl("^Clo",pheno)] <- "Clozapine"
pheno[grepl("^Con",pheno)] <- "Control"
pheno <- factor(pheno,level=c("Control","Clozapine"))
if (anyNA(pheno)) stop("Unknown treatment label in batch 2.")
schizo_2 <- AddMetaData(schizo_2,pheno,"pheno")

common_genes <- intersect(rownames(schizo_1),rownames(schizo_2))
schizo_1 <- schizo_1[common_genes,]
schizo_2 <- schizo_2[common_genes,]

schizo_m <- merge(schizo_1, schizo_2,add.cell.ids = c("b1", "b2"),
                  merge.data=TRUE,project = "schizo")
dim(schizo_m)
# 24510 85285
# This archived checkpoint contains merged, normalized RNA and is prior to
# COBRA. It is not itself a joint before-correction UMAP. With no archived
# joint embedding supplied, figureS1.R computes one from this RNA + the
# corrected PCA feature list, saves its provenance, and subsets MG for S1D.
saveRDS(schizo_m,file.path(project_dir,"04_batchcorrection/schizo_merge_bfbc.rds"))

# Batch correction using COBRA
expr <- GetAssayData(schizo_m,assay = "RNA",slot = "data")
meta <- schizo_m@meta.data
meta <- meta[colnames(expr), , drop = FALSE]
adj <- BatchCorrect(expr, meta, batch.var="batch", cell.var="celltype", coi.var="pheno")

cobra_mat <- t(adj)  
rownames(cobra_mat) <- rownames(expr)
colnames(cobra_mat) <- colnames(expr)

schizo_m[["COBRA"]] <- CreateAssayObject(data = cobra_mat)
DefaultAssay(schizo_m) <- "COBRA"

gene_mean <- Matrix::rowMeans(cobra_mat)
gene_var <- Matrix::rowMeans(cobra_mat^2) - gene_mean^2
names(gene_var) <- rownames(cobra_mat)
gene_var <- gene_var[is.finite(gene_var) & gene_var > 0]

Nfeatures <- 3000
features_use <- names(sort(gene_var, decreasing=T))[seq_len(min(Nfeatures, length(gene_var)))]
VariableFeatures(schizo_m[["COBRA"]]) <- features_use

schizo_m <- ScaleData(schizo_m, assay="COBRA", features=features_use, do.center=T, do.scale=F)
schizo_m <- RunPCA(schizo_m, npcs=30, verbose=F, features=features_use)

png("plots/elbowplot_afbc.png")
ElbowPlot(object = schizo_m, ndims=20)
dev.off()

npc <- 13

schizo_m <- RunPCA(schizo_m, npcs = npc, verbose = FALSE)
schizo_m <- RunUMAP(schizo_m, reduction = "pca", dims = 1:npc)
schizo_m <- FindNeighbors(schizo_m, reduction = "pca", dims = 1:npc)
schizo_m <- FindClusters(schizo_m, resolution=c(0.3,0.5,0.8,1.2),algorithm = 1)

DimPlot(schizo_m, reduction = "umap", label=T, label.size=6, group.by="celltype", raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank()) + NoLegend()
ggsave("plots/dimplot_afbc.png", height=6, width=6)

p1 <- DimPlot(schizo_m, reduction="umap", label=T, group.by="COBRA_snn_res.0.3", raster=F) + NoLegend()
p2 <- DimPlot(schizo_m, reduction="umap", label=T, group.by="COBRA_snn_res.0.5", raster=F) + NoLegend()
p3 <- DimPlot(schizo_m, reduction="umap", label=T, group.by="COBRA_snn_res.0.8", raster=F) + NoLegend()
p4 <- DimPlot(schizo_m, reduction="umap", label=T, group.by="COBRA_snn_res.1.2", raster=F) + NoLegend()

p1+p2+p3+p4
ggsave("plots/dimplot_afbc_per_cluster.png", height=10, width=10)

DimPlot(schizo_m, reduction = "umap", label=F, group.by="batch", raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank())
ggsave("plots/dimplot_afbc_per_batch.png", height=5, width=6)

saveRDS(schizo_m,file.path(project_dir,"04_batchcorrection/schizo_merge_afbc_all.rds"))

# Celltype annotation
man_feature <- c(
                "Gapdh"
                ,"Tmem119" # MG
                ,"Cldn5" # EC
                ,"Kcnj8" # PC
                ,"Acta2" # VSMC
                ,"Snap25" # NR
                ,"Gja1" # ASC
                ,"Ttr" #CPC
                ,"Npy" # OEG
                ,"Cldn11" # OLG
                ,"Ccdc153" # EPC
                ,"Plac8" # MNC
                ,"Cd44" # ARP
                ,"Pf4" # MAC
                ,"Cd209a" # DC
                 )

schizo_m <- SetIdent(schizo_m, value = schizo_m$COBRA_snn_res.0.5)
DotPlot(schizo_m, features = rev(man_feature)) + coord_flip() + RotatedAxis() +  theme(axis.text=element_text(size=15),plot.title=element_blank(),axis.line= element_blank(), axis.ticks=element_blank(),axis.title=element_blank())
ggsave("plots/dotplot_celltype_marker_per_cluster.png", height=10, width=10, dpi=300)

schizo_m <- SetIdent(schizo_m, value = schizo_m$COBRA_snn_res.0.8)
DotPlot(schizo_m, features = rev(man_feature)) + coord_flip() + RotatedAxis() +  theme(axis.text=element_text(size=15),plot.title=element_blank(),axis.line= element_blank(), axis.ticks=element_blank(),axis.title=element_blank())
ggsave("plots/dotplot_celltype_marker_per_cluster_0.8.png", height=10, width=10, dpi=300)


# COBRA_snn_res.0.5: 0-19
celltype_man <- rep(NA,ncol(schizo_m))
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(1,2,3,6,14))] <- "MG"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(0,4,5,9,17))] <- "EC"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(7))] <- "PC"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(8))] <- "VSMC"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(12))] <- "NR"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(13))] <- "ASC"
celltype_man[which(schizo_m$COBRA_snn_res.0.8 %in% c(22))] <- "NR"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(10))] <- "CPC"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(19))] <- "ARP"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(16))] <- "MAC"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(11,15,18))] <- "Doublets"
celltype_man[which(schizo_m$COBRA_snn_res.0.5 %in% c(18))] <- "Unknown"

if (anyNA(celltype_man)) stop("Unmapped COBRA cluster(s); check resolutions and assignments before annotating.")
celltype_afbc <- schizo_m$celltype
celltype_man <- factor(celltype_man,levels=c("MG","EC","PC","VSMC","NR","ASC","CPC","ARP","MAC","Doublets","Unknown"))
schizo_m <- AddMetaData(schizo_m,metadata=celltype_afbc,col.name="celltype_bfbc")
schizo_m <- AddMetaData(schizo_m,metadata=celltype_man,col.name="celltype")

p1 <- DimPlot(schizo_m,group.by="COBRA_snn_res.0.5",label=T,label.size=10, raster=F) + NoLegend()
p2 <- DimPlot(schizo_m,group.by="COBRA_snn_res.0.8",label=T,label.size=10, raster=F) + NoLegend()
p3 <- DimPlot(schizo_m,group.by="celltype",label=T,label.size=7, raster=F) + NoLegend()
p1+p2+p3
ggsave("plots/dimplot_celltype_all.png", height=10, width=30, dpi=300)

schizo_m <- SetIdent(schizo_m, value = schizo_m$celltype)
DotPlot(schizo_m, features = rev(man_feature)) + coord_flip() + RotatedAxis() +  theme(axis.text=element_text(size=15),plot.title=element_blank(),axis.line= element_blank(), axis.ticks=element_blank(),axis.title=element_blank())
ggsave("plots/dotplot_celltype_marker_all.png", height=10, width=10, dpi=300)

schizo_m <- schizo_m[,!(schizo_m$celltype %in% c("Doublets","Unknown"))]
dim(schizo_m)
# 24510 82530

man_feature_curated <- c(
                "Tmem119" # MG
                ,"Cldn5" # EC
                ,"Kcnj8" # PC
                ,"Acta2" # VSMC
                ,"Snap25" # NR
                ,"Gja1" # ASC
                ,"Ttr" #CPC
                ,"Cd44" # ARP
                ,"Pf4" # MAC
                 )

celltype <- schizo_m$celltype
celltype <- factor(celltype,levels=c("MG","EC","PC","VSMC","NR","ASC","CPC","ARP","MAC"))
schizo_m <- AddMetaData(schizo_m,metadata=celltype,col.name="celltype")

schizo_m <- SetIdent(schizo_m, value = schizo_m$COBRA_snn_res.0.5)
FeaturePlot(schizo_m,features=man_feature_curated,raster=F)
ggsave("plots/featureplot_cluster.png", height=30, width=30, dpi=300)

schizo_m <- SetIdent(schizo_m, value = schizo_m$celltype)
DimPlot(schizo_m,label=T,raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank()) + NoLegend()
ggsave("plots/dimplot_celltype.png", height=8, width=8, dpi=300)

schizo_m <- SetIdent(schizo_m, value = schizo_m$batch)
DimPlot(schizo_m,split.by="pheno",label=F,raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank()) + NoLegend()
ggsave("plots/dimplot_batch_bypheno.png", height=8, width=16, dpi=300)

schizo_m <- SetIdent(schizo_m, value = schizo_m$celltype)
DimPlot(schizo_m,split.by="pheno",label=F,raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank()) + NoLegend()
ggsave("plots/dimplot_celltype_bypheno.png", height=8, width=16, dpi=300)

DotPlot(schizo_m, features = rev(man_feature_curated)) + coord_flip() + RotatedAxis() +  theme(axis.text=element_text(size=15),plot.title=element_blank(),axis.line= element_blank(), axis.ticks=element_blank(),axis.title=element_blank())
ggsave("plots/dotplot_celltype_marker.png", height=10, width=10, dpi=300)

saveRDS(schizo_m,file.path(project_dir,"04_batchcorrection/schizo_merge_afbc.rds"))




