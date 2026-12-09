# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT", project_dir), mustWork=TRUE)

library(Seurat)
library(ggplot2)
library(parallel)
library(dplyr)

if (getRversion() < "4" || getRversion() >= "5" || packageVersion("Seurat") != "4.4.0")
  stop("This analysis was run with R 4.x and Seurat 4.4.0.")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)
dir.create("03_celltypeannotation", recursive=TRUE, showWarnings=FALSE)
dir.create("plots", recursive=TRUE, showWarnings=FALSE)
if (capabilities("cairo")) options(bitmapType="cairo")

schizo <- readRDS(file.path(project_dir,"02_qc/d2_afqc.rds"))
dim(schizo)
# 25254 52794

schizo <- NormalizeData(schizo)
schizo <- FindVariableFeatures(schizo)
schizo <- ScaleData(object = schizo) 
schizo <- RunPCA(schizo, npcs = 30, verbose=F) 

png("plots/d2_elbowplot.png")
ElbowPlot(object = schizo, ndims=30)
dev.off()

npc <- 15

schizo <- RunPCA(schizo, npcs = npc, verbose = F)
schizo <- RunUMAP(schizo, reduction = "pca", dims = 1:npc)

## Clustering
schizo <- FindNeighbors(schizo, reduction = "pca", dims = 1:npc)
schizo <- FindClusters(schizo, resolution=c(0.3,0.5,0.8,1.2),algorithm = 1)

p1 <- DimPlot(schizo, reduction = "umap", label=T, group.by="RNA_snn_res.0.8", raster=F) + NoLegend()
p2 <- DimPlot(schizo, reduction = "umap", label=F, group.by="pheno", raster=F) 
p3 <- DimPlot(schizo, reduction = "umap", label=F, group.by="individual", raster=F) 
p1+p2+p3
ggsave("plots/d2_dimplot_all.png", height=10, width=34)

### Cell type annotation ###
### Use markers in Bhattacherjee et al (2019) Nature Communications and Ximerakis et al (2019) Nature Neuroscience

man_feature <- c(
		"Gapdh"
		,"Cldn11" # OLG
		,"Npy" # OEG
		,"Cd44" # ARP
		,"Gja1" # ASC
		,"Snap25" # Neurons
		,"Ccdc153" # EPC
		,"Ttr" # CPC
		,"Cldn5" # EC
		,"Kcnj8" # PC
		,"Acta2" # VSMC
		,"Tmem119" # MG
		,"Plac8" # MNC
		,"Pf4" # MAC
		,"Cd209a" # DC
		,"S100a9" # NEUT
		 )


FeaturePlot(schizo,features=man_feature,raster=F)
ggsave("plots/d2_man_feature.png", height=30, width=30)

# RNA_snn_res.0.8: 0-23
celltype_man <- rep(NA,ncol(schizo))
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(18))] <- "doublets1" #"ARP/MNC"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(14))] <- "doublets2" #"ASC/EPC"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(13))] <- "NR"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(9))] <- "CPC"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(2,3,5,6,8,10,12))] <- "EC"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(11))] <- "PC"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(7,17,22))] <- "VSMC"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(0,1,4,16,20,23))] <- "MG"
celltype_man[which(schizo$RNA_snn_res.0.8 %in% c(15,19,21))] <- "unknown"

#celltype_man <- factor(celltype_man,levels=c("EC","MG","PC","VSMC","NR","ASC","MAC","OEG","OLG","Doublets")) # schizo_1
celltype_man <- factor(celltype_man,levels=c("EC","MG","PC","VSMC","NR","CPC","doublets1","doublets2","unknown")) # schizo_2

schizo <- AddMetaData(schizo,metadata=celltype_man,col.name="celltype")

p1 <- DimPlot(schizo,group.by="RNA_snn_res.0.8",label=T,label.size=10, raster=F) + NoLegend()
p2 <- DimPlot(schizo,group.by="celltype",label=T,label.size=7, raster=F) + NoLegend()
p1+p2
ggsave("plots/d2_dimplot_celltype_all.png", height=15, width=30)

pheno <- schizo$pheno
pheno[grepl("^Clo",pheno)] <- "Clozapine"
pheno[grepl("^Con",pheno)] <- "Control"
pheno <- factor(pheno,level=c("Control","Clozapine"))
schizo <- AddMetaData(schizo,pheno,"pheno")

schizo <- SetIdent(schizo, value = schizo$celltype)
DimPlot(schizo,split.by="pheno",label=F,raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank()) + NoLegend()
ggsave("plots/d2_dimplot_celltypes_bypheno.png", height=8, width=16)

ind <- schizo$individual
ind[which(ind=="S6")] <- "S2_1"
ind[which(ind=="S7")] <- "S2_2"
ind[which(ind=="S8")] <- "S2_3"
ind[which(ind=="S9")] <- "S2_4"
ind[which(ind=="S2")] <- "S2_5"
ind[which(ind=="S3")] <- "S2_6"
ind[which(ind=="S4")] <- "S2_7"
ind[which(ind=="S5")] <- "S2_8"
ind <- factor(ind,level=paste0("S2_",1:8))
schizo <- AddMetaData(schizo,ind,"ind")

schizo <- SetIdent(schizo, value = schizo$ind)
DimPlot(schizo,label=F,raster=F) + ggtitle(NULL) + theme(axis.line= element_blank(), axis.text=element_blank(),axis.ticks=element_blank(),axis.title=element_blank()) 
ggsave("plots/d2_dimplot_individual.png", height=8, width=9)

schizo <- SetIdent(schizo, value = schizo$celltype)

man_feature <- rev(c("Gapdh","Cldn5","Tmem119","Kcnj8","Acta2","Snap25","Gja1","Pf4","Npy","Cldn11","Cd44","Plac8"))
p <- DotPlot(schizo, features = man_feature) + coord_flip() + RotatedAxis() + theme(axis.text=element_text(size=15),plot.title=element_blank(),axis.line= element_blank(), axis.ticks=element_blank(),axis.title=element_blank())
ggsave("plots/d2_dotplot_celltype_markers.png", plot=p, height=10, width=10)

saveRDS(schizo,file.path(project_dir,"03_celltypeannotation/d2_annot.rds"))

