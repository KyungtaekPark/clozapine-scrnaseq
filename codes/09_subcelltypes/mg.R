# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir


library(Seurat)
library(ggplot2)
library(parallel)
library(monocle3)
library(SeuratWrappers)
library(edgeR)

if(R.Version()$major!=4 | sessionInfo()$otherPkgs$Seurat$Version!="4.4.0") quit(save="no")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)

schizo_mg <- readRDS(file.path(project_dir,"05_subcelltype/schizo_merge_afbc_MG.rds"))
dim(schizo_mg)
# 24510 40865

cluster <- schizo_mg$COBRA_snn_res.0.5
cluster <- factor(cluster,levels=c(1,2,14,3,6))
schizo_mg <- AddMetaData(schizo_mg,cluster,"cluster")
schizo_mg <- SetIdent(schizo_mg,value=schizo_mg$cluster)

## Trajectory analysis with refering https://rpubs.com/mahima_bose/Seurat_and_Monocle3_p
cds <- as.cell_data_set(schizo_mg)
head(colData(cds))
fData(cds)
rownames(fData(cds))[1:10]
fData(cds)$gene_short_name <- rownames(fData(cds))
head(fData(cds))
head(counts(cds))

recreate.partitions <- c(rep(1, length(cds@colData@rownames)))
names(recreate.partitions) <- cds@colData@rownames
recreate.partitions <- as.factor(recreate.partitions)

cds@clusters@listData[["UMAP"]][["partitions"]] <- recreate.partitions

list.cluster <- schizo_mg@active.ident
cds@clusters@listData[["UMAP"]][["clusters"]] <- list.cluster
cds@int_colData@listData[["reducedDims"]]@listData[["UMAP"]] <- schizo_mg@reductions$umap@cell.embeddings
cds <- learn_graph(cds, use_partition = F)
cds <- order_cells(cds, reduction_method = "UMAP", root_cells = colnames(cds[, clusters(cds) == 2]))
cds$monocle3_pseudotime <- pseudotime(cds)
schizo_mg.pseudo <- as.data.frame(colData(cds))
cds <- estimate_size_factors(cds)

## Add gene names into CDS
cds@rowRanges@elementMetadata@listData[["gene_short_name"]] <- rownames(schizo_mg[["RNA"]])

schizo_mg$pseudotime <- pseudotime(cds)

schizo_mg <- SetIdent(schizo_mg,value=schizo_mg$cluster)
FeaturePlot(schizo_mg, features = "pseudotime",label=T) + theme_minimal() + theme(title=element_blank(),axis.title=element_blank(),axis.text=element_blank(),axis.ticks=element_blank())
ggsave("plots/featureplot_mg_pseudotime.png",height=5,width=5)

# boxplot across pseudotime
meta <- schizo_mg@meta.data

ggplot(meta, aes(pseudotime, reorder(cluster, pseudotime), fill = cluster)) + geom_boxplot() + theme_minimal() + xlab(NULL) + ylab(NULL)
ggsave("plots/boxplot_mg_pseudotime.png",height=3,width=4)

df <- data.frame(
  cluster = meta$cluster,
  pheno = factor(meta$pheno, levels = c("Control", "Clozapine")),
  pseudotime = meta$pseudotime,
  stringsAsFactors = FALSE
)
df <- df[is.finite(df$pseudotime) & !is.na(df$pheno) & !is.na(df$cluster), , drop = F]

# Preserve the top-to-bottom cluster order in the reference figure.
cluster_order <- c("3", "6", "1", "14", "2")
cluster_order <- c(intersect(cluster_order, unique(df$cluster)),
                   setdiff(unique(df$cluster), cluster_order))
df$cluster <- factor(df$cluster, levels = rev(cluster_order))

p <- ggplot(df, aes(x = cluster, y = pseudotime, fill = pheno)) +
  geom_boxplot(width = 0.7, position = position_dodge(width = 0.8),
               outlier.size = 0.4, outlier.alpha = 0.3) +
  coord_flip() +
  scale_fill_manual(values = c("Control" = "#4DBBD5", "Clozapine" = "#E64B35"),
                    drop = FALSE) +
  labs(x = "MG cluster", y = "Pseudotime", fill = NULL) +
  theme_classic(base_size = 13) +
  theme(legend.position = "top", axis.text = element_text(colour = "black"))

ggsave("plots/boxplot_mg_pseudotime_by_pheno.png",width = 8, height = 6, dpi = 300, bg = "white")

target_genes <- c("P2ry12","Tmem119","Fcrls","Hexb","Sall1", # Resting microglia
                  "Tnf","Il1b", # M1 microglia (Pro-inflammatory)
                  "Tgfb1","Il10") # M2 microglia (Anti-inflammatory)

cluster <- schizo_mg$COBRA_snn_res.0.5
cluster <- factor(cluster,levels=c(2,1,14,3,6))
schizo_mg <- AddMetaData(schizo_mg,cluster,"cluster")
schizo_mg <- SetIdent(schizo_mg,value=schizo_mg$cluster)

DotPlot(schizo_mg, features = rev(target_genes)) + coord_flip() #+ RotatedAxis()
ggsave("plots/dotplot_mg_markers.png", height=8, width=5)

### Compare pseudotime across phenotype
df <- schizo_mg@meta.data
pheno <- as.character(df$pheno)
stopifnot(all(pheno %in% c("Control","Clozapine")))
df$pheno <- as.integer(pheno == "Clozapine")
df <- df[is.finite(df$pseudotime), , drop=FALSE]

res <- glm(pheno~pseudotime+cluster,df,family="binomial")
summary(res)$coefficients # p(pseudotime) = 1.31e-07

schizo_mg <- SetIdent(schizo_mg,value=schizo_mg$cluster)
FeaturePlot(schizo_mg, features = "pseudotime",label=T) + theme_minimal() + theme(title=element_blank(),axis.title=element_blank())
ggsave("plots/featureplot_mg_pseudotime_axis_texts.png",height=5,width=5)


mg_umap <- schizo_mg@reductions$umap@cell.embeddings
rm_loc <- which(mg_umap[,1] > 0)

schizo_mg_rm_loc_for_featureplot <- schizo_mg[,-rm_loc]
schizo_mg_rm_loc_for_featureplot <- SetIdent(schizo_mg_rm_loc_for_featureplot,value=schizo_mg_rm_loc_for_featureplot$cluster)
FeaturePlot(schizo_mg_rm_loc_for_featureplot, features = "pseudotime", label=T) + theme_void() + theme(title=element_blank())
ggsave("plots/featureplot_mg_pseudotime_rm_outliers.png",height=5,width=5)

mg_state <- rep(NA,ncol(schizo_mg))
mg_state[which(schizo_mg$cluster %in% c(2))] <- "M0"
mg_state[which(schizo_mg$cluster %in% c(1))] <- "M0/1"
mg_state[which(schizo_mg$cluster %in% c(14))] <- "M0/2"
mg_state[which(schizo_mg$cluster %in% c(3))] <- "M1"
mg_state[which(schizo_mg$cluster %in% c(6))] <- "M2"
mg_state <- factor(mg_state,levels=c("M0","M0/1","M0/2","M1","M2"))

schizo_mg <- AddMetaData(schizo_mg,mg_state,"mg_state")

saveRDS(schizo_mg,file.path(project_dir,"05_subcelltype/schizo_merge_afbc_MG_add_pseudotime.rds"))

### Pseudobulk
ASSAY <- "RNA"
ANIMAL_COL <- "ind"
#CELLTYPE_COL <- "celltype"
SUBCLUSTER_COL <- "COBRA_snn_res.0.5"
CONDITION_COL <- "pheno"
BATCH_COL <- "batch"

OUTDIR <- file.path("results","deg_pseudobulk","mg")
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)

required_columns <- c(ANIMAL_COL,#CELLTYPE_COL,
		      SUBCLUSTER_COL,CONDITION_COL,BATCH_COL)
missing_columns <- setdiff(required_columns,colnames(schizo_mg@meta.data))

## raw RNA count: gene × cell
count_mat <- GetAssayData(schizo_mg,assay=ASSAY,slot="counts")
cell_meta <- schizo_mg@meta.data[colnames(count_mat),required_columns,drop=FALSE]
colnames(cell_meta) <- c("individual",#"celltype",
			 "subcluster","condition","batch")
cell_meta[] <- lapply(cell_meta,as.character)

cell_meta$pb_id <- paste(cell_meta$individual,#cell_meta$celltype,
			 cell_meta$subcluster,sep="___")
pb_factor <- factor(cell_meta$pb_id,levels=unique(cell_meta$pb_id))

## cell × pseudobulk membership matrix
aggregation_mat <- Matrix::sparse.model.matrix(~0+pb_factor)
colnames(aggregation_mat) <- levels(pb_factor)

## gene × individual-subcluster raw count matrix
gene_by_animal_subcluster <- count_mat %*% aggregation_mat

pb_meta <- cell_meta[!duplicated(cell_meta$pb_id),c("pb_id","individual",#"celltype",
						    "subcluster","condition","batch"),drop=FALSE]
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
N_CORES <- 50

OUTDIR <- file.path("results","deg_pseudobulk","mg","limma_voom")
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

limma_summary <- do.call(rbind, mclapply(subclusters,run_limma_subcluster,mc.cores=length(subclusters)))

write.csv(limma_summary,file.path(OUTDIR,"limma_subcluster_summary.csv"),row.names=F)
saveRDS(limma_summary,file.path(OUTDIR,"limma_subcluster_summary.rds"))

print(limma_summary)

### Heatmap NF-kappa B genes 
nfkb_genes <- read.table("known_genesets/KEGG_nfkb_mouse_genes.txt",head=F,sep="\t")$V1
sig_marker <- do.call(rbind,lapply(c(2,1,14,3,6),function(cl) {
				   sig <- read.csv(paste0("results/deg_pseudobulk/mg/limma_voom/cl",cl,"_limma_DEG.csv"),head=T)
				   sig$cluster <- rep(cl, nrow(sig))
				   sig
      				}))

gene_list <- sig_marker[which(sig_marker$gene %in% nfkb_genes),] # None

