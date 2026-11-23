# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir
# R version 4.1.1 and Seurat version 4.0.5

library(Seurat)
library(ggplot2)
library(CellChat)
library(parallel)

if(R.Version()$major!=4 | sessionInfo()$otherPkgs$Seurat$Version!="4.4.0") quit(save="no")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)

schizo_m <- readRDS(file.path(project_dir,"04_batchcorrection/schizo_merge_afbc.rds"))
dim(schizo_m)
# 24510 82530
schizo_sub <- schizo_m[,which(schizo_m$celltype %in% c("MG","EC"))]
dim(schizo_sub)
# 24510 72385

schizo_mg <- readRDS(file.path(project_dir,"05_subcelltype/schizo_merge_afbc_MG_add_pseudotime.rds"))
schizo_ec <- readRDS(file.path(project_dir,"05_subcelltype/schizo_merge_afbc_EC_add_pseudotime.rds"))

state <- rbind(data.frame(cid=colnames(schizo_mg),state=schizo_mg$mg_state),data.frame(cid=colnames(schizo_ec),state=schizo_ec$ec_state))

i <- match(colnames(schizo_sub),state$cid)
stopifnot(!anyDuplicated(state$cid), !anyNA(i), !anyNA(state$state[i]))
schizo_sub$state <- droplevels(factor(state$state[i]))

schizo_mgec_1 <- schizo_sub[,which(schizo_sub$batch=="batch1")]
schizo_mgec_2 <- schizo_sub[,which(schizo_sub$batch=="batch2")]

saveRDS(schizo_mgec_1,file.path(project_dir,"10_cci/schizo_mgec_1.rds"))
saveRDS(schizo_mgec_2,file.path(project_dir,"10_cci/schizo_mgec_2.rds"))

# Set the ligand-receptor interaction database
CellChatDB <- CellChatDB.mouse
# use all CellChatDB for cell-cell communication analysis
CellChatDB.use <- CellChatDB 

options(future.globals.maxSize = 4 * 1024^3)  # Allow up to 4 GiB for exported objects

ByBatch <- function(batch,pheno="all") {
	schizo_data <- readRDS(paste0(file.path(project_dir,"10_cci/schizo_mgec_"),batch,".rds"))
	schizo_mat <- schizo_data@assays$RNA@data # normalized data matrix
	meta <- schizo_data@meta.data # a dataframe with rownames containing cell mata data
	meta$state = droplevels(meta$state, exclude = setdiff(levels(meta$state),unique(meta$state)))

        if(pheno=="all") {
        	cell_use <- c(1:nrow(meta))
	} else {
		cell_use <- which(meta$pheno==pheno)
	}

	# Prepare input data for CelChat analysis
	input_data <- schizo_mat[, cell_use]
	input_meta <- meta[cell_use,]
	unique(meta$state) # check the cell labels

	# Create a CellChat object
	cellchat <- createCellChat(object = input_data, meta = input_meta, group.by = "state")

	# set the used database in the object
	cellchat@DB <- CellChatDB.use

	# Preprocessing the expression data for cell-cell communication analysis
	# subset the expression data of signaling genes for saving computation cost
	cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
	future::plan("multicore", workers = 50) # do parallel
	cellchat <- identifyOverExpressedGenes(cellchat)
	cellchat <- identifyOverExpressedInteractions(cellchat)

	# Compute the communication probability and infer cellular communication network
	cellchat <- computeCommunProb(cellchat)
	# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
	cellchat <- filterCommunication(cellchat, min.cells = 10)

	# Infer the cell-cell communication at a signaling pathway level
	cellchat <- computeCommunProbPathway(cellchat)

	# Calculate the aggregated cell-cell communication network
	cellchat <- aggregateNet(cellchat)
	saveRDS(cellchat,paste0(file.path(project_dir,"10_cci/cellchat_"),batch,".rds"))
}

mclapply(c(1,2),ByBatch,mc.cores=2)

# bubble plots and chord diagram
source(file.path(code_dir,"10_cci/cci_selected_pathway.R"))
Plot_ByBatch <- function(batch) {
	res <- readRDS(file.path(project_dir,"10_cci",paste0("cellchat_",batch,".rds")))

	cci_selected <- plot_selected(
	  object = res,
	  ec = c("EC_i", "EC_o"),
	  mg = c("M0", "M0/1", "M0/2", "M1"),
	  outdir = paste0("plots/cci/batch",batch),
	  p_cutoff = 0.01,
	  fold_cutoff = 2,
	  min_mg = 2L,
	  chord_scope = "full_pathway",
	  dpi = 300
	) 
}

lapply(c(1:2),Plot_ByBatch)

