# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir
library(Seurat)
#library(Matrix)
#library(ggplot2)
#library(dplyr)
#library(tidyverse)
#library(biomaRt)
library(parallel)
#library(ggrepel)

if(R.Version()$major!=4 | sessionInfo()$otherPkgs$Seurat$Version!="4.4.0") quit(save="no")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)

schizo_m <- readRDS(file.path(project_dir,"04_batchcorrection/schizo_merge_afbc.rds"))
dim(schizo_m)
# 24510 82530

By_celltype <- function(celltype) {
	sub <- schizo_m[,schizo_m$celltype==celltype]
	saveRDS(sub,paste0(file.path(project_dir,"05_subcelltype/schizo_merge_afbc_"),celltype,".rds"))
}

mclapply(c("MG","EC"),By_celltype,mc.cores=2)



