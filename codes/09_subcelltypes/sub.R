# Split the corrected merged object into EC and MG cells; do not re-cluster.
# Rscript codes/09_subcelltypes/sub.R
args <- commandArgs(FALSE)
f <- grep("^--file=",args,value=TRUE)
script <- if (length(f)) sub("^--file=","",f[1L]) else if ("-f" %in% args) args[match("-f",args)+1L] else NULL
if (is.null(script)) stop("Run this file with Rscript or R -f.")
root <- dirname(dirname(dirname(normalizePath(script,mustWork=TRUE))))
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",root),mustWork=TRUE)
setwd(project_dir)

library(Seurat)
if (R.Version()$major != "4" || as.character(packageVersion("Seurat")) != "4.4.0")
  stop("Use R 4.x and Seurat 4.4.0 as in the original analysis.")
data_root <- Sys.getenv("FIG_DATA_ROOT",Sys.getenv("CLOZ_DATA",""))
inputs <- file.path(unique(c(if(nzchar(data_root)) path.expand(data_root), project_dir)),
                    "04_batchcorrection","schizo_merge_afbc.rds")
override <- Sys.getenv("FIG_MERGED_RDS","")
if (nzchar(override)) inputs <- path.expand(override)
inputs <- inputs[file.exists(inputs)]
if (!length(inputs)) stop("Missing corrected merged Seurat object; run 04_merge/merge.R or set FIG_MERGED_RDS.")
schizo_m <- readRDS(inputs[1L])
meta <- schizo_m[[]]
if (!"celltype" %in% names(meta) || !all(c("MG","EC") %in% as.character(meta$celltype)))
  stop("Merged object must contain MG and EC celltype labels.")
dir.create("05_subcelltype",recursive=TRUE,showWarnings=FALSE)
for (ct in c("MG","EC")) {
  ids <- rownames(meta)[which(as.character(meta$celltype)==ct)]
  saveRDS(schizo_m[,ids],file.path("05_subcelltype",paste0("schizo_merge_afbc_",ct,".rds")))
}



