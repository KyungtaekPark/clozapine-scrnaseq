# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT", project_dir), mustWork=TRUE)
library(parallel)

fq_root <- file.path(project_dir,"fastq","batch1")
ref <- file.path(project_dir,"reference","refdata-gex-mm10-2020-A")
count_dir <- aggr_dir <- file.path(project_dir,"01_cellranger/dataset1")
stopifnot(dir.exists(fq_root),dir.exists(ref),nzchar(Sys.which("cellranger")))
fastqs <- function(id) {
  f <- list.files(file.path(fq_root,id),pattern="[.](fastq|fq)[.]gz$",recursive=TRUE,full.names=TRUE)
  d <- unique(dirname(f)); if (length(d)!=1L) stop("Expected one FASTQ directory for ",id)
  d
}
dir.create(count_dir,recursive=TRUE,showWarnings=FALSE); setwd(count_dir)

id <- dir(fq_root)
id <- id[grepl("\\d+$",id)]

cellranger <- function(i,nc) {
	sid <- id[i]
  system2("cellranger",shQuote(c("count",paste0("--id=",sid),paste0("--transcriptome=",ref),paste0("--fastqs=",fastqs(sid)),paste0("--sample=",sid),paste0("--localcores=",nc))))
}

stopifnot(length(id)>0L)
status <- mclapply(c(1:length(id)),cellranger,nc=10,mc.cores=8)
stopifnot(all(vapply(status,identical,logical(1),0L)))

# make csv
sid <- rep(NA,length(id))
for (i in 1:length(id)) {
       tmp <- dir(fastqs(id[i]))
       tmp <- tmp[grepl(".gz$",tmp)][1]
       sid[i] <- strsplit(tmp,"_")[[1]][2]
}

sample_id <- id
molecule_h5 <- file.path(count_dir,id,"outs","molecule_info.h5")
csv <- data.frame(sample_id=sample_id,molecule_h5=molecule_h5)

donor <- sid
pheno <- unlist(sapply(sample_id,function(x)strsplit(x,"-")[[1]][1]))

csv <- data.frame(csv,donor=donor,pheno=pheno)
dir.create(aggr_dir,recursive=TRUE,showWarnings=FALSE); setwd(aggr_dir)
write.table(csv,"aggr.csv",sep=",",row.names=F,quote=F)

# aggr
stopifnot(system2("cellranger",c("aggr","--id=aggr","--csv=aggr.csv","--localcores=64")) == 0L)


