# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",
  if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir),
  mustWork=TRUE)
setwd(project_dir)

library(msigdbr)

# The MSigDB release is determined by the installed msigdbr package. Preserve
# the RDS for exact reruns; an updated database may change Hallmark results.
msig <- msigdbr(db_species = "HS", species = "Homo sapiens")
saveRDS(msig, file = "msigdb_human.rds", compress = "xz")
