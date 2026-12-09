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

library(biomaRt)

host <- "https://dec2021.archive.ensembl.org"

human_mart <- useMart(
  biomart = "ensembl",
  dataset = "hsapiens_gene_ensembl",
  host = host
)

mouse_mart <- useMart(
  biomart = "ensembl",
  dataset = "mmusculus_gene_ensembl",
  host = host
)

attributes <- c(
  "ensembl_gene_id",
  "external_gene_name",
  "entrezgene_id",
  "gene_biotype",
  "chromosome_name",
  "start_position",
  "end_position",
  "strand",
  "description"
)

human.db <- getBM(
  attributes = attributes,
  mart = human_mart
)

mouse.db <- getBM(
  attributes = attributes,
  mart = mouse_mart
)

human_mouse_ortholog <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "external_gene_name",
    "mmusculus_homolog_ensembl_gene",
    "mmusculus_homolog_associated_gene_name",
    "mmusculus_homolog_orthology_type"
  ),
  mart = human_mart
)

human_mouse_ortholog <- human_mouse_ortholog[
  human_mouse_ortholog$mmusculus_homolog_ensembl_gene != "",
]

save(
  human.db,
  mouse.db,
  human_mouse_ortholog,
  file = "ensembl_dec2021_offline.RData",
  compress = "xz"
)

