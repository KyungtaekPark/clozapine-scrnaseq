# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT",
  if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir),
  mustWork=TRUE)
# Map significant mouse limma DEGs to human orthologs using the offline Ensembl table.
# Run from the project root. Original analysis: R 4.1.1; Seurat 4.4.0 was used upstream.
setwd(project_dir)
ORTHOLOG_FILE <- "ensembl_dec2021_offline.RData"
DEG_DIR <- file.path("results","deg_pseudobulk","limma_voom")
MOUSE_GENE_COL <- "mmusculus_homolog_associated_gene_name"
HUMAN_SYMBOL_COL <- "external_gene_name"

# Load the saved ortholog table without importing other objects into the workspace.
ortholog_env <- new.env(parent=emptyenv())
if (!file.exists(ORTHOLOG_FILE)) stop("Ortholog file not found: ", ORTHOLOG_FILE)
load(ORTHOLOG_FILE, envir=ortholog_env)
if (!exists("human_mouse_ortholog", envir=ortholog_env, inherits=FALSE)) stop("Missing human_mouse_ortholog in ", ORTHOLOG_FILE)
ortholog <- as.data.frame(ortholog_env$human_mouse_ortholog, stringsAsFactors=FALSE)

# Read the significant DEG files for the current fit; ignore stale output files.
fit_summary <- read.csv(file.path(DEG_DIR,"limma_celltype_summary.csv"),stringsAsFactors=FALSE)
if (!all(c("celltype","status") %in% names(fit_summary)) || !nrow(fit_summary) ||
    anyNA(fit_summary[c("celltype","status")]) || anyDuplicated(fit_summary$celltype) ||
    any(!nzchar(fit_summary$celltype)) || any(fit_summary$status!="success"))
  stop("Invalid or unsuccessful fits in limma_celltype_summary.csv.")
deg_files <- file.path(DEG_DIR,paste0(fit_summary$celltype,"_limma_DEG.csv"))
if (!all(file.exists(deg_files))) stop("Missing a current cell-type DEG file in ",DEG_DIR)
read_deg_file <- function(deg_file) {
  result <- read.csv(deg_file, stringsAsFactors=FALSE)
  if (!all(c("gene","logFC") %in% names(result))) stop("Missing gene or logFC column in ", deg_file)
  if (!is.numeric(result$logFC) && any(!is.na(result$logFC))) stop("Expected numeric logFC values in ", deg_file)
  result
}
deg_list <- lapply(deg_files, read_deg_file)
mouse_key <- function(x) sub("\\.[0-9]+$", "", trimws(as.character(x)))
celltype_from_file <- function(x) sub("_limma_DEG\\.csv$", "", basename(x))

# Set either column to NULL above to infer it from the table.
clean_name <- function(x) gsub("[^a-z0-9]+", "_", tolower(x))
column_names_clean <- clean_name(names(ortholog))
if (is.null(MOUSE_GENE_COL)) {
  mouse_deg_genes <- unique(unlist(lapply(deg_list, function(x) mouse_key(x$gene)), use.names=FALSE))
  mouse_deg_genes <- mouse_deg_genes[!is.na(mouse_deg_genes) & nzchar(mouse_deg_genes)]
  overlap_score <- vapply(ortholog, function(x) length(intersect(mouse_deg_genes, mouse_key(x))), integer(1))
  if (!length(overlap_score) || max(overlap_score)==0L) stop("No matching mouse genes; set MOUSE_GENE_COL.")
  hits <- which(overlap_score==max(overlap_score))
  mouse_hits <- hits[grepl("mgi|mouse|mmusculus|mus_musculus", column_names_clean[hits])]
  MOUSE_GENE_COL <- names(ortholog)[c(mouse_hits, hits)[1L]]
}
if (is.null(HUMAN_SYMBOL_COL)) {
  cols <- which(names(ortholog)!=MOUSE_GENE_COL)
  hits <- cols[grepl("hgnc.*symbol|human.*symbol|symbol.*human|hsapiens.*symbol", column_names_clean[cols])]
  if (!length(hits)) hits <- cols[grepl("hgnc|human_gene_name|^external_gene_name$", column_names_clean[cols])]
  if (!length(hits) && length(cols)==1L) hits <- cols
  if (!length(hits)) stop("Could not identify the human symbol column; set HUMAN_SYMBOL_COL.")
  HUMAN_SYMBOL_COL <- names(ortholog)[hits[1L]]
}
if (!MOUSE_GENE_COL %in% names(ortholog)) stop("Mouse gene column not found: ", MOUSE_GENE_COL)
if (!HUMAN_SYMBOL_COL %in% names(ortholog)) stop("Human symbol column not found: ", HUMAN_SYMBOL_COL)
message("Mapping ", MOUSE_GENE_COL, " -> ", HUMAN_SYMBOL_COL)

# Keep all distinct human orthologs; join one-to-many matches with a semicolon.
mapping <- data.frame(mouse_gene=mouse_key(ortholog[[MOUSE_GENE_COL]]),
                      human_gene=trimws(as.character(ortholog[[HUMAN_SYMBOL_COL]])), stringsAsFactors=FALSE)
mapping <- unique(mapping[complete.cases(mapping) & nzchar(mapping$mouse_gene) & nzchar(mapping$human_gene), , drop=FALSE])
if (!nrow(mapping)) stop("The ortholog table contains no usable mouse-human gene pairs.")
mapping_collapsed <- aggregate(human_gene ~ mouse_gene, data=mapping, FUN=function(x) paste(sort(unique(x)), collapse=";"))
write.csv(mapping_collapsed, file.path(DEG_DIR, "mouse_to_human_ortholog_mapping.csv"), row.names=FALSE)

# Annotate each cell type without dropping unmapped DEGs or changing row order.
convert_deg_file <- function(deg_file, result=read_deg_file(deg_file)) {
  celltype <- celltype_from_file(deg_file)
  result$mouse_gene <- as.character(result$gene)
  result$human_gene <- mapping_collapsed$human_gene[match(mouse_key(result$gene), mapping_collapsed$mouse_gene)]
  result$ortholog_mapped <- !is.na(result$human_gene) & nzchar(result$human_gene)
  result$celltype <- rep(celltype, nrow(result))
  first <- c("celltype","mouse_gene","human_gene","ortholog_mapped")
  result <- result[, c(first, setdiff(names(result), c("gene",first))), drop=FALSE]
  write.csv(result, file.path(DEG_DIR, paste0(celltype, "_limma_DEG_human_ortholog.csv")), row.names=FALSE)
  n_deg <- nrow(result)
  n_mapped <- sum(result$ortholog_mapped)
  data.frame(celltype=celltype, n_mouse_deg=n_deg, n_mapped=n_mapped, n_unmapped=n_deg-n_mapped,
             mapping_rate=if (n_deg>0L) 100*n_mapped/n_deg else NA_real_, stringsAsFactors=FALSE)
}
mapping_summary <- do.call(rbind, unname(Map(convert_deg_file, deg_files, deg_list)))
write.csv(mapping_summary, file.path(DEG_DIR, "human_ortholog_mapping_summary.csv"), row.names=FALSE)

# Combine only this run's cell-type files, never a previous combined table.
human_deg_files <- sub("\\.csv$", "_human_ortholog.csv", deg_files)
all_human_deg <- do.call(rbind, lapply(human_deg_files, read.csv, stringsAsFactors=FALSE))
write.csv(all_human_deg, file.path(DEG_DIR, "all_celltypes_limma_DEG_human_ortholog.csv"), row.names=FALSE)
print(mapping_summary)

# Split human orthologs by direction. Positive logFC means higher expression in Clozapine than in Control.
map_mouse_to_human <- function(mouse_genes) {
  human_genes <- mapping_collapsed$human_gene[match(mouse_key(mouse_genes), mapping_collapsed$mouse_gene)]
  human_genes <- human_genes[!is.na(human_genes)]
  if (!length(human_genes)) return(character())
  human_genes <- trimws(unlist(strsplit(human_genes, ";", fixed=TRUE), use.names=FALSE))
  sort(unique(human_genes[nzchar(human_genes)]))
}
extract_directional_human_genes <- function(deg_file, result=read_deg_file(deg_file)) {
  celltype <- celltype_from_file(deg_file)
  clozapine_up <- map_mouse_to_human(result$gene[which(result$logFC>0)])
  clozapine_down <- map_mouse_to_human(result$gene[which(result$logFC<0)])
  writeLines(clozapine_up, file.path(DEG_DIR, paste0(celltype, "_Clozapine_up_human_genes.txt")))
  writeLines(clozapine_down, file.path(DEG_DIR, paste0(celltype, "_Clozapine_down_human_genes.txt")))
  list(celltype=celltype, Clozapine_up=clozapine_up, Clozapine_down=clozapine_down)
}
directional_human_genes <- Map(extract_directional_human_genes, deg_files, deg_list)
names(directional_human_genes) <- celltype_from_file(deg_files)
direction_summary <- do.call(rbind, lapply(directional_human_genes, function(x) {
  data.frame(celltype=x$celltype, n_Clozapine_up=length(x$Clozapine_up), n_Clozapine_down=length(x$Clozapine_down))
}))
write.csv(direction_summary, file.path(DEG_DIR, "directional_human_gene_summary.csv"), row.names=FALSE)
saveRDS(directional_human_genes, file.path(DEG_DIR, "directional_human_genes_by_celltype.rds"))
print(direction_summary)
