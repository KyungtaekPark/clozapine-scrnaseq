# CellChat input for Figures 7 and S7: the version-6, pheno="all" branch.
# Run: Rscript codes/10_cci/cci.R
# With the original pooled fitted objects: Rscript codes/10_cci/cci.R --from-fits
# See README.md in this directory for inputs, outputs and version information.

cci_state <- function(meta, batches=c("batch1","batch2")) {
  required <- c("celltype", "COBRA_snn_res.0.5", "batch", "pheno")
  if (!all(required %in% names(meta)))
    stop("Missing metadata: ", paste(setdiff(required, names(meta)), collapse=", "))
  if (is.null(rownames(meta)) || anyNA(rownames(meta)) || any(!nzchar(rownames(meta))) ||
      anyDuplicated(rownames(meta))) stop("Expected unique cell IDs as metadata row names.")
  meta <- meta[meta$celltype %in% c("MG", "EC"), , drop=FALSE]
  if (!nrow(meta)) stop("No MG or EC cells in the merged checkpoint.")

  # The EC and MG subobjects inherited their resolution-0.5 fine clusters
  # directly from this merged object. Assign on its own cell IDs; do not
  # import state labels from a checkpoint made with a different definition.
  key <- c("MG:2"="M0", "MG:1"="M0", "MG:14"="M0", "MG:3"="M1", "MG:6"="M2",
           "EC:4"="EC_i", "EC:5"="EC_i", "EC:0"="EC_o", "EC:9"="EC_o", "EC:17"="EC_o")
  cl <- paste(meta$celltype, meta$COBRA_snn_res.0.5, sep=":")
  if (any(!cl %in% names(key)))
    stop("Unmapped cell type/cluster: ", paste(unique(cl[!cl %in% names(key)]), collapse=", "))
  meta$state <- factor(unname(key[cl]), levels=c("M0", "M1", "M2", "EC_i", "EC_o"))
  if (anyNA(meta$batch) || !setequal(as.character(meta$batch), batches))
    stop("Expected these batches on MG/EC cells: ", paste(batches, collapse=", "))
  for (b in batches) {
    sub <- meta[meta$batch == b, , drop=FALSE]
    if (anyNA(sub$pheno) || !setequal(as.character(sub$pheno), c("Control", "Clozapine")))
      stop("Both Control and Clozapine are required for the pooled fit in ", b, ".")
    if (any(table(sub$state) == 0L)) stop("Not all five states are present in ", b, ".")
  }
  meta
}

cci_input <- function(relative, roots) {
  paths <- file.path(roots, relative)
  found <- paths[file.exists(paths)]
  if (!length(found)) stop("Missing input. Checked: ", paste(paths, collapse=", "), call.=FALSE)
  found[1L]
}

cci_fit <- function(rna, meta) {
  stopifnot(identical(colnames(rna), rownames(meta)))
  fit <- CellChat::createCellChat(object=rna, meta=meta, group.by="state")
  fit@DB <- CellChat::CellChatDB.mouse  # Entire mouse database, as in the original fit.
  fit <- CellChat::subsetData(fit)
  fit <- CellChat::identifyOverExpressedGenes(fit)
  fit <- CellChat::identifyOverExpressedInteractions(fit)
  fit <- CellChat::computeCommunProb(fit)
  fit <- CellChat::filterCommunication(fit, min.cells=10)
  fit <- CellChat::computeCommunProbPathway(fit)
  CellChat::aggregateNet(fit)
}

cci_main <- function(args=commandArgs(trailingOnly=TRUE)) {
  usage <- "Usage: Rscript codes/10_cci/cci.R [--from-fits]"
  if (identical(args, "--help")) { message(usage); return(invisible(NULL)) }
  if (length(args) && !identical(args, "--from-fits")) stop(usage)
  from_fits <- identical(args, "--from-fits")
  argv <- commandArgs(FALSE)
  script <- grep("^--file=", argv, value=TRUE)
  script <- if (length(script)) sub("^--file=", "", script[1L]) else if ("-f" %in% argv) argv[match("-f", argv)+1L] else NULL
  if (is.null(script)) stop(usage)
  script_dir <- dirname(normalizePath(script, mustWork=TRUE))
  project <- normalizePath(Sys.getenv("FIG_PROJECT_ROOT", dirname(dirname(script_dir))), mustWork=TRUE)
  data_root <- Sys.getenv("FIG_DATA_ROOT", Sys.getenv("CLOZ_DATA", ""))
  roots <- unique(c(if (nzchar(data_root)) path.expand(data_root), project))
  source(file.path(script_dir, "cci_selected_pathway.R"), local=TRUE)
  if (!requireNamespace("CellChat", quietly=TRUE)) stop("Install CellChat to fit or read CellChat objects.")

  if (!from_fits) {
    if (!requireNamespace("Seurat", quietly=TRUE) || !requireNamespace("future", quietly=TRUE))
      stop("Install Seurat 4.4.0 and future to fit CellChat models.")
    if (R.Version()$major != "4" || as.character(utils::packageVersion("Seurat")) != "4.4.0")
      stop("The fit uses R 4.x and Seurat 4.4.0 (original R: 4.1.1).")
    input <- cci_input("04_batchcorrection/schizo_merge_afbc.rds", roots)
    message("Reading merged Seurat object: ", input)
    obj <- readRDS(input)
    meta <- cci_state(obj[[]])
    # Normalized RNA, not counts, integrated expression or the COBRA assay.
    rna <- Seurat::GetAssayData(obj, assay="RNA", slot="data")
    if (!length(rownames(rna)) || anyDuplicated(colnames(rna)) || !all(rownames(meta) %in% colnames(rna)))
      stop("Normalized RNA data do not contain the expected MG/EC cell IDs.")
    rm(obj)
    dir.create(file.path(project, "10_cci"), recursive=TRUE, showWarnings=FALSE)
    options(future.globals.maxSize=4 * 1024^3)
    # The original launched multiple large fits concurrently. Process one batch
    # at a time, defaulting to a single worker to avoid exhausting available RAM.
    workers <- suppressWarnings(as.integer(Sys.getenv("CCI_WORKERS", "1")))
    if (is.na(workers) || workers < 1L) stop("CCI_WORKERS must be a positive integer.")
    if (workers == 1L) future::plan("sequential") else future::plan("multisession", workers=workers)
  }

  for (i in 1:2) {
    b <- paste0("batch", i)
    rel <- file.path("10_cci", sprintf("cellchat_%d_v6.rds", i))
    if (from_fits) {
      f <- cci_input(rel, roots)
      message("Using pooled fit for ", b, ": ", f)
      fit <- readRDS(f)
      # The author-supplied fits retained the Seurat metadata. Reject a
      # single-condition, different-batch or older five-label fit renamed v6.
      fm <- fit@meta
      expected <- cci_state(fm, b)
      if (nrow(expected) != nrow(fm) || is.list(fit@idents) ||
          !identical(as.character(fit@idents), as.character(expected$state)) ||
          (!is.null(names(fit@idents)) && !identical(names(fit@idents), rownames(expected))))
        stop("Cell identities do not match the v6 pooled ", b, " mapping in ", f)
    } else {
      bm <- meta[meta$batch == b, , drop=FALSE]
      message("Fitting ", b, " on ", nrow(bm), " pooled Control + Clozapine MG/EC cells.")
      fit <- cci_fit(rna[, rownames(bm), drop=FALSE], bm)
      saveRDS(fit, file.path(project, rel))
    }
    # The archived cache's exploratory flags used .01. Its full, unthresholded
    # score columns, not that selected LR list, are the inputs to Figures 7/S7.
    write_cci_screen(fit, outdir=file.path(project, "plots", "cci_v6", b),
                     ec=c("EC_i","EC_o"), mg=c("M0","M1","M2"),
                     p_cutoff=0.01, fold_cutoff=2, min_mg=2L)
    rm(fit)
    gc()
  }
}
if (sys.nframe() == 0L) cci_main()
