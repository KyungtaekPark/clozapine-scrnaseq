# Standalone figure script. From codes/: Rscript figure_scripts/figureS2.R
# Run from codes/: R4 --vanilla --slave -f figure_scripts/figureS2.R --args --overwrite
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figureS2.R"
  args <- commandArgs(trailingOnly=FALSE)
  sep <- match("--args",args,nomatch=length(args)+1L)
  args <- head(args,sep-1L)
  dash <- which(args %in% c("-f","--file") & seq_along(args)<length(args))
  passed <- c(sub("^--file=","",args[startsWith(args,"--file=")]),args[dash+1L])
  via_source <- unlist(lapply(sys.frames(),function(fr) {
    p <- fr$ofile
    if (is.character(p) && length(p)==1L) p else character()
  }),use.names=FALSE)
  candidates <- c(passed,rev(via_source),file.path("figure_scripts",name),
                  file.path("codes","figure_scripts",name),file.path("codes_public","figure_scripts",name),name)
  hit <- candidates[basename(candidates)==name & file.exists(candidates)]
  if (!length(hit)) stop("Cannot locate ",name,"; run the script with Rscript or R -f.",call.=FALSE)
  dirname(normalizePath(hit[1L],mustWork=TRUE))
})
fig_project_root <- local({
  parent <- dirname(fig_script_dir)
  root <- if (identical(basename(parent),"codes") ||
             (identical(basename(parent),"codes_public") && !dir.exists(file.path(parent,"results")) &&
              dir.exists(file.path(dirname(parent),"results")))) dirname(parent) else parent
  normalizePath(Sys.getenv("FIG_PROJECT_ROOT",root),mustWork=TRUE)
})
fig_fixed_output <- function(id) id %in% c("figure2","figureS4")
fig_output_root <- function() {
  path <- path.expand(Sys.getenv("FIG_OUT","figures"))
  if (grepl("^/",path)) path else file.path(fig_project_root,path)
}
fig_checkpoint_paths <- function(relative) {
  preferred <- Sys.getenv("FIG_DATA_ROOT",Sys.getenv("CLOZ_DATA",""))
  roots <- if (nzchar(preferred)) c(path.expand(preferred),fig_project_root) else fig_project_root
  file.path(unique(roots),relative)
}
# ---- End Project paths ----
# ---- common ----
# All relative input paths in the panel code are anchored at the project, not codes/.
setwd(fig_project_root)
# ---- layout ----
# Bounding boxes in PDF points (left, top, right, bottom); y increases down.
# Empty page margins are removed. Figure 1 and S4 have no panel letters in the original.
fig_boxes <- function(frame, cells, tags=TRUE, tag_size=14, title_size=14) {
  cells <- matrix(cells,ncol=4,byrow=TRUE,dimnames=list(LETTERS[seq_len(length(cells)/4)],NULL))
  list(frame=frame, cells=cells, tags=tags, tag_size=tag_size, title_size=title_size)
}
fig_layouts <- list(
  figure1=fig_boxes(c(0,0,685,320), c(8,8,299,312, 305,8,677,312), FALSE,14,14),
  figure2=fig_boxes(c(0,0,680,860), c(12,8,668,178, 12,186,249,850, 260,186,668,850)),
  figure3=fig_boxes(c(0,0,680,650), c(9,9,224,640, 232,9,447,640, 455,9,670,640)),
  # Marker dotplot and trajectory share the middle row; DEG and Hallmark panels use the full bottom row.
  figure4=fig_boxes(c(0,0,722,955), c(10,8,310,204, 322,8,712,204, 10,214,310,445, 322,214,712,445,
                                     10,455,271,945, 283,455,712,945)),
  figure6=fig_boxes(c(0,0,714,995), c(10,8,307,196, 320,8,704,414, 10,206,307,414,
                                     10,426,294,985, 306,426,704,985)),
  figure7=fig_boxes(c(0,0,835,810), c(10,9,405,399, 416,9,824,399, 10,410,405,800, 416,410,824,800),tag_size=16),
  figureS1=fig_boxes(c(34,63,619,847),c(64,79,289,328,295,79,611,328,64,336,611,587,64,594,611,837),tag_size=16),
  # Retain A/B on the top row. Give 16 animals the full page width for counts and QC.
  figureS2=fig_boxes(c(34,63,608,729),c(47,75,395,263, 404,75,599,263, 47,273,599,409, 47,419,599,718),tag_size=16),
  figureS3=fig_boxes(c(34,63,608,831), as.vector(t(do.call(rbind,lapply(0:4,function(i)
    rbind(c(53,77+149*i,318,221+149*i),c(323,77+149*i,601,221+149*i)))))),tag_size=16),
  figureS4=fig_boxes(c(0,0,620,535), c(10,10,305,525, 315,10,610,525),FALSE,16),
  # Read left-to-right: pseudotime, full mouse DEG heatmap, compact two-column count table.
  figureS5=fig_boxes(c(0,0,684,478), c(10,8,247,467, 257,8,547,467, 557,8,674,467),tag_size=16),
  # One direction per row; batch 1 and batch 2 are shown within each panel.
  figureS6=fig_boxes(c(0,0,835,952), c(10,8,825,572, 10,583,825,942),tag_size=16))
# ---- End layout ----
need <- function(path) {
  if (length(path)!=1L || is.na(path) || !file.exists(path) || dir.exists(path))
    stop("Required file not found: ",paste(path,collapse=", "),call.=FALSE)
  path
}
fig_dpi <- function() {
  x <- suppressWarnings(as.integer(Sys.getenv("FIG_DPI","600")))
  if (is.na(x) || x<300L || x>1800L) stop("FIG_DPI must be 300–1800.")
  x
}
fig_text_scale <- function() {
  k <- suppressWarnings(as.numeric(Sys.getenv("FIG_TEXT_SCALE","1.22")))
  if (length(k)!=1L || !is.finite(k) || k < .8 || k > 1.8) stop("FIG_TEXT_SCALE must be between 0.8 and 1.8.")
  k
}
# Use inherited grid text magnification, not increased raster dimensions. Nested
# cowplots, geom_text, repelled labels, strips and legend text share this factor.
# Enter the same context for measurement AND rendering, never twice for drawing.
fig_text_context <- function(expr) {
  grid::pushViewport(grid::viewport(gp=grid::gpar(cex=fig_text_scale())))
  on.exit(grid::popViewport())
  force(expr)
}
fig_draw_panel <- function(g) fig_text_context(grid::grid.draw(g))
fig_header_scale <- function() 1 + .55*(fig_text_scale()-1)

# Measure vector text on a Cairo device. For mandated one-line titles, widen
# the outer sheet if necessary; panel dimensions and font sizes do not change.
fig_title_width <- function(label,size) {
  vapply(label,function(line) {
    g <- grid::textGrob(line,gp=grid::gpar(fontfamily="serif",fontface="bold",fontsize=size))
    72*grid::convertWidth(grid::grobWidth(g),"inches",valueOnly=TRUE)
  },numeric(1),USE.NAMES=FALSE)
}
fig_heading_plan <- function(id,heading,width,size) {
  heading <- trimws(gsub("[[:space:]]+"," ",heading))
  probe <- tempfile("title-metrics-",fileext=".pdf")
  grDevices::cairo_pdf(probe,width=max(2,width/72),height=1,family="sans")
  dev <- grDevices::dev.cur()
  on.exit({if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev); unlink(probe)})
  if (id %in% c("figure2","figureS4","figureS5")) {
    lines <- heading
  } else {
    lines <- character(); current <- ""
    for (word in strsplit(heading," ",fixed=TRUE)[[1L]]) {
      candidate <- if (nzchar(current)) paste(current,word) else word
      if (nzchar(current) && fig_title_width(candidate,size) > .985*width) {
        lines <- c(lines,current); current <- word
      } else current <- candidate
    }
    lines <- c(lines,current)
  }
  list(lines=lines,width=max(width,1.025*max(fig_title_width(lines,size))))
}
art <- function(path) {
  path <- need(path)
  if (!requireNamespace("magick",quietly=TRUE)) stop("Install magick to use external artwork.")
  ext <- tolower(tools::file_ext(path))
  if (ext=="pdf") {
    if (!requireNamespace("pdftools",quietly=TRUE)) stop("Install pdftools for PDF panel imports.")
    if (pdftools::pdf_info(path)$pages!=1L) stop("Expected a single panel on one PDF page: ",path)
    im <- magick::image_read(pdftools::pdf_render_page(path, page=1L, dpi=fig_dpi()))
  } else {
    im <- magick::image_read(path)
    if (length(im)!=1L) stop("Supply a single-page, final RGB panel: ",path)
  }
  g <- grid::rasterGrob(as.raster(im),interpolate=FALSE)
  if (ext!="pdf") attr(g,"pixel_dimensions") <- unname(unlist(magick::image_info(im)[1,c("width","height")]))
  g
}
fig_override <- function(id, key) {
  base <- file.path(Sys.getenv("FIG_INPUT","figure_inputs"),"overrides",paste0(id,"_",key))
  p <- paste0(base,c(".pdf",".tif",".tiff",".png")); p <- p[file.exists(p)]
  if (length(p)>1L) stop("Multiple overrides supplied: ",paste(p,collapse=", "))
  p
}
fig_grob <- function(x) {
  if (inherits(x,"patchwork")) return(patchwork::patchworkGrob(x))
  if (inherits(x,"ggplot")) return(ggplot2::ggplotGrob(x))
  if (grid::is.grob(x)) return(x)
  stop("Panel factory did not return a ggplot or a grid grob.")
}
# All devices are opened explicitly. Only successful renders are renamed to final filenames.
fig_device <- function(path,w,h,draw) {
  ext <- tools::file_ext(path); tmp <- tempfile("device-",tmpdir=dirname(path),fileext=paste0(".",ext))
  if (ext=="pdf") {
    if (!capabilities("cairo")) stop("R requires Cairo for publication PDF output.")
    grDevices::cairo_pdf(tmp,width=w,height=h,family="sans",bg="white",fallback_resolution=fig_dpi())
  } else {
    if (!requireNamespace("ragg",quietly=TRUE)) stop("Install ragg for TIFF output.")
    ragg::agg_tiff(tmp,width=w,height=h,units="in",res=fig_dpi(),compression="lzw",background="white")
  }
  device <- grDevices::dev.cur()
  on.exit({ if (device %in% grDevices::dev.list()) grDevices::dev.off(device); if (file.exists(tmp)) unlink(tmp) })
  grid::grid.newpage(); draw(); grDevices::dev.off(device)
  if (!file.rename(tmp,path)) stop("Could not finalize ",path)
}
fig_paths <- function(folder, name) file.path(folder,paste0(name,c(".pdf",".tiff")))
fig_save_pair <- function(folder,name,w,h,draw) {
  paths <- fig_paths(folder,name); ok <- FALSE
  on.exit(if (!ok) unlink(paths[file.exists(paths)]))
  for (p in paths) fig_device(p,w,h,draw)
  ok <- TRUE
}
# A dense journal panel can show all cells but not all gene names at print size.
# Page through the same plotted effects, preserving the exact gene/group order.
fig_deg_key <- function(tiles, stem) {
  required <- c("gene_order","gene","group_order","group","group_shown","plotted_logFC","axis_label")
  if (!all(required %in% names(tiles))) stop("Invalid mouse DEG tile schema.")
  utils::write.table(tiles,paste0(stem,"_tiles.tsv"),sep="\t",quote=TRUE,row.names=FALSE,na="NA")
  t <- tiles[tiles$group_shown %in% TRUE,,drop=FALSE]
  if (!nrow(t) || all(t$axis_label %in% TRUE)) return(invisible(NULL))
  genes <- unique(t$gene[order(t$gene_order)])
  groups <- as.character(unique(t$group[order(t$group_order)]))
  m <- matrix(NA_real_,length(genes),length(groups),dimnames=list(genes,groups))
  m[cbind(match(t$gene,genes),match(t$group,groups))] <- t$plotted_logFC
  bound <- max(c(0,abs(m[is.finite(m)])))
  if (bound==0) bound <- 1
  cols <- grDevices::colorRampPalette(c("#2166AC","white","#B2182B"))(257)
  keypath <- paste0(stem,"_all_genes.pdf")
  tmp <- tempfile("degs-",tmpdir=dirname(stem),fileext=".pdf")
  grDevices::cairo_pdf(tmp,width=max(7,3.1+length(groups)*.48),height=9.5,family="sans")
  dev <- grDevices::dev.cur()
  on.exit({if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev); if(file.exists(tmp)) unlink(tmp)})
  parts <- split(seq_along(genes),ceiling(seq_along(genes)/36))
  for (j in seq_along(parts)) {
    ids <- parts[[j]]; xx <- seq(.40,.91,length.out=length(groups)+1L)
    x <- (head(xx,-1)+tail(xx,-1))/2
    y <- .853-(seq_along(ids)-1)*.0215
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(gp=grid::gpar(cex=fig_text_scale())))
    grid::grid.text(sprintf("%s: all plotted mouse DEGs (%d/%d)",basename(stem),j,length(parts)),.05,.963,
      just="left",gp=grid::gpar(fontsize=12,fontface="bold"))
    grid::grid.text("Clozapine vs Control    |    Blue: lower     Red: higher     Blank: not plotted",.05,.932,
      just="left",gp=grid::gpar(fontsize=8))
    grid::grid.text(groups,x,.891,gp=grid::gpar(fontsize=8))
    grid::grid.text(genes[ids],.05,y,just="left",gp=grid::gpar(fontsize=8.5))
    for (k in seq_along(groups)) {
      v <- m[ids,k]; fill <- rep("white",length(v)); ok <- is.finite(v)
      fill[ok] <- cols[1L+round(128*(1+v[ok]/bound))]
      grid::grid.rect(x=x[k],y=y,width=.9*diff(xx)[k],height=.019,
        gp=grid::gpar(fill=fill,col="grey85",lwd=.4))
    }
    grid::grid.text(sprintf("Color limits: +/- %.3g log2 FC. Exact values: companion tiles.tsv.",bound),
      .05,.047,just="left",gp=grid::gpar(fontsize=8))
    grid::popViewport()
  }
  grDevices::dev.off(dev)
  if (!file.rename(tmp,keypath)) stop("Could not finalize ",keypath)
  invisible(keypath)
}
fig_panel_box <- function(x,L) {
  x[2] <- x[2]+if (L$tags) L$tag_size*fig_header_scale()+2 else 0
  x
}
fig_new_dir <- function(base,id) {
  # Only versioned figures use numbered output directories.
  stem <- file.path(base,id); d <- stem; i <- 1L
  dir.create(base,recursive=TRUE,showWarnings=FALSE)
  while (!dir.create(d,showWarnings=FALSE)) {
    if (!dir.exists(d)) stop("Output directory is not writable: ",d)
    i <- i+1L; d <- paste0(stem,"_run",sprintf("%02d",i))
  }
  d
}
fig_publish_fixed <- function(stage,dest,id,keys) {
  # Only replace renderer-owned paths. Leave user files and old numbered runs alone.
  stem <- paste0(id,"_",keys)
  rel <- c("title.txt","status.tsv",paste0(id,c(".pdf",".tiff")),
           file.path("panels",as.vector(outer(stem,c(".pdf",".tiff"),paste0))))
  audit <- if (id=="figure2") "figure2_B" else c("figureS4_A","figureS4_B")
  rel <- c(rel,file.path("panels",as.vector(outer(audit,c("_tiles.tsv","_all_genes.pdf"),paste0))))
  if (id=="figure2") rel <- c(rel,"panels/figure2_A_mouse_DEG_counts.csv")
  fresh <- list.files(stage,recursive=TRUE)
  if (length(setdiff(fresh,rel))) stop("Unrecognized files in staged figure: ",paste(setdiff(fresh,rel),collapse=", "))
  lock <- paste0(dest,".publish-lock")
  if (!dir.create(lock,showWarnings=FALSE)) stop("Cannot lock figure destination: ",lock)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  link <- function(p) { z <- Sys.readlink(p); !is.na(z) & nzchar(z) }
  if (any(link(c(dest,file.path(dest,"panels"))))) stop("Refusing to replace a symlinked figure directory: ",dest)
  if (!dir.exists(dest)) {
    if (!file.rename(stage,dest)) stop("Could not publish figure: ",dest)
    return(invisible(TRUE))
  }
  pd <- file.path(dest,"panels")
  if (!dir.exists(pd) && !dir.create(pd)) stop("Could not create ",pd)
  target <- file.path(dest,rel)
  if (any(dir.exists(target) | link(target))) stop("A managed figure file is a directory or symlink in ",dest)
  # Holding the old outputs until commit allows rollback after a failed rename.
  old <- tempfile(paste0(".",id,"-rollback-"),tmpdir=dirname(dest))
  if (!dir.create(old)) stop("Cannot create rollback directory: ",old)
  saved <- moved <- integer(); committed <- FALSE
  on.exit({
    ok <- TRUE
    if (!committed) {
      if (length(moved)) ok <- unlink(target[moved])==0L
      for (i in rev(saved)) if (!file.rename(file.path(old,as.character(i)),target[i])) ok <- FALSE
    }
    if (ok) unlink(old,recursive=TRUE) else warning("Restore failed. Previous files are retained in ",old)
  },add=TRUE,after=FALSE)
  for (i in which(file.exists(target))) {
    if (!file.rename(target[i],file.path(old,as.character(i)))) stop("Cannot preserve ",target[i])
    saved <- c(saved,i)
  }
  for (i in which(rel %in% fresh)) {
    if (!file.rename(file.path(stage,rel[i]),target[i])) stop("Cannot install ",target[i])
    moved <- c(moved,i)
  }
  committed <- TRUE
  invisible(TRUE)
}
render_figure <- function(id,title,panels,allow_override=TRUE) {
  L <- fig_layouts[[id]]; keys <- names(panels)
  if (is.null(L) || !length(keys) || anyDuplicated(keys) || !all(keys %in% rownames(L$cells))) stop("Invalid figure layout: ",id)
  if (!capabilities("cairo") || !requireNamespace("ragg",quietly=TRUE)) stop("Install ragg and use an R build with Cairo.")
  base <- fig_output_root(); fixed <- fig_fixed_output(id)
  if (fixed) {
    dir.create(base,showWarnings=FALSE,recursive=TRUE)
    dest <- file.path(base,id)
    out <- tempfile(paste0(".",id,"-stage-"),tmpdir=base)
    if (!dir.create(out)) stop("Cannot create figure staging directory: ",out)
    on.exit(unlink(out,recursive=TRUE),add=TRUE)
  } else out <- fig_new_dir(base,id)
  oldopt <- options(FIG_ACTIVE_RUN_DIR=out); on.exit(options(oldopt),add=TRUE)
  pd <- file.path(out,"panels"); dir.create(pd)
  label <- if (startsWith(id,"figureS")) paste0("Supplementary Figure ",sub("^figureS","",id)) else paste0("Figure ",sub("^figure","",id))
  heading <- paste0(label,". ",title); writeLines(heading,file.path(out,"title.txt"))
  status <- data.frame(panel=keys,status="waiting",source="revision code",message="",stringsAsFactors=FALSE)
  gs <- list()
  for (i in seq_along(keys)) {
    key <- keys[i]; b <- fig_panel_box(L$cells[key,],L)
    w <- diff(b[c(1,3)])/72; h <- diff(b[c(2,4)])/72
    result <- tryCatch({
      override <- if (allow_override) fig_override(id,key) else character()
      if (length(override)) status$source[i] <- override
      make <- function() {
        grDevices::pdf(NULL,width=w,height=h); on.exit(grDevices::dev.off())
        fig_text_context({
          p <- if (length(override)) art(override) else panels[[i]]()
          g <- fig_grob(p)
          attr(g,"mouse_deg_tiles") <- attr(p,"mouse_deg_tiles",exact=TRUE)
          g
        })
      }
      g <- make()
      px <- attr(g,"pixel_dimensions")
      if (length(px)==2L && max(px/c(w,h)) < 300) stop("Raster override is below 300 effective ppi at placed size; supply a higher-resolution original.")
      nm <- paste0(id,"_",key); tiles <- attr(g,"mouse_deg_tiles",exact=TRUE)
      if (!is.null(tiles)) fig_deg_key(tiles,file.path(pd,nm))
      fig_save_pair(pd,nm,w,h,function() fig_draw_panel(g)); gs[[key]] <- g
      TRUE
    },error=function(e) conditionMessage(e))
    if (isTRUE(result)) {status$status[i] <- "ready"} else {
      status$status[i] <- "blocked"; status$message[i] <- result
      message(id," ",key,": ",result)
    }
    utils::write.table(status,file.path(out,"status.tsv"),sep="\t",row.names=FALSE,quote=TRUE)
  }
  if (any(status$status!="ready")) {
    if (fixed) stop("INCOMPLETE: no files published for ",id,". ",
      paste(paste0(status$panel[status$status!="ready"],": ",status$message[status$status!="ready"]),collapse="; "),call.=FALSE)
    message("INCOMPLETE: available panels saved in ",pd,". See status.tsv. No submission figure created.")
    return(invisible(FALSE))
  }
  border <- L$frame; pad <- 5; fw <- border[3]-border[1]
  title_size <- L$title_size*fig_header_scale()
  header <- fig_heading_plan(id,heading,fw,title_size); heading_lines <- header$lines
  W <- header$width+2*pad; gutter <- (header$width-fw)/2
  head_h <- length(heading_lines)*(title_size*1.30)+8
  H <- head_h+(border[4]-border[2])+2*pad
  x <- function(z) (z-border[1]+pad+gutter)/W
  y <- function(z) 1-(z-border[2]+pad+head_h)/H
  draw <- function() {
    # Device font metrics can differ slightly between Cairo and ragg.
    actual_title_size <- title_size*min(1,header$width/max(1,fig_title_width(heading_lines,title_size)))
    grid::grid.text(paste(heading_lines,collapse="\n"),x=pad/W,y=1-pad/H,just=c("left","top"),
      gp=grid::gpar(fontfamily="serif",fontface=2,fontsize=actual_title_size,lineheight=1.05))
    grid::grid.rect(x=x(border[1]),y=y(border[2]),width=fw/W,height=(border[4]-border[2])/H,
      just=c("left","top"),gp=grid::gpar(fill=NA,col="#0C445E",lwd=1.75))
    for (key in keys) {
      box <- L$cells[key,]; b <- fig_panel_box(box,L)
      if (L$tags) grid::grid.text(key,x=x(box[1]),y=y(box[2]),just=c("left","top"),
        gp=grid::gpar(fontfamily="sans",fontface=2,fontsize=L$tag_size*fig_header_scale()))
      grid::pushViewport(grid::viewport(x=x(b[1]),y=y(b[2]),width=(b[3]-b[1])/W,height=(b[4]-b[2])/H,
          just=c("left","top"),clip="on"))
      fig_draw_panel(gs[[key]]); grid::popViewport()
    }
  }
  fig_save_pair(out,id,W/72,H/72,draw)
  if (fixed) fig_publish_fixed(out,dest,id,keys)
  message("COMPLETE: ",file.path(if (fixed) dest else out,paste0(id,".tiff")))
  invisible(TRUE)
}
# ---- End common ----
# ---- f1_helpers ----
# Plotting support for Figures 1, S1 and S2; use existing published-COBRA embeddings.
library(ggplot2)
fig1_cache <- new.env(parent=emptyenv())
fig1_object <- function(stage=c("final","all")) {
  stage <- match.arg(stage)
  if (!exists(stage, envir=fig1_cache, inherits=FALSE)) {
    filename <- if (stage=="final") "schizo_merge_afbc.rds" else "schizo_merge_afbc_all.rds"
    candidates <- fig_checkpoint_paths(file.path("04_batchcorrection",filename))
    paths <- candidates[file.exists(candidates)]
    if (!length(paths)) stop("Required revised Seurat checkpoint: ",filename,". Set FIG_DATA_ROOT to the parent of 04_batchcorrection/.")
    if (!requireNamespace("Seurat", quietly=TRUE)) stop("Seurat is required for Seurat checkpoints.")
    assign(stage, readRDS(paths[1]), envir=fig1_cache)
  }
  get(stage, envir=fig1_cache, inherits=FALSE)
}
fig1_col <- c(MG="#F8766D", EC="#D89000", VSMC="#A3A500", PC="#39B600", NR="#00BA7C",
              CPC="#00BFC4", ASC="#00B0F6", ARP="#9590FF", MAC="#E76BF3",
              Doublets="#777777", Unknown="#BFBFBF")
fig1_labels <- c(MG="Microglia (MG)",EC="Endothelial cells (EC)",VSMC="Vascular smooth muscle cells (VSMC)",
                 PC="Pericytes (PC)",NR="Neurons (NR)",CPC="Choroid plexus epithelial cells (CPC)",
                 ASC="Astrocytes (ASC)",ARP="ARP",MAC="Macrophages (MAC)")
fig1_levels <- function(x) {
  x <- unique(as.character(x))
  if (anyNA(x) || any(!nzchar(x)) || length(setdiff(x,names(fig1_col))))
    stop("Unexpected or missing cell-type label: ", paste(setdiff(x,names(fig1_col)),collapse=", "),
         ". Verify the annotation and update the named palette.")
  intersect(names(fig1_col),x)
}
fig1_meta <- function(o) {
  d <- o[[]]
  if (!all(c("ind","pheno","celltype") %in% names(d))) stop("Missing ind, pheno or celltype metadata.")
  d <- d[,c("ind","pheno","celltype"),drop=FALSE]
  if (anyNA(d) || any(!nzchar(as.character(d$ind))) || !setequal(as.character(d$pheno), c("Clozapine","Control")))
    stop("Check individual IDs, condition labels and cell-type annotations.")
  if (any(rowSums(table(d$ind,d$pheno)>0) != 1)) {
    d$ind <- droplevels(factor(d$ind))
    if (any(rowSums(table(d$ind,d$pheno)>0) != 1)) stop("Each individual must map to one condition.")
  }
  d$pheno <- factor(d$pheno,c("Clozapine","Control"))
  d$celltype <- factor(d$celltype,fig1_levels(d$celltype))
  d
}
fig1_xy <- function(o) {
  u <- Seurat::Embeddings(o, "umap")
  if (ncol(u)<2L || !setequal(rownames(u),colnames(o))) stop("UMAP is absent or not aligned to cells.")
  u <- u[colnames(o),1:2,drop=FALSE]
  if (any(!is.finite(u))) stop("Non-finite UMAP coordinates.")
  data.frame(cell=rownames(u),x=u[,1],y=u[,2],row.names=NULL)
}
fig1_umap <- function(d,pal,labels=TRUE,legend=FALSE,segment_colour="black",label_size=2.4) {
  if (anyNA(d$group) || !all(unique(as.character(d$group)) %in% names(pal))) stop("UMAP group and palette mismatch.")
  # Reproducible drawing order avoids systematically covering the first batch.
  set.seed(11); d <- d[sample.int(nrow(d)),,drop=FALSE]
  p <- ggplot(d,aes(x,y,colour=group)) + geom_point(size=0.12,stroke=0) + coord_equal() +
    scale_colour_manual(values=pal) + labs(x="UMAP 1",y="UMAP 2",colour=NULL) + theme_classic(base_size=8) +
    theme(axis.text=element_blank(),axis.ticks=element_blank(),axis.line=element_line(linewidth=.28),
          legend.position=if (legend) "right" else "none",legend.key.size=grid::unit(2.6,"mm"),legend.text=element_text(size=6),
          axis.title=element_text(size=7),plot.margin=margin(3,3,3,3)) +
    guides(colour=guide_legend(override.aes=list(size=2)))
  if (labels) {
    centers <- aggregate(cbind(x,y)~group,d,median)
    p <- p + ggrepel::geom_text_repel(data=centers,aes(label=group),colour="black",size=label_size,
      min.segment.length=0,segment.size=.2,segment.colour=segment_colour,max.overlaps=Inf,box.padding=.2,seed=11)
  }
  p
}
fig1_annot <- function(o) {
  # The upstream all-cells checkpoint is written BEFORE manual relabelling. Reapply
  # the exact ordered assignments in 04_merge/merge.R, not the old metadata field.
  d <- o[[]][colnames(o),,drop=FALSE]
  if (!all(c("COBRA_snn_res.0.5","COBRA_snn_res.0.8") %in% names(d))) stop("Both revised COBRA cluster resolutions are required.")
  a <- as.character(d[["COBRA_snn_res.0.5"]]); b <- as.character(d[["COBRA_snn_res.0.8"]])
  lab <- rep(NA_character_,length(a))
  labs <- list(MG=c(1,2,3,6,14),EC=c(0,4,5,9,17),PC=7,VSMC=8,NR=12,ASC=13)
  for (nm in names(labs)) lab[a %in% labs[[nm]]] <- nm
  lab[b %in% 22] <- "NR"
  labs <- list(CPC=10,ARP=19,MAC=16,Doublets=c(11,15,18),Unknown=18)
  for (nm in names(labs)) lab[a %in% labs[[nm]]] <- nm
  factor(lab,fig1_levels(lab))
}
fig1_pct <- function(d) {
  u <- as.data.frame(100*prop.table(table(d$celltype,d$pheno),2),stringsAsFactors=FALSE)
  names(u) <- c("celltype","pheno","pct")
  u$celltype <- factor(u$celltype,levels(d$celltype))
  u
}
fig1_pair <- function(a,b) cowplot::plot_grid(a,b,nrow=1,align="hv",axis="tb")
fig1_batch_pair <- function(before,after) {
  read_xy <- function(path) {
    if (!file.exists(path)) stop("Supply revised batch-comparison UMAP coordinates (cell, x, y, batch): ",path)
    read.delim(path,check.names=FALSE,stringsAsFactors=FALSE,colClasses=c(cell="character",batch="character"))
  }
  if (is.character(before)) before <- read_xy(before)
  if (is.character(after)) after <- read_xy(after)
  for (v in list(before,after)) {
    if (!all(c("cell","x","y","batch") %in% names(v)) || anyNA(v[,c("cell","x","y","batch")]) ||
        anyDuplicated(v$cell) || !is.numeric(v$x) || !is.numeric(v$y) ||
        any(!is.finite(v$x)) || any(!is.finite(v$y))) stop("Invalid paired embedding; require unique cell IDs and finite x/y.")
  }
  if (!setequal(before$cell,after$cell)) stop("Before and after embeddings must contain the same cell IDs.")
  after <- after[match(before$cell,after$cell),,drop=FALSE]
  if (all(before$x==after$x) && all(before$y==after$y))
    stop("Before/after coordinates are exactly identical for every cell. Verify the two input files/reduction names.")
  if (!identical(as.character(before$batch),as.character(after$batch))) stop("Batch differs for matching cells.")
  keys <- sort(unique(as.character(before$batch)))
  if (length(keys)!=2L) stop("Expected the study's two sequencing batches.")
  pal <- setNames(c("#F8766D","#00BFC4"),keys)
  draw <- function(z,title) {
    z$group <- factor(z$batch,keys)
    fig1_umap(z,pal,FALSE,TRUE) + ggtitle(title) + theme(plot.title=element_text(hjust=.5,size=8))
  }
  fig1_pair(draw(before,"Before correction"),draw(after,"After correction"))
}
# ---- End f1_helpers ----
# ---- s2_animal ----
# Per-animal summaries of the cells retained in the final annotated checkpoint.
s2_metrics <- c("nCount_RNA","nFeature_RNA","percent.mt")
s2_treatment_col <- c(Clozapine="#B45568",Control="#437AA3")
s2_population <- function(d) {
  if (!nrow(d) || anyNA(d[,c("ind","pheno","celltype")]) || anyDuplicated(rownames(d)) ||
      any(!nzchar(trimws(as.character(d$ind)))) || any(as.character(d$celltype) %in% c("Doublets","Unknown")))
    stop("Expected retained, annotated cells with valid animal IDs; supply the final checkpoint.")
  ids <- unique(data.frame(ind=as.character(d$ind),pheno=as.character(d$pheno),stringsAsFactors=FALSE))
  if (anyDuplicated(ids$ind) || !setequal(ids$pheno,names(s2_treatment_col))) stop("Each animal must have exactly one study group.")
  number <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$","\\1",ids$ind,perl=TRUE)))
  ids <- ids[order(match(ids$pheno,names(s2_treatment_col)),number,ids$ind,na.last=TRUE),,drop=FALSE]
  d$ind <- factor(as.character(d$ind),levels=ids$ind)
  d$celltype <- droplevels(d$celltype)
  counts <- table(ind=d$ind,celltype=d$celltype); ids$n_cells <- as.integer(rowSums(counts))
  if (sum(ids$n_cells)!=nrow(d) || any(ids$n_cells<=0)) stop("Cell counts do not reconcile with the analysis population.")
  ids$ind <- factor(ids$ind,levels=ids$ind)
  freq <- as.data.frame(counts,stringsAsFactors=FALSE); names(freq)[3] <- "n_cells"
  freq$ind <- factor(freq$ind,levels=levels(d$ind)); freq$celltype <- factor(freq$celltype,levels=levels(d$celltype))
  i <- match(freq$ind,ids$ind); freq$pheno <- ids$pheno[i]; freq$n_total <- ids$n_cells[i]
  freq$pct <- 100*freq$n_cells/freq$n_total
  stopifnot(all(abs(tapply(freq$pct,freq$ind,sum)-100)<1e-8))
  list(cells=d,animals=ids,composition=freq[order(freq$ind,freq$celltype),c("ind","pheno","celltype","n_cells","n_total","pct")])
}
s2_valid_qc <- function(v,k) {
  if(k=="percent.mt") is.finite(v) & v>=0 & v<=100 else is.finite(v) & v>0 & v==floor(v)
}
s2_qc_values <- function(meta, cells, get_counts) {
  if (!length(cells) || anyNA(cells) || anyDuplicated(cells) || anyDuplicated(rownames(meta)) || !setequal(cells,rownames(meta)))
    stop("Cell names do not match the final Seurat metadata.")
  meta <- meta[cells,,drop=FALSE]
  qc <- as.data.frame(setNames(lapply(s2_metrics,function(k) {
    v <- meta[[k]]
    if (is.null(v)) return(rep(NA_real_,length(cells)))
    if (is.numeric(v)) as.numeric(v) else suppressWarnings(as.numeric(as.character(v)))
  }),s2_metrics),row.names=cells)
  missing <- setNames(lapply(s2_metrics,function(k) !s2_valid_qc(qc[[k]],k)),s2_metrics)
  need <- which(Reduce(`|`,missing))
  if (length(need)) {
    counts <- get_counts()
    if (is.null(dim(counts)) || !nrow(counts) || is.null(rownames(counts)) || anyDuplicated(colnames(counts)) ||
        !setequal(colnames(counts),cells)) stop("The complete raw RNA count matrix must match the retained cell barcodes.")
    mt <- grep("^mt-",rownames(counts),ignore.case=TRUE)
    if (any(missing$percent.mt) && !length(mt)) stop("Missing percent.mt and no mitochondrial symbols (^mt-) in raw RNA counts.")
    # The merged RNA assay may contain only features shared by the two batches.
    message("QC fallback: using raw RNA counts for missing/invalid values only (",
      paste(paste0(names(missing),"=",vapply(missing,sum,numeric(1))),collapse=", "),
      "). Derived values describe features retained in this checkpoint.")
    for (ii in split(need,ceiling(seq_along(need)/256))) {
      cm <- counts[,match(cells[ii],colnames(counts)),drop=FALSE]
      values <- if (inherits(cm,"sparseMatrix")) cm@x else as.vector(cm)
      if (any(!is.finite(values)) || any(values<0) || any(values!=floor(values))) stop("RNA counts must be raw, nonnegative integers.")
      colsums <- if (inherits(cm,"Matrix")) Matrix::colSums else base::colSums
      n <- as.numeric(colsums(cm))
      for (k in s2_metrics) {
        use <- missing[[k]][ii]
        if (!any(use)) next
        v <- switch(k,nCount_RNA=n,nFeature_RNA=as.numeric(colsums(cm>0)),
                    percent.mt=100*as.numeric(colsums(cm[mt,,drop=FALSE]))/n)
        if (!all(s2_valid_qc(v[use],k))) stop("Cannot recover valid ",k," for every retained cell.")
        qc[[k]][ii[use]] <- v[use]
      }
    }
  }
  list(values=qc,derived=missing)
}
s2_qc_summary <- function(pop, qc) {
  out <- pop$animals; groups <- split(seq_len(nrow(pop$cells)),pop$cells$ind)
  stopifnot(identical(rownames(pop$cells),rownames(qc$values)),identical(names(groups),as.character(out$ind)))
  for (k in s2_metrics) {
    Q <- t(vapply(groups,function(ii) unname(quantile(qc$values[[k]][ii],c(.25,.5,.75),type=7)),numeric(3)))
    out[[paste0(k,"_q1")]] <- Q[,1]; out[[paste0(k,"_median")]] <- Q[,2]; out[[paste0(k,"_q3")]] <- Q[,3]
    out[[paste0(k,"_n_from_RNA_counts")]] <- vapply(groups,function(ii) sum(qc$derived[[k]][ii]),integer(1))
  }
  out
}
s2_get_population <- function() {
  if (!exists("s2_pop",envir=fig1_cache,inherits=FALSE))
    assign("s2_pop",s2_population(fig1_meta(fig1_object())),envir=fig1_cache)
  get("s2_pop",envir=fig1_cache,inherits=FALSE)
}
s2_write <- function(x, name) {
  dest <- getOption("FIG_ACTIVE_RUN_DIR")
  if (!length(dest) || !dir.exists(dest)) stop("No active Figure S2 output directory.")
  utils::write.csv(x,file.path(dest,name),row.names=FALSE)
}
s2_counts_plot <- function() {
  d <- s2_get_population()$animals
  ggplot(d,aes(ind,n_cells,fill=pheno))+geom_col(width=.78)+
    geom_text(aes(label=n_cells),vjust=-.35,size=2.2)+
    scale_fill_manual(values=s2_treatment_col)+scale_y_continuous(expand=expansion(mult=c(0,.16)))+
    labs(x=NULL,y="Retained cells",fill=NULL)+theme_classic(base_size=8)+
    theme(axis.text.x=element_text(angle=55,hjust=1,size=6),legend.position="top",legend.key.height=grid::unit(2.6,"mm"))
}
s2_qc_plot <- function() {
  pop <- s2_get_population(); obj <- fig1_object()
  qc <- s2_qc_values(obj[[]],rownames(pop$cells),function() Seurat::GetAssayData(obj,assay="RNA",slot="counts"))
  s2_write(s2_qc_summary(pop,qc),"per_animal_qc.csv")
  d <- do.call(rbind,lapply(s2_metrics,function(k) data.frame(ind=pop$cells$ind,pheno=pop$cells$pheno,metric=k,value=qc$values[[k]])))
  d$metric <- factor(d$metric,levels=s2_metrics,labels=c("RNA UMIs per cell","Detected genes per cell","Mitochondrial UMIs (%)"))
  ggplot(d,aes(ind,value,fill=pheno))+geom_boxplot(width=.68,linewidth=.23,outlier.shape=NA)+
    facet_wrap(~metric,ncol=1,scales="free_y")+scale_fill_manual(values=s2_treatment_col)+
    labs(x="Individual",y=NULL,fill=NULL)+theme_classic(base_size=8)+
    theme(axis.text.x=element_text(angle=55,hjust=1,size=6),strip.background=element_blank(),
      strip.text=element_text(size=7,hjust=0,face="bold"),legend.position="none",panel.spacing.y=grid::unit(1.6,"mm"))
}
s2_smoke <- function() {
  m <- data.frame(ind=c("Ctrl3","Cloz10","Cloz2","Cloz2"),pheno=c("Control",rep("Clozapine",3)),
    celltype=factor(c("EC","EC","MG","MG")),nCount_RNA=c(4,8,4,NA),nFeature_RNA=c(1,2,2,2),percent.mt=c(NA,25,0,50),row.names=LETTERS[1:4])
  pop <- s2_population(m); R <- matrix(c(1,3,2,6,0,4,3,3),2,dimnames=list(c("mt-Test","X"),LETTERS[1:4]))
  q <- s2_qc_values(m[4:1,],rownames(m),function() R[,c(3,1,4,2)])
  s <- s2_qc_summary(pop,q); z <- pop$composition
  stopifnot(identical(as.character(s$ind),c("Cloz2","Cloz10","Ctrl3")),identical(s$n_cells,c(2L,1L,1L)),
    s$nCount_RNA_median[1]==5, s$percent.mt_median[3]==25, s$nCount_RNA_n_from_RNA_counts[1]==1,
    all(tapply(z$pct,z$ind,sum)==100),any(z$n_cells==0),identical(q$values$nFeature_RNA,c(1,2,2,2)))
  invisible(TRUE)
}
# ---- End s2_animal ----

# Use the same named treatment colors as Figures 4B and 6A; cell-type colors are independent.
s2_treatment_col <- c(Clozapine="#F8766D",Control="#00BFC4")
# Full-width counts and QC first; then the original proportions plot and table side by side.
fig_layouts$figureS2 <- fig_boxes(c(34,63,608,729),
  c(47,75,599,211, 47,221,599,520, 47,530,395,718, 404,530,599,718),tag_size=16)

# Publish a verified, complete S2 run to its existing directory, preserving unrelated files.
if ("--overwrite" %in% commandArgs(trailingOnly=TRUE)) {
  fig_fixed_output <- function(id) identical(id,"figureS2")
  fig_publish_fixed <- function(stage,dest,id,keys) {
    stopifnot(identical(id,"figureS2"),identical(keys,LETTERS[1:4]))
    rel <- c("title.txt","status.tsv","per_animal_qc.csv","per_animal_celltype_proportions.csv",
             paste0(id,c(".pdf",".tiff")),file.path("panels",as.vector(outer(paste0(id,"_",keys),c(".pdf",".tiff"),paste0))))
    fresh <- list.files(stage,recursive=TRUE)
    if (!setequal(rel,fresh) || any(file.info(file.path(stage,rel))$size<=0)) stop("Incomplete S2 output; prior files were not changed.")
    linked <- function(p) {x <- Sys.readlink(p); !is.na(x) & nzchar(x)}
    lock <- paste0(dest,".publish-lock")
    if (!dir.create(lock,showWarnings=FALSE)) stop("Cannot acquire S2 output lock: ",lock)
    on.exit(unlink(lock,recursive=TRUE),add=TRUE)
    if (any(linked(c(dest,file.path(dest,"panels"))))) stop("Refusing to overwrite through a symlink: ",dest)
    if (!dir.exists(dest)) {
      if (!file.rename(stage,dest)) stop("Could not install: ",dest)
      return(invisible(TRUE))
    }
    pd <- file.path(dest,"panels")
    if (!dir.exists(pd) && !dir.create(pd)) stop("Cannot create: ",pd)
    target <- file.path(dest,rel)
    if (any(dir.exists(target) | linked(target))) stop("Invalid S2 output target (directory or symlink).")
    backup <- tempfile(".s2-backup-",tmpdir=dirname(dest))
    if (!dir.create(backup)) stop("Cannot stage prior S2 outputs.")
    saved <- moved <- integer(); done <- FALSE
    on.exit({
      ok <- TRUE
      if (!done) {
        if (length(moved)) ok <- unlink(target[moved])==0L
        for (i in rev(saved)) if (!file.rename(file.path(backup,i),target[i])) ok <- FALSE
      }
      if (ok) unlink(backup,recursive=TRUE) else warning("Restore incomplete; original files retained at ",backup)
    },add=TRUE,after=FALSE)
    for (i in which(file.exists(target))) {
      if (!file.rename(target[i],file.path(backup,i))) stop("Cannot back up: ",target[i])
      saved <- c(saved,i)
    }
    for (i in seq_along(rel)) {
      if (!file.rename(file.path(stage,rel[i]),target[i])) stop("Cannot publish: ",target[i])
      moved <- c(moved,i)
    }
    done <- TRUE
  }
}

complete <- render_figure("figureS2","Retained cell counts, RNA quality and cell type proportions by animal",list(
  A=s2_counts_plot,
  B=s2_qc_plot,
  C=function() {
    tab <- s2_get_population()$composition
    s2_write(tab,"per_animal_celltype_proportions.csv")
    tab$label <- ifelse(tab$pct>5,sprintf("%.1f",tab$pct),"")
    ggplot(tab,aes(ind,pct,fill=celltype,group=celltype)) + geom_col(width=.92) +
      geom_text(aes(label=label),position=position_stack(vjust=.5),size=1.75) +
      scale_fill_manual(values=fig1_col) + scale_y_continuous(breaks=seq(0,100,25),expand=c(0,0)) +
      labs(x="Individual",y="Frequency (%)",fill="Cell type") + theme_classic(base_size=8) +
      theme(axis.text.x=element_text(angle=55,hjust=1,size=5.5),legend.title=element_text(size=6.5),
            legend.text=element_text(size=6),legend.key.size=grid::unit(2.6,"mm"),legend.spacing.y=grid::unit(0,"mm"))
  },
  D=function() {
    d <- fig1_meta(fig1_object()); pct <- 100*prop.table(table(d$celltype,d$pheno),2)
    path <- "results/frequency/celltype_pvaltable.txt"
    if (file.exists(path)) {
      test <- read.delim(path,check.names=FALSE,stringsAsFactors=FALSE)
    } else {
      # Match 05_celltypefrequency: robust regression of proportions per animal;
      # weight animals equally and use the two-sided t reference (16 animals -> df 14).
      freq <- prop.table(table(droplevels(factor(d$ind)),d$celltype),1)
      treatment <- as.integer(d$pheno[match(rownames(freq),as.character(d$ind))]=="Clozapine")
      calc_p <- function(y) {
        if (length(y)<=2L || !all(c(0,1) %in% treatment)) stop("Both groups and residual degrees of freedom are required.")
        if (length(unique(y))<2L) return(NA_real_)
        fit <- MASS::rlm(y ~ treatment)
        if (!isTRUE(fit$converged)) stop("Frequency model did not converge; verify the upstream celltype_pvaltable.txt.")
        tt <- summary(fit)$coefficients["treatment","t value"]
        if (!is.finite(tt)) return(NA_real_)
        2*stats::pt(-abs(tt),df=length(y)-2L)
      }
      test <- data.frame(cluster=colnames(freq),pval=vapply(seq_len(ncol(freq)),
                         function(j) calc_p(freq[,j]),numeric(1)))
    }
    if (!all(c("cluster","pval") %in% names(test)) || anyDuplicated(test$cluster) || !all(rownames(pct) %in% test$cluster))
      stop("Check the revised cell-type identifiers in ",path)
    pv <- test$pval[match(rownames(pct),test$cluster)]
    if (!is.numeric(pv) || any(pv<0 | pv>1,na.rm=TRUE)) stop("Invalid P-values in ",path)
    s <- data.frame("Cell type"=rownames(pct), Clozapine=sprintf("%.1f%%",pct[,"Clozapine"]),
                    Control=sprintf("%.1f%%",pct[,"Control"]),"P-value"=ifelse(is.na(pv),"NA",format.pval(pv,digits=3,eps=.001)),check.names=FALSE)
    # Relative coordinates let the table fill the allocated panel without cropping.
    n <- nrow(s); z <- data.frame(x=rep(seq_len(ncol(s)),times=n+1),
      y=rep(rev(seq_len(n+1)),each=ncol(s)),txt=as.vector(t(rbind(names(s),as.matrix(s)))))
    ggplot(z,aes(x,y)) + geom_hline(yintercept=seq(.5,n+1.5,1),linewidth=.25) +
      geom_text(aes(label=txt,fontface=ifelse(y==n+1,"bold","plain")),size=2.05) +
      scale_x_continuous(limits=c(.5,4.5),expand=c(0,0)) + scale_y_continuous(limits=c(.38,n+1.62),expand=c(0,0)) + theme_void()
  }
),allow_override=FALSE)
if (!isTRUE(complete)) stop("Figure S2 is incomplete; see status.tsv for the affected panels.",call.=FALSE)
