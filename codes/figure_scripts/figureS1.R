# Standalone figure script. From codes/: Rscript figure_scripts/figureS1.R
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figureS1.R"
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
  audit <- switch(id,figure2="figure2_B",figureS4=c("figureS4_A","figureS4_B"),character())
  if (length(audit)) rel <- c(rel,file.path("panels",as.vector(outer(audit,c("_tiles.tsv","_all_genes.pdf"),paste0))))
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
# ---- s1_umap ----
# File readers for paired supplementary UMAPs. Never calculate or concatenate embeddings.
s1_cache <- new.env(parent=emptyenv())

s1_path <- function(stage, mg=FALSE) {
  key <- if (stage=="before") "PRE" else "POST"
  option <- paste0("S1_", if (mg) "MG_" else "", key, "_FILE")
  path <- Sys.getenv(option)
  if (nzchar(path)) return(need(path))
  inputs <- Sys.getenv("FIG_INPUT","figure_inputs")
  stem <- file.path(inputs,paste0(if (mg) "S1D_" else "S1C_",stage))
  files <- paste0(stem,c(".rds",".tsv",".csv")); files <- files[file.exists(files)]
  if (length(files)>1L) stop("Multiple coordinate files for ",stem,"; select one via ",option,".")
  if (length(files)) return(files)
  if (mg) return(NULL)
  name <- if (stage=="before") "schizo_merge_bfbc.rds" else "schizo_merge_afbc_all.rds"
  files <- fig_checkpoint_paths(file.path("04_batchcorrection",name))
  files <- files[file.exists(files)]
  if (!length(files)) stop("No ",stage," UMAP file. Set ",option," to a saved joint UMAP table or Seurat RDS.")
  files[1L]
}

s1_table_xy <- function(v) {
  if (!is.data.frame(v) && !is.matrix(v)) stop("Expected a Seurat RDS, coordinate matrix, or data frame.")
  v <- as.data.frame(v,stringsAsFactors=FALSE,optional=TRUE)
  nc <- tolower(gsub("[^a-zA-Z0-9]","",names(v)))
  find <- function(nms) { i <- match(nms,nc,nomatch=0L); i <- i[i>0L]; if (length(i)) i[1] else NA_integer_ }
  cell <- find(c("cell","cellid","barcode","cellbarcode","rownames","rowname",""))
  cols <- c(find(c("umap1","x")),find(c("umap2","y")))
  if (anyNA(cols) && ncol(v)==2L && all(vapply(v,is.numeric,logical(1)))) cols <- 1:2
  if (anyNA(cols)) stop("Need UMAP_1, UMAP_2 or x, y coordinates.")
  ids <- if (!is.na(cell) && !cell %in% cols) as.character(v[[cell]]) else rownames(v)
  if (is.null(ids) || identical(ids,as.character(seq_len(nrow(v))))) stop("Coordinate files need cell barcodes, not sequential row numbers.")
  z <- data.frame(cell=ids,x=as.numeric(as.character(v[[cols[1]]])),y=as.numeric(as.character(v[[cols[2]]])),stringsAsFactors=FALSE)
  bc <- find("batch"); if (!is.na(bc)) z$batch <- as.character(v[[bc]])
  z
}

s1_read_xy <- function(path,stage,mg=FALSE) {
  reduction <- Sys.getenv(paste0("S1_",if (mg) "MG_" else "",if (stage=="before") "PRE" else "POST","_REDUCTION"),"umap")
  cache_key <- paste(normalizePath(path),reduction,sep="::")
  if (exists(cache_key,s1_cache,inherits=FALSE)) return(get(cache_key,s1_cache))
  ext <- tolower(tools::file_ext(path))
  if (ext=="rds") {
    if (stage=="after" && basename(path)=="schizo_merge_afbc_all.rds" && exists("all",fig1_cache,inherits=FALSE)) {
      usual <- fig_checkpoint_paths("04_batchcorrection/schizo_merge_afbc_all.rds")
      usual <- usual[file.exists(usual)]
      v <- if (length(usual) && identical(normalizePath(path),normalizePath(usual[1]))) fig1_object("all") else readRDS(path)
    } else v <- readRDS(path)
    if (inherits(v,"Seurat")) {
      if (!requireNamespace("Seurat",quietly=TRUE)) stop("Install Seurat to read ",path)
      if (!reduction %in% names(v@reductions)) {
        stop("No stored reduction '",reduction,"' in ",path,". ",
             if (stage=="before") "The archived merge script saved its before file before running a joint UMAP. " else "",
             "Set S1_",if (mg) "MG_" else "",if (stage=="before") "PRE" else "POST",
             "_FILE to your saved joint embedding, or select its reduction with the matching _REDUCTION variable.")
      }
      u <- Seurat::Embeddings(v,reduction)
      if (ncol(u)<2L) stop("Reduction has fewer than two dimensions: ",path)
      z <- s1_table_xy(u[,1:2,drop=FALSE])
      meta <- v[[]]
      if ("batch" %in% names(meta)) z$batch <- as.character(meta[z$cell,"batch"])
    } else z <- s1_table_xy(v)
  } else if (ext %in% c("tsv","txt","csv")) {
    z <- s1_table_xy(utils::read.table(path,header=TRUE,sep=if(ext=="csv") "," else "\t",check.names=FALSE,comment.char="",stringsAsFactors=FALSE,colClasses="character"))
  } else stop("Unsupported UMAP file type: ",path)
  if (!nrow(z) || anyNA(z$cell) || any(!nzchar(z$cell)) || anyDuplicated(z$cell) || any(!is.finite(z$x)) || any(!is.finite(z$y)))
    stop("Nonunique/empty cell IDs or invalid coordinates in ",path)
  message("Read ",stage," UMAP: ",path," (",nrow(z)," cells)")
  assign(cache_key,z,s1_cache); z
}

s1_annotation <- function() {
  if (!exists("annotation",s1_cache,inherits=FALSE)) {
    # Use revised assignments. The metadata field 'celltype' in the all-cells
    # checkpoint predates the revised manual annotation, so do not use it directly.
    o <- fig1_object("all"); meta <- o[[]][colnames(o),,drop=FALSE]
    ann <- data.frame(batch=as.character(meta$batch),celltype=fig1_annot(o),row.names=rownames(meta))
    assign("annotation",ann,s1_cache)
  }
  get("annotation",s1_cache)
}

s1_plot_umap <- function(population=c("all","MG")) {
  population <- match.arg(population); mg <- population=="MG"
  mg_paths <- if (mg) lapply(c("before","after"),s1_path,mg=TRUE) else list(NULL,NULL)
  dedicated <- vapply(mg_paths,length,integer(1))>0L
  if (any(dedicated) && !all(dedicated)) stop("Provide BOTH MG-specific UMAPs or neither; do not mix a global and MG-only fit.")
  if (!all(dedicated)) paths <- lapply(c("before","after"),s1_path) else paths <- mg_paths
  coords <- Map(function(path,stage) s1_read_xy(path,stage,all(dedicated)),paths,c("before","after"))
  if (mg) {
    ann <- s1_annotation(); ids <- rownames(ann)[ann$celltype=="MG"]
    if (!length(ids)) stop("No revised MG barcodes.")
    for (i in seq_along(coords)) {
      z <- coords[[i]]
      if (all(dedicated) && any(!z$cell %in% ids)) stop("MG-only file includes non-MG or unknown cells: ",paths[[i]])
      missing <- setdiff(ids,z$cell)
      if (length(missing)) stop("Missing ",length(missing)," revised MG barcodes in ",paths[[i]],"; verify the input cohort and b1_/b2_ IDs.")
      coords[[i]] <- z[match(ids,z$cell),,drop=FALSE]
    }
  }
  ann <- s1_annotation()
  expected <- if (mg) rownames(ann)[ann$celltype=="MG"] else rownames(ann)
  coords <- lapply(coords,function(z) {
    if (!setequal(z$cell,expected))
      stop("The paired UMAPs must cover the full ",if (mg) "MG" else "all-cell"," cohort in the revised checkpoint.")
    batch <- as.character(ann[z$cell,"batch"])
    if (anyNA(batch) || ("batch" %in% names(z) && !identical(as.character(z$batch),batch)))
      stop("UMAP batch labels disagree with the annotated checkpoint for matched barcodes.")
    z$batch <- batch
    z
  })
  if (mg) message("S1D: ",nrow(coords[[1]])," paired MG cells; ",if (all(dedicated)) "supplied MG-only maps." else "global UMAP coordinates restricted to MG.")
  fig1_batch_pair(coords[[1]],coords[[2]])
}
# ---- End s1_umap ----

# Use any supplied joint map as-is. Only reconstruct the known missing pre-COBRA UMAP.
s1_ensure_before <- function() {
  pre <- s1_path("before")
  if (nzchar(Sys.getenv("S1_PRE_FILE")) || nzchar(Sys.getenv("S1_PRE_REDUCTION")) ||
      basename(pre) != "schizo_merge_bfbc.rds") return(invisible(NULL))
  present <- tryCatch({ s1_read_xy(pre,"before"); TRUE }, error=function(e) {
    if (!startsWith(conditionMessage(e),paste0("No stored reduction 'umap' in ",pre,"."))) stop(e)
    FALSE
  })
  if (present) return(invisible(NULL))
  gc(verbose=FALSE)
  inputs <- Sys.getenv("FIG_INPUT","figure_inputs")
  if (nzchar(Sys.getenv("S1_POST_FILE")) || nzchar(Sys.getenv("S1_POST_REDUCTION")) ||
      any(file.exists(file.path(inputs,paste0("S1C_after",c(".rds",".csv",".tsv"))))))
    stop("A custom after map is in use. Set S1_PRE_FILE to its matching joint before map.",call.=FALSE)
  post <- s1_path("after")
  if (basename(post)!="schizo_merge_afbc_all.rds") stop("Expected the archived all-cell COBRA checkpoint.")
  suppressPackageStartupMessages(library(Seurat))
  message("No saved joint before UMAP. Reconstructing once from uncorrected RNA (both batches).")
  ref <- readRDS(post)
  if (!inherits(ref,"Seurat") || !all(c("umap","pca") %in% names(ref@reductions)) ||
      !identical(DefaultAssay(ref[["pca"]]),"COBRA")) stop("Expected the saved COBRA PCA and UMAP in ",post)
  ids <- rownames(Embeddings(ref,"umap")); features <- rownames(Loadings(ref[["pca"]]))
  pcs <- 13L; seed <- 42L
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) || !setequal(ids,colnames(ref)) ||
      !"batch" %in% names(ref[[]]) || length(features)<=pcs || anyDuplicated(features) ||
      ncol(Embeddings(ref,"pca"))<pcs) stop("Invalid corrected checkpoint: check cells, batch and PCA features.")
  batches <- setNames(as.character(ref[[]][ids,"batch"]),ids)
  if (anyNA(batches) || !setequal(unname(batches),c("batch1","batch2"))) stop("Expected batch1 and batch2.")
  rm(ref); gc(verbose=FALSE)

  obj <- readRDS(pre)
  if (!inherits(obj,"Seurat") || !"RNA" %in% names(obj@assays) || !"batch" %in% names(obj[[]]))
    stop("Expected the pre-correction RNA Seurat object with batch labels.")
  reductions <- grep("umap",names(obj@reductions),ignore.case=TRUE,value=TRUE)
  if (length(reductions)) stop("Other UMAP reduction(s) found: ",paste(reductions,collapse=", "),
                               ". Select with S1_PRE_REDUCTION only if it was fitted jointly before correction.")
  cells <- colnames(obj); batch <- as.character(obj[[]][cells,"batch"])
  if (anyDuplicated(cells) || !setequal(cells,ids) || !identical(batch,unname(batches[cells])))
    stop("Pre/post barcodes or matched batch labels differ; no UMAP was saved.")
  expr <- GetAssayData(obj,assay="RNA",slot="data")
  if (!identical(colnames(expr),cells) || !all(features %in% rownames(expr)))
    stop("The saved RNA data do not contain the matched cells and PCA features.")
  rm(expr)
  DefaultAssay(obj) <- "RNA"
  obj <- ScaleData(obj,assay="RNA",features=features,do.center=TRUE,do.scale=FALSE,verbose=FALSE)
  obj <- RunPCA(obj,assay="RNA",features=features,npcs=pcs,seed.use=seed,verbose=FALSE)
  used <- rownames(Loadings(obj[["pca"]]))
  if (!length(used) || !all(used %in% features) || ncol(Embeddings(obj,"pca"))<pcs) stop("Invalid RNA PCA.")
  obj <- RunUMAP(obj,reduction="pca",dims=seq_len(pcs),umap.method="uwot",metric="cosine",
                 n.neighbors=30L,min.dist=.3,seed.use=seed,verbose=FALSE)
  u <- Embeddings(obj,"umap")
  if (ncol(u)<2L || anyDuplicated(rownames(u)) || !setequal(rownames(u),cells) || any(!is.finite(u)))
    stop("Invalid reconstructed coordinates; no UMAP was saved.")
  u <- u[cells,1:2,drop=FALSE]
  tab <- data.frame(cell=cells,UMAP_1=u[,1],UMAP_2=u[,2],batch=batch,row.names=NULL)
  rm(obj); gc(verbose=FALSE)

  dir.create(inputs,recursive=TRUE,showWarnings=FALSE)
  coords <- file.path(inputs,"S1C_before.tsv"); note <- file.path(inputs,"S1C_before_reconstruction.txt")
  record <- c("New joint pre-COBRA UMAP for the revision; not historical coordinates.",
    paste("Uncorrected RNA data:",normalizePath(pre)),paste("PCA feature reference:",normalizePath(post)),
    "Both batches fitted together. Centered, not variance scaled; PCA=13; seed=42.",
    "UMAP=uwot, cosine, n.neighbors=30, min.dist=0.3; seed=42.",
    paste("Cells:",nrow(tab)),paste("Reference features:",length(features)),paste("RNA PCA features:",length(used)),
    "RNA PCA feature list:",used,"Session:",capture.output(sessionInfo()))
  tmp <- c(tempfile(tmpdir=inputs),tempfile(tmpdir=inputs))
  on.exit(unlink(tmp),add=TRUE)
  writeLines(record,tmp[1]); write.table(tab,tmp[2],sep="\t",quote=FALSE,row.names=FALSE)
  if (!file.link(tmp[1],note)) stop("Cannot publish reconstruction record; check existing file and permissions: ",note)
  if (!file.link(tmp[2],coords)) { unlink(note); stop("Cannot publish coordinates without overwriting: ",coords) }
  message("Saved reconstructed before UMAP: ",coords)
  invisible(coords)
}

# Direct rerender only. A batch run without --overwrite keeps its usual directory tracking.
if ("--overwrite" %in% commandArgs(trailingOnly=TRUE)) {
  if (!exists("fig_publish_fixed",mode="function") || !exists("fig_fixed_output",mode="function"))
    stop("--overwrite needs the current common.R and paths.R from the figure scripts.")
  previous_fixed <- fig_fixed_output
  fig_fixed_output <- function(id) identical(id,"figureS1") || previous_fixed(id)
}
s1_ensure_before()
gc(verbose=FALSE)

s1_ok <- render_figure("figureS1","Cell type annotation and batch correction",list(
  A=function() {
    o <- fig1_object("all"); d <- fig1_xy(o); d$group <- fig1_annot(o)
    ids <- o[[]][d$cell,"ind"]
    if (anyNA(ids)) stop("Missing ind in the all-cells checkpoint.")
    fig1_umap(d,fig1_col) + labs(caption=sprintf("%d samples, %s cells",length(unique(ids)),format(nrow(d),big.mark=","))) +
      theme(plot.caption=element_text(size=7,hjust=1))
  },
  B=function() {
    o <- fig1_object("all"); o$figure_celltype <- fig1_annot(o)
    markers <- c("Tmem119","Cldn5","Acta2","Kcnj8","Snap25","Ttr","Gja1","Ccdc153","Plac8","Cd44","Pf4","Cd209a","Npy","Cldn11")
    if (!all(markers %in% rownames(o[["COBRA"]]))) stop("Missing COBRA annotation markers: ",paste(setdiff(markers,rownames(o[["COBRA"]])),collapse=", "))
    p <- Seurat::DotPlot(o,features=rev(markers),assay="COBRA",group.by="figure_celltype",dot.scale=3) +
      coord_flip() + labs(x=NULL,y=NULL,size="Percent Expressed",colour="Scaled average\n(COBRA)") + theme_classic(base_size=7) +
      theme(axis.text.x=element_text(angle=55,hjust=1,vjust=1),axis.line=element_blank(),axis.ticks=element_blank(),
            axis.text=element_text(size=6),legend.title=element_text(size=6),legend.text=element_text(size=5),
            legend.key.size=grid::unit(3,"mm"),plot.margin=margin(1,2,1,1)) +
      guides(colour=guide_colourbar(barheight=grid::unit(12,"mm"),barwidth=grid::unit(2,"mm")))
    p
  },
  C=function() s1_plot_umap("all"),
  D=function() s1_plot_umap("MG")
), allow_override=FALSE)
if (identical(s1_ok,FALSE)) stop("Figure S1 is incomplete; see the panel messages above.",call.=FALSE)
