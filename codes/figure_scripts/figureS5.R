# Standalone figure script. From codes/: Rscript figure_scripts/figureS5.R
# From codes/: FIG_OUT=figures/renumbered R4 --vanilla --slave -f figure_scripts/figureS5.R
# Optional: FIG_EC_TILES=/absolute/path/to/figureS6_B_tiles.tsv (old *full* EC panel).
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figureS5.R"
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
# ---- ec_panels ----
# Endothelial panels; do not source the historical mixed-analysis scripts.
# All paths are relative to the project root unless overridden. DEG effect
# sizes are signed pseudobulk limma logFC (Clozapine minus Control), not MAST.
suppressPackageStartupMessages(library(ggplot2))
# ---- mouse_deg_heat ----
# Read the original mouse tests, before ortholog mapping. Never substitute subtype markers.
mouse_tests <- function(root, prefixes, groups) {
  stopifnot(length(prefixes)==length(groups),length(groups)>0L,!anyDuplicated(groups))
  do.call(rbind,lapply(seq_along(groups),function(i) {
    path <- need(file.path(root,paste0(prefixes[i],"_limma_all.csv")))
    z <- utils::read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
    required <- c("gene","logFC","adj.P.Val")
    if (!all(required %in% names(z)) || !nrow(z) || !is.numeric(z$logFC) || !is.numeric(z$adj.P.Val))
      stop("Missing/invalid mouse gene tests in ",path)
    z$gene <- trimws(as.character(z$gene))
    if (anyNA(z$gene) || any(!nzchar(z$gene)) || anyDuplicated(z$gene) ||
        any(z$adj.P.Val<0 | z$adj.P.Val>1,na.rm=TRUE)) stop("Invalid mouse symbols or FDR in ",path)
    hit <- is.finite(z$adj.P.Val) & z$adj.P.Val<.05 & is.finite(z$logFC) & z$logFC!=0
    if ("significant" %in% names(z)) {
      stored <- as.logical(z$significant)
      if (anyNA(stored) || any(stored!=hit)) stop("Saved DEG flags disagree with revision criteria in ",path)
    }
    if ("direction" %in% names(z) && any(hit)) {
      dir <- as.character(z$direction[hit])
      if (anyNA(dir) || any(dir!=ifelse(z$logFC[hit]>0,"Clozapine","Control"))) stop("Unexpected treatment direction in ",path)
    }
    data.frame(group=as.character(groups[i]),gene=z$gene,logFC=z$logFC,adj.P.Val=z$adj.P.Val,hit=hit,stringsAsFactors=FALSE)
  }))
}

# Rank within each group AND direction, not after taking a union across groups.
mouse_deg_ranks <- function(z, eligible) {
  rank <- rep(NA_integer_,nrow(z))
  ii <- which(eligible)
  if (length(ii)) {
    strata <- interaction(z$group[ii],ifelse(z$logFC[ii]>0,"up","down"),drop=TRUE)
    for (j in split(ii,strata)) {
      j <- j[order(z$adj.P.Val[j],-abs(z$logFC[j]),z$gene[j],method="radix")]
      rank[j] <- seq_along(j)
    }
  }
  rank
}

# Only 2B and 6D use the cap. Allocate room for every displayed gene label before
# rendering them, and enlarge their neighboring bottom-row panel by the same amount.
# A missing input is reported by the normal panel-level status mechanism.
mouse_fit_heat_row <- function(layout, key, probe) {
  b <- layout$cells[key,]
  read_n <- function() {
    grDevices::pdf(NULL,width=(b[3]-b[1])/72,height=(b[4]-b[2])/72)
    on.exit(grDevices::dev.off())
    length(unique(attr(probe(),"mouse_deg_tiles",exact=TRUE)$gene))
  }
  n <- tryCatch(read_n(),error=function(e) 0L)
  k <- fig_text_scale()
  tag_height <- if (layout$tags) layout$tag_size*fig_header_scale()+2 else 0
  needed <- if (n>0) ceiling((68 + 8.2*n)*k)+tag_height else 0
  extra <- max(0,needed-(b[4]-b[2]))
  if (extra>0) {
    row <- layout$cells[,4]==b[4]
    if (any(layout$cells[,4]>b[4])) stop("Can only resize a heatmap in the last figure row.")
    layout$cells[row,4] <- layout$cells[row,4]+extra
    layout$frame[4] <- layout$frame[4]+extra
  }
  layout
}

mouse_deg_heat <- function(z, groups, direction=c("both","up","down"), transpose=FALSE,
                           geneset=NULL, title=NULL, top_per_direction=NULL, nomination_blocks=FALSE) {
  direction <- match.arg(direction)
  if (nomination_blocks && (direction!="both" || is.null(top_per_direction) || transpose || !is.null(geneset)))
    stop("Nomination blocks require a capped, non-transposed, bidirectional heatmap.")
  if (!is.null(top_per_direction) && (length(top_per_direction)!=1L || !is.numeric(top_per_direction) ||
      !is.finite(top_per_direction) || top_per_direction<1 || top_per_direction!=floor(top_per_direction)))
    stop("top_per_direction must be NULL or a positive integer.")
  eligible <- z$hit & (direction=="both" | (direction=="up" & z$logFC>0) | (direction=="down" & z$logFC<0))
  if (!is.null(geneset)) eligible <- eligible & z$gene %in% geneset
  rank <- mouse_deg_ranks(z,eligible)
  selected <- !is.na(rank)
  if (!is.null(top_per_direction)) selected <- selected & rank<=top_per_direction
  hits <- z[selected,,drop=FALSE]
  if (nomination_blocks) {
    # First nominating group in column order owns the row: up before down, then within-direction rank.
    best <- hits[order(match(hits$group,groups),hits$logFC<0,rank[selected],method="radix"),,drop=FALSE]
    best <- best[!duplicated(best$gene),,drop=FALSE]
    genes <- best$gene
  } else {
    best <- hits[order(hits$adj.P.Val,-abs(hits$logFC),match(hits$group,groups),hits$gene,method="radix"),,drop=FALSE]
    best <- best[!duplicated(best$gene),,drop=FALSE]
    genes <- best$gene[order(-best$logFC,best$gene,method="radix")]
  }
  show <- groups[groups %in% hits$group]
  # All groups remain in the exported table, including groups omitted from the panel.
  tile <- expand.grid(group=groups,gene=genes,stringsAsFactors=FALSE)
  ix <- if(nrow(tile)) match(paste(tile$group,tile$gene,sep="\r"),paste(z$group,z$gene,sep="\r")) else integer()
  tile$gene_order <- match(tile$gene,genes); tile$group_order <- match(tile$group,groups)
  tile$group_shown <- tile$group %in% show; tile$tested_logFC <- z$logFC[ix]; tile$adj.P.Val <- z$adj.P.Val[ix]
  tile$significant <- z$hit[ix]; tile$rank_within_direction <- rank[ix]
  tile$direction <- ifelse(tile$tested_logFC>0,"up",ifelse(tile$tested_logFC<0,"down",NA_character_))
  tile$selected <- !is.na(ix) & selected[ix]
  # In Figure 2B the cap selects rows, not the significant effects shown in those rows.
  painted <- if (nomination_blocks) tile$significant %in% TRUE else tile$selected
  tile$plotted_logFC <- ifelse(painted,tile$tested_logFC,NA_real_)
  # Thin only gene labels when the physical figure cannot fit them. No rows are dropped.
  available <- tryCatch(grDevices::dev.size("in")[if(transpose) 1L else 2L],error=function(e) 4)
  slots <- max(1L,floor((available-.55)*72/(8*fig_text_scale())))
  full_labels <- !is.null(top_per_direction) && !transpose
  breaks <- if (!full_labels && length(genes)>slots) genes[unique(round(seq(1,length(genes),length.out=slots)))] else genes
  tile$axis_label <- tile$gene %in% breaks
  tile <- tile[,c("gene_order","gene","group_order","group","group_shown","tested_logFC","adj.P.Val","significant",
                  "direction","rank_within_direction","selected","plotted_logFC","axis_label")]
  if (nomination_blocks) {
    tile$first_nominating_group <- as.character(best$group[tile$gene_order])
    tile$first_nominating_direction <- ifelse(best$logFC[tile$gene_order]>0,"up","down")
    tile$colored <- painted
  }
  if (!length(genes)) {
    msg <- if(is.null(geneset)) "No significant mouse DEGs" else "No significant pathway DEGs"
    p <- ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,label=msg,size=2.3)+ggplot2::labs(title=title)+ggplot2::theme_void()
  } else {
    d <- tile[tile$group_shown,,drop=FALSE]
    d$group <- factor(d$group,levels=if(transpose) rev(show) else show)
    d$gene <- factor(d$gene,levels=if(transpose) genes else rev(genes))
    if (nomination_blocks) {
      block <- paste(d$first_nominating_group,d$first_nominating_direction)
      d$row_block <- factor(block,levels=unique(block[order(d$gene_order)]))
    }
    dense <- !full_labels && length(genes)>slots
    p <- if(transpose) ggplot2::ggplot(d,ggplot2::aes(gene,group,fill=plotted_logFC)) else ggplot2::ggplot(d,ggplot2::aes(group,gene,fill=plotted_logFC))
    p <- p+ggplot2::geom_tile(colour=if(dense) NA_character_ else "grey72",linewidth=.13)
    if (transpose) {
      p <- p+ggplot2::scale_x_discrete(breaks=breaks,expand=c(0,0))+ggplot2::scale_y_discrete(expand=c(0,0))
    } else {
      p <- p+ggplot2::scale_y_discrete(position="right",breaks=breaks,expand=c(0,0))+ggplot2::scale_x_discrete(expand=c(0,0))
    }
    m <- max(abs(d$plotted_logFC),na.rm=TRUE)
    fill <- switch(direction,
      up=ggplot2::scale_fill_gradient(low="white",high="#F01D2B",limits=c(0,m),na.value="white",name="log2 FC"),
      down=ggplot2::scale_fill_gradient(low="#3030DB",high="white",limits=c(-m,0),na.value="white",name="log2 FC"),
      both=ggplot2::scale_fill_gradient2(low="#3030DB",mid="white",high="#F01D2B",limits=c(-m,m),na.value="white",name="log2 FC"))
    p <- p+fill+ggplot2::labs(x=NULL,y=NULL,title=title)+ggplot2::theme_minimal(base_size=7)+
      ggplot2::theme(panel.grid=ggplot2::element_blank(),axis.text=ggplot2::element_text(size=6,colour="black"),
        axis.text.x=ggplot2::element_text(angle=90,vjust=.5,hjust=1),legend.position="bottom",legend.direction="horizontal",
        legend.text=ggplot2::element_text(size=6),legend.title=ggplot2::element_text(size=6),
        plot.title=ggplot2::element_text(size=7,face="bold"),plot.margin=ggplot2::margin(1,1,1,1,"mm"))+
      ggplot2::guides(fill=ggplot2::guide_colourbar(direction="horizontal",barwidth=grid::unit(12,"mm"),
        barheight=grid::unit(1.5,"mm"),title.position="top"))
    if (nomination_blocks)
      p <- p+ggplot2::facet_grid(row_block ~ .,scales="free_y",space="free_y",switch="y")+
        ggplot2::theme(strip.text.y.left=ggplot2::element_text(angle=0,size=6),strip.background=ggplot2::element_blank(),
          panel.spacing.y=grid::unit(.7,"mm"))
  }
  attr(p,"mouse_deg_tiles") <- tile
  p
}

# Optional in-memory regression test; no fitted data or output files are touched.
mouse_deg_smoke <- function() {
  grDevices::pdf(NULL,width=4,height=4); on.exit(grDevices::dev.off())
  z <- data.frame(group=c("MG","MG","EC","EC","PC"),gene=c("A","B","A","C","A"),
    logFC=c(1,-.5,-1,2,5),adj.P.Val=c(.02,.03,.01,.05,.5),stringsAsFactors=FALSE)
  z$hit <- z$adj.P.Val<.05
  get_tiles <- function(side,zdata=z) attr(mouse_deg_heat(zdata,c("MG","EC","PC"),side),"mouse_deg_tiles")
  both <- get_tiles("both"); up <- get_tiles("up"); down <- get_tiles("down")
  stopifnot(setequal(unique(both$gene),c("A","B")),nrow(both)==6L,sum(!is.na(both$plotted_logFC))==3L,
    !any(both$group_shown[both$group=="PC"]),both$tested_logFC[both$group=="PC" & both$gene=="A"]==5,
    both$plotted_logFC[both$group=="EC" & both$gene=="A"]== -1,
    identical(unique(up$gene),"A"),sum(!is.na(up$plotted_logFC))==1L,
    sum(!is.na(down$plotted_logFC))==2L,all(is.na(down$plotted_logFC[down$group=="PC"])))
  z$hit[] <- FALSE
  empty <- get_tiles("both",z)
  stopifnot(nrow(empty)==0L,identical(names(empty),names(up)))
  # G11 is a top-10 up gene in EC, but significant rank 11 in MG: leave its MG tile blank.
  # MG ranks have FDR ties; break ties by absolute effect, then mouse symbol.
  x <- data.frame(group=c(rep("MG",23),"EC"),gene=c(sprintf("G%02d",1:12),sprintf("D%02d",1:11),"G11"),
    logFC=c(2,rep(1,11),rep(-.5,11),3),adj.P.Val=.02,hit=TRUE,stringsAsFactors=FALSE)
  x$adj.P.Val[x$group=="MG" & x$gene=="G12"] <- .04
  top <- function(d) attr(mouse_deg_heat(d,c("MG","EC"),top_per_direction=10L),"mouse_deg_tiles")
  a <- top(x); b <- top(x[rev(seq_len(nrow(x))),])
  stopifnot(identical(a,b),sum(a$selected & a$group=="MG" & a$direction %in% "up")==10L,
    sum(a$selected & a$group=="MG" & a$direction %in% "down")==10L,
    sum(a$selected & a$group=="EC")==1L, a$rank_within_direction[a$group=="MG" & a$gene=="G11"]==11L,
    is.na(a$plotted_logFC[a$group=="MG" & a$gene=="G11"]),all(a$selected==!is.na(a$plotted_logFC)),all(a$axis_label),
    !any(a$gene %in% c("G12","D11")))
  # Figure 2B: MG rank 11 is visible once EC selects that gene; shared genes have only one row.
  f2plot <- function(d) mouse_deg_heat(d,c("MG","EC"),top_per_direction=10L,nomination_blocks=TRUE)
  f2 <- function(d) attr(f2plot(d),"mouse_deg_tiles")
  shared <- transform(x[x$group=="EC",],gene="G01",logFC=-1)
  y <- rbind(x,shared); t2 <- f2(y); low <- t2[t2$group=="MG" & t2$gene=="G11",]
  stopifnot(identical(t2,f2(y[rev(seq_len(nrow(y))),])), nrow(low)==1L,!low$selected,low$colored,
    low$plotted_logFC==1,low$first_nominating_group=="EC",low$first_nominating_direction=="up",
    identical(unique(t2$gene),c(sprintf("G%02d",1:10),sprintf("D%02d",1:10),"G11")),
    all(t2$first_nominating_group[t2$gene=="G01"]=="MG"),
    t2$plotted_logFC[t2$group=="EC" & t2$gene=="G01"]== -1,
    all(t2$colored==(t2$significant %in% TRUE)),all(t2$colored==!is.na(t2$plotted_logFC)))
  built <- ggplot2::ggplot_build(f2plot(y))
  stopifnot(identical(as.character(built$layout$layout$row_block),c("MG up","MG down","EC up")),
    nrow(built$data[[1L]])==nrow(t2),sum(built$data[[1L]]$fill!="white")==sum(t2$colored))
  if (exists("fig_text_scale",mode="function")) {
    L <- list(frame=c(0,0,400,208),cells=rbind(B=c(1,8,190,200),C=c(210,8,395,200)),tags=FALSE)
    fake <- function() structure(list(),mouse_deg_tiles=data.frame(gene=as.character(1:100)))
    tall <- mouse_fit_heat_row(L,"B",fake)
    stopifnot(tall$cells["B",4]>L$cells["B",4],tall$cells["B",4]==tall$cells["C",4],
      tall$frame[4]-tall$cells["B",4]==L$frame[4]-L$cells["B",4],
      identical(mouse_fit_heat_row(L,"B",function() stop("unavailable test input")),L))
  }
  invisible(TRUE)
}
# ---- End mouse_deg_heat ----
ec_ids <- c("4","0","5","9","17") # Revision display order in 09_subcelltypes/postdeg_sub.R
ec_dir <- "results/deg_pseudobulk/ec/limma_voom"
ec_cache <- new.env(parent=emptyenv())
ec_input <- function(key, default) {
  path <- Sys.getenv(key, default)
  if (!file.exists(path)) stop("Missing ", path, " (override with ", key, ").", call.=FALSE)
  path
}
ec_obj <- function(whole=FALSE) {
  key <- if (whole) "merged" else "ec"
  if (!exists(key, envir=ec_cache, inherits=FALSE)) {
    rel <- if(whole) "04_batchcorrection/schizo_merge_afbc.rds" else "05_subcelltype/schizo_merge_afbc_EC_add_pseudotime.rds"
    candidates <- fig_checkpoint_paths(rel)
    candidate <- candidates[which(file.exists(candidates))[1L]]
    p <- ec_input(if(whole) "FIG_MERGED_RDS" else "FIG_EC_RDS",if (is.na(candidate)) candidates[1L] else candidate)
    if (!requireNamespace("Seurat", quietly=TRUE)) stop("Install Seurat (revision: 4.4.0) to read the objects.")
    assign(key,readRDS(p),envir=ec_cache)
  }
  get(key,envir=ec_cache,inherits=FALSE)
}
ec_theme <- function(sz=7.5) theme_classic(base_size=sz,base_family="sans") +
  theme(plot.title=element_text(size=sz,hjust=0.5),legend.title=element_text(size=sz-1),
        axis.text=element_text(colour="black"),legend.key.height=grid::unit(3,"mm"),
        plot.margin=margin(1,2,1,2,unit="mm"))
ec_empty <- function(txt) ggplot()+annotate("text",x=0,y=0,label=txt,size=2.6)+theme_void()
ec_meta <- function() {
  d <- ec_obj()[[]]
  if (!all(c("COBRA_snn_res.0.5","pseudotime") %in% names(d))) stop("Revised EC RDS must include COBRA_snn_res.0.5 and pseudotime.")
  d$cluster <- as.character(d[["COBRA_snn_res.0.5"]])
  if (anyNA(d$cluster) || any(!d$cluster %in% ec_ids)) stop("EC cluster labels are inconsistent with the revision: expected 4, 0, 5, 9, 17.")
  d
}
ec_frequency <- function() {
  m <- ec_obj(TRUE)[[]]
  req <- c("ind","pheno","celltype","COBRA_snn_res.0.5")
  if (!all(req %in% names(m)) || anyNA(m[,req])) stop("Missing/NA denominator or grouping fields in merged Seurat metadata.")
  ind <- as.character(m$ind); group <- unique(data.frame(ind=ind,pheno=as.character(m$pheno),stringsAsFactors=FALSE))
  if (anyDuplicated(group$ind) || !all(group$pheno %in% c("Clozapine","Control"))) stop("Check individual IDs and phenotype assignments.")
  ec <- as.character(m$celltype)=="EC"; cl <- as.character(m[["COBRA_snn_res.0.5"]])
  if (!all(ec_ids %in% unique(cl[ec])) || any(!cl[ec] %in% ec_ids)) stop("Merged EC IDs differ from revised EC cluster IDs.")
  denom <- table(ind)
  cats <- c("EC",sort(ec_ids))
  freq <- do.call(rbind,lapply(cats,function(k) {
    keep <- if(k=="EC") ec else ec & cl==k
    n <- table(factor(ind[keep],levels=group$ind))
    data.frame(group,category=k,freq=as.numeric(n)/as.numeric(denom[group$ind]))
  }))
  freq$category <- factor(freq$category,levels=cats)
  freq$pheno <- factor(freq$pheno,levels=c("Clozapine","Control"))
  p <- ggplot(freq,aes(pheno,freq,fill=pheno))+geom_boxplot(width=.6,outlier.size=.6,linewidth=.25)+
    facet_wrap(~category,scales="free_y",ncol=3)+scale_fill_manual(values=c(Clozapine="#F8766D",Control="#00BFC4"))+
    labs(x="Group",y="Frequency",fill=NULL)+ec_theme()+theme(strip.background=element_blank(),axis.text.x=element_blank(),
       axis.ticks.x=element_blank(),legend.position="top")
  # Use saved batch-of-tests FDR values. Do not copy manuscript significance stars.
  stars <- list()
  for (f in c("celltype","cluster")) {
    file <- file.path("results/frequency",paste0(f,"_pvaltable.txt"))
    if (!file.exists(file)) { message("No ",file,"; omitting its frequency significance marks."); next }
    t <- read.delim(file,stringsAsFactors=FALSE)
    if (!all(c("cluster","fdr") %in% names(t))) stop("Unexpected columns in ",file)
    keys <- if(f=="celltype") "EC" else ec_ids[vapply(ec_ids,function(k) !any(cl==k & !ec),logical(1))]
    good <- as.character(t$cluster[t$cluster %in% keys & is.finite(t$fdr) & t$fdr<.05])
    if(length(good)) stars[[f]] <- data.frame(category=factor(good,levels=cats),u=1.5)
  }
  stars <- do.call(rbind,stars)
  if (!is.null(stars)) p <- p+geom_text(data=stars,aes(x=u,y=Inf),label="*",vjust=1,inherit.aes=FALSE,size=3)
  p
}
ec_activation <- function() {
  obj <- ec_obj()
  modules <- list(
    "Type 1 activation"=list("PLC-\u03b2"=c("Gnai1",paste0("Plcb",1:4),paste0("Calm",1:3),"Mylk"),
      "Rho GEF"=c("Gnai2","Gnai3","Arhgef1","Arhgef2","Rock1","Rock2","Ppp1r12a"),Targets=c("Myh9","Myh10","Myh11","Vwf","Selp")),
    "Type 2 activation"=list(TNF=c("Tnf","Tnfrsf1a","Tnfrsf1b","Ripk1","Ripk3","Tradd","Traf2","Map3k1","Map3k2","Mapk8","Mapk9","Mapk10"),
      "IL-1\u03b2"=c("Il1b","Il1r1","Il1rap","Myd88","Irak1","Irak2","Irak4","Traf6","Mapk1","Mapk3","Mapk14"),
      Targets=c("Nfkbia","Nfkb1","Nfkb2","Fos","Jun","Icam1","Vcam1","Sele")))
  genes <- unique(unlist(modules,use.names=FALSE))
  genes <- intersect(genes,rownames(obj[["COBRA"]]))
  if(!length(genes)) stop("No activation genes in the COBRA assay.")
  avg <- Seurat::AverageExpression(obj,assays="COBRA",features=genes,group.by="COBRA_snn_res.0.5",slot="data",return.seurat=TRUE,verbose=FALSE)
  avg <- Seurat::ScaleData(avg,assay="COBRA",features=genes,verbose=FALSE)
  mat <- as.matrix(Seurat::GetAssayData(avg,assay="COBRA",slot="scale.data"))
  colnames(mat) <- sub("^g(?=[0-9]+$)","",colnames(mat),perl=TRUE)
  cols <- c("0","4","5","9","17")
  if(!all(cols %in% colnames(mat))) stop("Missing EC subclusters in averaged expression.")
  each <- lapply(names(modules),function(lbl) {
    a <- modules[[lbl]]; gs <- unlist(a,use.names=FALSE); cat <- rep(names(a),lengths(a))
    if(any(!gs %in% rownames(mat))) warning("Unavailable activation markers: ",paste(setdiff(gs,rownames(mat)),collapse=", "))
    d <- expand.grid(gene=intersect(gs,rownames(mat)),cluster=cols,stringsAsFactors=FALSE)
    d$val <- mat[cbind(match(d$gene,rownames(mat)),match(d$cluster,colnames(mat)))]
    mods <- c("",names(a))
    d$module <- factor(cat[match(d$gene,gs)],levels=mods); d$gene <- factor(d$gene,levels=c(rev(gs),".cluster"))
    d$cluster <- factor(d$cluster,levels=cols)
    heat <- ggplot(d,aes(cluster,gene,fill=val))+geom_tile()+facet_grid(module~.,scales="free_y",space="free_y")+
      scale_x_discrete(position="top",expand=c(0,0))+scale_y_discrete(expand=c(0,0),labels=function(x) ifelse(x==".cluster","",x))+
      scale_fill_gradient2(low="magenta",mid="black",high="yellow",midpoint=0,limits=c(-2.5,2.5),oob=scales::squish)+
      labs(x=NULL,y=NULL,title=lbl,fill="Expression\n(z-score)")+ec_theme(6.5)+
      theme(strip.background=element_blank(),strip.text.y=element_text(size=6.2),axis.ticks=element_blank(),
        axis.line=element_blank(),axis.text.y=element_text(size=6),axis.text.x=element_text(angle=45,hjust=0),legend.position="bottom")
    colours <- scales::hue_pal()(length(cols))
    for (i in seq_along(cols)) {
      hdr <- data.frame(cluster=factor(cols[i],levels=cols),gene=factor(".cluster",levels=levels(d$gene)),module=factor("",levels=mods))
      heat <- heat+geom_tile(data=hdr,aes(cluster,gene),inherit.aes=FALSE,fill=colours[i])
    }
    heat
  })
  cowplot::plot_grid(plotlist=each,nrow=1)
}
ec_trajectory <- function() {
  obj <- ec_obj(); m <- ec_meta(); u <- Seurat::Embeddings(obj,"umap")
  m <- m[rownames(u),,drop=FALSE]
  d <- data.frame(x=u[,1],y=u[,2],pt=m$pseudotime,cluster=m$cluster)
  d <- d[is.finite(d$pt) & is.finite(d$x) & is.finite(d$y),,drop=FALSE]
  if(!nrow(d)) stop("No finite EC UMAP and pseudotime observations.")
  loc <- aggregate(cbind(x,y)~cluster,d,median)
  ggplot(d,aes(x,y))+geom_point(aes(colour=pt),size=.15,stroke=0)+
    geom_text(data=loc,aes(label=cluster),size=2.2)+scale_colour_gradient(low="grey85",high="blue",name=NULL)+
    coord_equal()+labs(x="UMAP 1",y="UMAP 2",title="Pseudotime")+ec_theme()+theme(axis.text=element_blank(),axis.ticks=element_blank())
}
ec_pseudotime_box <- function() {
  d <- ec_meta(); d <- d[is.finite(d$pseudotime),,drop=FALSE]
  if(!nrow(d)) stop("No finite EC pseudotime observations.")
  d$cluster <- factor(d$cluster,levels=names(sort(tapply(d$pseudotime,d$cluster,mean))))
  ggplot(d,aes(cluster,pseudotime,fill=cluster))+geom_boxplot(outlier.size=.25,linewidth=.25)+coord_flip()+
    scale_fill_manual(values=setNames(scales::hue_pal()(5),c("0","4","5","9","17")))+
    ec_theme()+labs(x="Cluster",y="Pseudotime")+theme(legend.position="none")
}
ec_mouse_tests <- function() {
  if (!exists("mouse_tests",ec_cache,inherits=FALSE))
    assign("mouse_tests",mouse_tests(ec_dir,paste0("cl",ec_ids),ec_ids),ec_cache)
  get("mouse_tests",ec_cache,inherits=FALSE)
}
ec_deg_heatmap <- function(title=NULL,top_per_direction=NULL) {
  mouse_deg_heat(ec_mouse_tests(),ec_ids,title=title,top_per_direction=top_per_direction)
}
ec_deg_counts <- function() {
  d <- ec_mouse_tests(); d <- d[d$hit,,drop=FALSE]
  t <- as.data.frame(table(cluster=factor(d$group,levels=ec_ids),
    direction=factor(ifelse(d$logFC>0,"UP","DOWN"),levels=c("UP","DOWN"))))
  ggplot(t,aes(direction,cluster))+geom_tile(fill="white",colour="black",linewidth=.2)+
    geom_text(aes(label=Freq),size=2.8)+scale_y_discrete(limits=rev(ec_ids),drop=FALSE,expand=c(0,0))+
    scale_x_discrete(expand=c(0,0))+coord_fixed()+labs(title="Number of DEGs",x=NULL,y=NULL)+ec_theme()+
    theme(axis.line=element_blank(),axis.ticks=element_blank())
}
ec_hallmark <- function() {
  ddir <- file.path(ec_dir,"pathway_enrichment","hallmark_gsea")
  each <- lapply(c("up","down"),function(direction) {
    f <- file.path(ddir,paste0("Hallmark_GSEA_",direction,"_fdr_dotplot_data.csv"))
    if(!file.exists(f)) stop("Missing ",f,". Run codes/09_subcelltypes/postdeg_sub.R ec first.")
    d <- read.csv(f,check.names=FALSE,stringsAsFactors=FALSE)
    if(!all(c("celltype","ID","NES","p.adjust") %in% names(d))) stop("Missing GSEA columns in ",f)
    d$cluster <- sub("^cl","",as.character(d$celltype))
    d <- d[d$cluster %in% ec_ids & is.finite(d$NES) & is.finite(d$p.adjust) & d$p.adjust>=0 & d$p.adjust<.05 &
             (if(direction=="up") d$NES>0 else d$NES<0),,drop=FALSE]
    title <- paste0("Hallmark GSEA (",toupper(direction),")")
    if(!nrow(d)) return(ec_empty(paste(title,"\nNo significant pathways")))
    d <- d[order(d$p.adjust,match(d$cluster,ec_ids),d$ID),]; d$cluster <- factor(d$cluster,levels=ec_ids)
    d$ID <- factor(d$ID,levels=rev(unique(as.character(d$ID))))
    ggplot(d,aes(cluster,ID))+geom_point(aes(colour=-log10(pmax(p.adjust,.Machine$double.xmin)),size=abs(NES)))+
      scale_y_discrete(labels=function(z) tools::toTitleCase(tolower(gsub("_"," ",sub("^HALLMARK_","",z)))))+
      scale_colour_gradientn(colours=c("yellow","orange","red"),name="-log10(FDR)")+
      scale_size_continuous(name="|NES|",range=c(1,3.5))+labs(title=title,x=NULL,y=NULL)+
      theme_minimal(base_size=6.5)+theme(plot.title=element_text(hjust=.5),axis.text.y=element_text(size=5.5),
        legend.key.height=grid::unit(2.5,"mm"))
  })
  cowplot::plot_grid(plotlist=each,ncol=1)
}
# ---- End ec_panels ----

# All genes appear on one sheet. Extra rows are assigned to the leftmost blocks.
s5_blocks <- function(n_genes) {
  sizes <- rep.int(n_genes %/% 4L,4L) + as.integer(seq_len(4L)<=n_genes %% 4L)
  data.frame(block=rep(seq_len(4L),times=sizes),
    row=as.integer(unlist(lapply(sizes,seq_len),use.names=FALSE)))
}

s5_data <- function() {
  previous <- Sys.getenv("FIG_EC_TILES","")
  if (nzchar(previous)) {
    t <- read.delim(previous,stringsAsFactors=FALSE,check.names=FALSE,colClasses=c(gene="character",group="character"))
    src <- normalizePath(previous,mustWork=TRUE)
  } else {
    grDevices::pdf(NULL); device <- grDevices::dev.cur()
    on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device))
    t <- attr(ec_deg_heatmap(),"mouse_deg_tiles",exact=TRUE)
    src <- paste0(ec_dir,"/cl{",paste(ec_ids,collapse=","),"}_limma_all.csv")
  }
  cols <- c("gene","group","gene_order","significant","tested_logFC","plotted_logFC","adj.P.Val")
  if (!is.data.frame(t) || !all(cols %in% names(t))) stop("Use the complete EC subcluster heatmap tile table: missing columns.")
  ids <- as.character(ec_ids)
  if (!identical(ids,c("4","0","5","9","17"))) stop("Unexpected EC cluster display order.")
  t$gene <- as.character(t$gene); t$group <- as.character(t$group)
  if (nrow(t) && (!setequal(unique(t$group),ids) || anyNA(t$gene) || any(!nzchar(t$gene)) ||
      anyDuplicated(t[c("gene","group")]) || anyNA(t$gene_order))) stop("Invalid/mismatched EC gene or cluster IDs.")
  if (!nrow(t) && nzchar(previous)) stop("An empty tile table cannot verify the EC clusters; use the original limma inputs.")
  hit <- is.finite(t$adj.P.Val) & t$adj.P.Val<.05 & is.finite(t$tested_logFC) & t$tested_logFC!=0
  if (any((t$significant %in% TRUE)!=hit) || any(is.finite(t$plotted_logFC)!=hit) ||
      any(t$tested_logFC[hit]!=t$plotted_logFC[hit])) stop("Expected the uncapped, bidirectional EC DEG heatmap; significance and plotted effects must agree.")
  go <- unique(t[c("gene_order","gene")]); go <- go[order(go$gene_order),,drop=FALSE]; genes <- go$gene
  if (anyDuplicated(genes) || !identical(as.integer(go$gene_order),seq_along(genes)) ||
      nrow(t)!=length(genes)*length(ids)) stop("Incomplete gene-by-cluster matrix, or inconsistent gene order.")
  m <- matrix(NA_real_,nrow=length(genes),ncol=length(ids),dimnames=list(genes,ids))
  if (nrow(t)) m[cbind(match(t$gene,genes),match(t$group,ids))] <- t$plotted_logFC
  if (any(rowSums(is.finite(m))==0)) stop("A heatmap row has no significant DEG.")
  cnt <- data.frame(cluster=ids,up=as.integer(colSums(m>0,na.rm=TRUE)),down=as.integer(colSums(m<0,na.rm=TRUE)))
  stopifnot(sum(cnt$up+cnt$down)==sum(hit))
  pos <- s5_blocks(length(genes))
  t$axis_label <- rep(TRUE,nrow(t)); t$panel_page <- rep.int(1L,nrow(t))
  t$block_on_page <- pos$block[t$gene_order]; t$row_in_block <- pos$row[t$gene_order]
  list(t=t,genes=genes,ids=ids,m=m,counts=cnt,pos=pos,source=src,lim=if (any(hit)) max(abs(m),na.rm=TRUE) else 1)
}

s5_draw <- function(d,mode=c("both","A","B"),w=842,h=595) {
  mode <- match.arg(mode)
  grid::pushViewport(grid::viewport(xscale=c(0,w),yscale=c(h,0))); on.exit(grid::popViewport())
  n <- function(x) grid::unit(x,"native"); gp <- grid::gpar
  ink <- "#1F2E38"; soft <- "#495E6B"; line <- "#CCD6DB"; red <- "#F01D2B"; blue <- "#3030DB"
  tx <- function(s,x,y,sz=9,col=ink,bold=FALSE,just="left",family="sans")
    grid::grid.text(s,n(x),n(y),just=just,gp=gp(fontfamily=family,fontsize=sz,fontface=if(bold) 2L else 1L,col=col))
  ln <- function(x,y,xx,yy) grid::grid.segments(n(x),n(y),n(xx),n(yy),gp=gp(col=line,lwd=.7))
  box <- function(x,y,ww,hh,fill,border=NA) grid::grid.rect(n(x),n(y),grid::unit(ww,"bigpts"),grid::unit(hh,"bigpts"),gp=gp(fill=fill,col=border,lwd=.35))
  a <- function(x,y) {
    tx("A",x+18,y+16,15,bold=TRUE)
    tx("EC cluster",x+18,y+40,9,soft,TRUE); cx <- x+127+(seq_along(d$ids)-1)*57
    tx(d$ids,cx,y+40,9,soft,TRUE,"centre"); ln(x+18,y+49,x+384,y+49)
    tx("Clozapine-up",x+18,y+61,9); tx(d$counts$up,cx,y+61,10,just="centre")
    tx("Clozapine-down",x+18,y+81,9); tx(d$counts$down,cx,y+81,10,just="centre")
  }
  if (mode=="A") {a(0,0); return(invisible(NULL))}
  full <- mode=="both"
  if (full) {
    tx("Supplementary Figure 5. Differentially expressed genes in endothelial cell subclusters",18,17,15,bold=TRUE,family="serif")
    tx("A",18,41,14,bold=TRUE)
    cx <- 127+(seq_along(d$ids)-1)*57
    tx("EC cluster",18,57,9,soft,TRUE); tx(d$ids,cx,57,9,soft,TRUE,"centre"); ln(18,64,384,64)
    tx("Clozapine-up",18,72,9); tx(d$counts$up,cx,72,9.5,just="centre")
    tx("Clozapine-down",18,85,9); tx(d$counts$down,cx,85,9.5,just="centre"); ln(18,95,w-18,95)
  }
  top <- if (full) 108 else 18
  tx("B",18,top,14,bold=TRUE)
  tx("log2 FC",w-202,top-5,8,soft,TRUE)
  pal <- scales::gradient_n_pal(c(blue,"white",red))
  cx <- seq(w-153,w-41,length.out=100L); box(cx,top-5,(cx[2]-cx[1])*1.03,6,pal(seq(0,1,length.out=100)))
  tx(sprintf("%.2f",-d$lim),cx[1],top+6,7,soft,just="centre"); tx("0",mean(cx),top+6,7,soft,just="centre")
  tx(sprintf("%.2f",d$lim),tail(cx,1),top+6,7,soft,just="centre")
  bwidth <- (w-36)/4; rows <- length(d$genes)
  if (!rows) tx("No significant mouse DEGs in these EC subclusters.",18,top+49,11)
  for (b in seq_len(4L)) {
    ix <- which(d$pos$block==b); if (!length(ix)) next
    left <- 18+(b-1L)*bwidth; gx <- left+79
    x <- left+(seq_along(d$ids)-.5)*14.5
    tx(sprintf("Genes %d-%d",ix[1],tail(ix,1L)),left,top+16,9,soft,TRUE)
    tx(d$ids,x,top+29,8,soft,TRUE,"centre"); tx("Mouse gene",gx,top+29,8,soft,TRUE)
    y <- top+43+(d$pos$row[ix]-1L)*10
    for (j in seq_along(d$ids)) {
      v <- d$m[ix,j]; ok <- is.finite(v); fill <- rep("white",length(ix))
      fill[ok] <- pal((v[ok]/d$lim+1)/2); box(x[j],y,14.5,10,fill,line)
    }
    # Page width is measured for the longest full name; changing margins cannot truncate a label.
    tx(d$genes[ix],gx,y,9)
  }
}

s5_width <- function(genes,h) {
  default <- max(842,ceiling(h*842/595))
  if (!length(genes)) return(default)
  probe <- tempfile("s5-width-",fileext=".pdf"); grDevices::cairo_pdf(probe); device <- grDevices::dev.cur()
  on.exit({if (device %in% grDevices::dev.list()) grDevices::dev.off(device); unlink(probe)})
  widths <- vapply(genes,function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s,
    gp=grid::gpar(fontfamily="sans",fontsize=9))),"bigpts",valueOnly=TRUE),numeric(1))
  max(default,ceiling(36+4*(79+max(widths)*1.08+12)))
}

# Install only explicitly owned filenames. On failure restore every original managed file.
s5_publish <- function(stage,dest) {
  link <- function(p) {s <- Sys.readlink(p); !is.na(s) & nzchar(s)}
  lock <- paste0(dest,".publish-lock")
  if (!dir.create(lock,showWarnings=FALSE)) stop("S5 is being published or an old lock remains: ",lock)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  if (any(link(c(dest,file.path(dest,c("panels","pages")))))) stop("S5 output must not be symlinked.")
  fresh <- list.files(stage,recursive=TRUE)
  managed <- function(s) s %in% c("figureS5.pdf","figureS5.tiff","status.tsv","title.txt","panels/figureS5_A_counts.csv") |
    grepl("^panels/figureS5_[ABC]([.](pdf|tiff)|_tiles[.]tsv|_all_genes[.]pdf)$",s) |
    grepl("^pages/figureS5(_B)?_p[0-9]+[.]tiff$",s)
  if (!all(managed(fresh))) stop("Unexpected staged file.")
  if (!dir.exists(dest)) {
    if (!file.rename(stage,dest)) stop("Cannot install S5: ",dest)
    return(invisible(TRUE))
  }
  for (s in "panels") {
    p <- file.path(dest,s)
    if (!dir.exists(p) && !dir.create(p)) stop("Cannot create: ",p)
  }
  old <- unlist(lapply(c("", "panels","pages"),function(s) {
    p <- list.files(file.path(dest,s)); if (nzchar(s) && length(p)) file.path(s,p) else p
  }),use.names=FALSE)
  names <- unique(c(fresh,old[managed(old)])); target <- file.path(dest,names)
  if (any(dir.exists(target) | link(target))) stop("Invalid S5 output target: directory or symlink.")
  backup <- tempfile(".figureS5-backup-",tmpdir=dirname(dest)); if (!dir.create(backup)) stop("Cannot stage prior S5 outputs.")
  saved <- moved <- integer(); done <- FALSE
  on.exit({
    ok <- TRUE
    if (!done) {
      if (length(moved)) ok <- unlink(target[moved])==0L
      for (i in rev(saved)) if (!file.rename(file.path(backup,i),target[i])) ok <- FALSE
    }
    if (ok) unlink(backup,recursive=TRUE) else warning("Rollback incomplete; original files preserved at ",backup)
  },add=TRUE)
  for (i in which(file.exists(target))) {
    if (!file.rename(target[i],file.path(backup,i))) stop("Cannot back up ",target[i])
    saved <- c(saved,i)
  }
  for (i in which(names %in% fresh)) {
    if (!file.rename(file.path(stage,names[i]),target[i])) stop("Cannot publish ",target[i])
    moved <- c(moved,i)
  }
  done <- TRUE
}

s5_run <- function() {
  if (!capabilities("cairo") || !requireNamespace("ragg",quietly=TRUE)) stop("Cairo PDF and ragg are required.")
  base <- fig_output_root(); dir.create(base,recursive=TRUE,showWarnings=FALSE)
  stage <- tempfile(".ec-S5-stage-",tmpdir=base)
  if (!dir.create(stage)) stop("Cannot stage Supplementary Figure 5.")
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  panels <- file.path(stage,"panels"); dir.create(panels)
  d <- s5_data(); max_rows <- max(1L,d$pos$row)
  # 166 genes fit on A4 landscape; larger inputs enlarge the sheet at the same type size.
  h <- max(595,151+(max_rows-1L)*10+5+29); w <- s5_width(d$genes,h)
  write.csv(d$counts,file.path(panels,"figureS5_A_counts.csv"),row.names=FALSE)
  write.table(d$t,file.path(panels,"figureS5_B_tiles.tsv"),row.names=FALSE,sep="\t",na="NA")
  fig_save_pair(panels,"figureS5_A",430/72,100/72,function() s5_draw(d,"A",430,100))
  for (mode in c("both","B")) {
    stem <- if (mode=="both") "figureS5" else "figureS5_B"
    output <- if (mode=="both") stage else panels
    plot_h <- if (mode=="both") h else h-90
    fig_save_pair(output,stem,w/72,plot_h/72,function() s5_draw(d,mode,w,plot_h))
  }
  writeLines("Supplementary Figure 5. Differentially expressed genes in endothelial cell subclusters",file.path(stage,"title.txt"))
  write.table(data.frame(panel=c("A","B"),status="ready",source=d$source,message=""),file.path(stage,"status.tsv"),row.names=FALSE,sep="\t")
  dest <- file.path(base,"figureS5"); s5_publish(stage,dest)
  message("COMPLETE: ",file.path(dest,"figureS5.pdf")," (one page, ",length(d$genes)," unique mouse genes)")
}
s5_run()
