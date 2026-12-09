# Standalone figure script. From codes/: Rscript figure_scripts/figureS4.R
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figureS4.R"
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
  root <- if (basename(parent) %in% c("codes","codes_public")) dirname(parent) else parent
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
# ---- deg_panels ----
# Revised manuscript DEG panels. All fold changes are signed Clozapine minus Control.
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
# Use the first existing fit directory, never mix tables across fits. A checkpoint-only
# data disk (no limma_voom directory) does not hide a fit under the project root.
droot <- local({
  candidates <- fig_checkpoint_paths(file.path("results","deg_pseudobulk","limma_voom"))
  found <- candidates[dir.exists(candidates)]
  if (length(found)) found[1L] else candidates[1L]
})
dtypes <- c("MG","EC","VSMC","PC","NR","CPC","ASC","ARP","MAC")
dtable <- function(path, cols) {
  d <- read.csv(need(path), stringsAsFactors=FALSE, check.names=FALSE)
  miss <- setdiff(cols, names(d))
  if (length(miss)) stop(path, ": missing ", paste(miss, collapse=", "))
  d
}
dtext <- function(path) {
  gene <- trimws(readLines(need(path), warn=FALSE))
  unique(gene[nzchar(gene) & !startsWith(gene, "#")])
}
dtypes_in <- function(x, pref=dtypes) c(intersect(pref, x), sort(setdiff(unique(x), pref)))
dnote <- function(text) ggplot() + annotate("text",x=0,y=0,label=text,size=2.5) +
  xlim(-1,1) + ylim(-1,1) + theme_void()
dlimma <- function(ct) {
  z <- dtable(file.path(droot, paste0(ct,"_limma_all.csv")), c("gene","logFC","adj.P.Val"))
  z$celltype <- rep(ct,nrow(z))
  z$gene <- as.character(z$gene)
  z
}
dsignif <- function(d) is.finite(d$adj.P.Val) & d$adj.P.Val < 0.05 & is.finite(d$logFC) & d$logFC != 0

# Counts and eligible cell types come from the cell-type limma run, not directory contents.
dsummary <- function() {
  path <- file.path(droot,"limma_celltype_summary.csv")
  keys <- c("n_clozapine_up","n_control_up")
  d <- dtable(path,c("celltype","status",keys))
  d$celltype <- as.character(d$celltype)
  if (!nrow(d) || anyNA(d$celltype) || any(!nzchar(trimws(d$celltype))) || anyDuplicated(d$celltype) ||
      anyNA(d$status) || any(!nzchar(trimws(d$status)))) stop("Invalid or duplicate cell type/status in ",path)
  bad <- d$status!="success"
  if (any(bad)) message("Excluding unsuccessful limma fits: ",paste(d$celltype[bad],collapse=", "))
  d <- d[!bad,c("celltype",keys),drop=FALSE]
  if (!nrow(d)) stop("No successful limma fits in ",path)
  valid <- function(x) is.numeric(x) && all(is.finite(x) & x>=0 & x==floor(x))
  if (!all(vapply(d[keys],valid,logical(1)))) stop("Invalid up/down counts in ",path)
  names(d)[2:3] <- c("n_Clozapine_up","n_Clozapine_down") # Control-up is Clozapine-down.
  d[match(dtypes_in(d$celltype),d$celltype),,drop=FALSE]
}
dgroups <- function(s, direction="both") {
  up <- s$n_Clozapine_up>0; down <- s$n_Clozapine_down>0
  s$celltype[switch(match.arg(direction,c("both","up","down")),both=up|down,up=up,down=down)]
}
dcounts <- function() {
  d <- dsummary()
  out <- getOption("FIG_ACTIVE_RUN_DIR")
  if (!is.null(out)) utils::write.csv(d,file.path(out,"panels","figure2_A_mouse_DEG_counts.csv"),row.names=FALSE)
  d <- d[d$n_Clozapine_up>0 | d$n_Clozapine_down>0,,drop=FALSE]
  if (!nrow(d)) return(dnote("No significant mouse DEGs"))
  z <- rbind(data.frame(ct=d$celltype,dir="Down",score=-d$n_Clozapine_down),
             data.frame(ct=d$celltype,dir="Up",score=d$n_Clozapine_up))
  z$ct <- factor(z$ct,levels=rev(dtypes_in(d$celltype,c("MG","EC","PC","VSMC","NR","ASC","CPC","ARP","MAC"))))
  lim <- max(8,1.22*max(abs(z$score)))
  z$just <- ifelse(z$score>0,1.12,-.12)
  small <- abs(z$score)<lim*.15
  z$just[small] <- ifelse(z$score[small]>0,-.13,1.13)
  ggplot(z, aes(score, ct, fill=dir)) + geom_col(width=.8,orientation="y") +
    geom_vline(xintercept=0,size=.35) + geom_text(data=z[z$score!=0,,drop=FALSE],aes(label=abs(score),hjust=just),size=2.2) +
    scale_x_continuous(limits=c(-lim,lim),labels=abs) + scale_fill_manual(values=c(Down="#629BD0",Up="#D22F4E")) +
    labs(x="Number of mouse DEGs", y=NULL) + theme_classic(base_size=8) +
    theme(legend.position="none",panel.background=element_rect(fill="#F1F1F1",colour=NA))
}

# A white tile is an unselected/non-significant combination, not zero expression.
dheat <- function(d, order, cells, title=NULL, lim=NULL, direction=NULL, hues=c("#2828F5","white","#FF2525")) {
  d <- d[!duplicated(d[c("celltype","gene")]),,drop=FALSE]
  cells <- intersect(cells,d$celltype); genes <- intersect(order,d$gene)
  if (!length(genes) || !length(cells)) return(dnote("No significant overlapping genes"))
  z <- merge(expand.grid(gene=genes,celltype=cells,stringsAsFactors=FALSE),d[,c("gene","celltype","logFC")],
             by=c("gene","celltype"), all.x=TRUE, sort=FALSE)
  z$gene <- factor(z$gene,levels=rev(genes)); z$celltype <- factor(z$celltype,levels=cells)
  if (is.null(lim)) lim <- max(abs(d$logFC),na.rm=TRUE)
  if (!is.finite(lim) || lim <= 0) lim <- 1
  fill_scale <- if (identical(direction,"up")) {
    scale_fill_gradient(name="log2 FC",low=hues[2],high=hues[3],limits=c(0,lim),na.value="white")
  } else if (identical(direction,"down")) {
    scale_fill_gradient(name="log2 FC",low=hues[1],high=hues[2],limits=c(-lim,0),na.value="white")
  } else {
    scale_fill_gradient2(name="log2 FC",low=hues[1],mid=hues[2],high=hues[3],midpoint=0,limits=c(-lim,lim),na.value="white")
  }
  # A numeric x coordinate and explicit half-tile limits guarantee that one
  # data unit is one tile, including gene sets with just one represented cell type.
  z$cell_index <- as.integer(z$celltype)
  ggplot(z,aes(cell_index,gene,fill=logFC)) + geom_tile(width=1,colour="grey71",size=.15) +
    scale_x_continuous(limits=c(.5,length(cells)+.5),breaks=seq_along(cells),labels=cells,expand=c(0,0)) +
    scale_y_discrete(position="right",expand=c(0,0)) +
    fill_scale +
    labs(title=title,x=NULL,y=NULL) + theme_minimal(base_size=8) +
    theme(panel.grid=element_blank(),axis.text=element_text(colour="black"),axis.text.x=element_text(angle=90,hjust=1,vjust=.5),
          axis.text.y=element_text(size=6),legend.text=element_text(size=6),legend.title=element_text(size=6),
          legend.position="bottom",legend.direction="horizontal",plot.title=element_text(size=8,face="bold"),
          plot.margin=margin(1,1,1,1,"mm")) +
    guides(fill=guide_colourbar(direction="horizontal",barwidth=grid::unit(12,"mm"),barheight=grid::unit(1.6,"mm"),title.position="top"))
}

# Validate both directions before selecting any genes, including successful zero-DEG groups.
dall_mouse <- function(direction="both", top_per_direction=NULL) {
  s <- dsummary(); cts <- s$celltype
  m <- mouse_tests(droot,cts,cts)
  count <- function(keep) tabulate(match(m$group[keep],cts),nbins=length(cts))
  up <- count(m$hit & m$logFC>0); down <- count(m$hit & m$logFC<0)
  bad <- up!=s$n_Clozapine_up | down!=s$n_Clozapine_down
  if (any(bad)) stop("Mouse DEG counts disagree (up/down): ",
    paste(sprintf("%s: summary %d/%d, gene CSV %d/%d",cts[bad],s$n_Clozapine_up[bad],
                  s$n_Clozapine_down[bad],up[bad],down[bad]),collapse="; "),call.=FALSE)
  p <- mouse_deg_heat(m,cts,direction,top_per_direction=top_per_direction,
                      nomination_blocks=direction=="both" && !is.null(top_per_direction))
  tiles <- attr(p,"mouse_deg_tiles",exact=TRUE)
  if (!setequal(unique(tiles$group[tiles$group_shown]),dgroups(s,direction)))
    stop("Heatmap groups disagree with the limma summary for direction: ",direction)
  p
}

# Display saved Hallmark results within cell types having a DEG in either direction.
# DEG direction does not define pathway direction. Do not refit GSEA or adjust its FDRs.
dhallmark <- function(direction) {
  eligible <- dgroups(dsummary())
  d <- dtable(file.path(droot,"pathway_enrichment","hallmark_gsea",
                        paste0("Hallmark_GSEA_",direction,"_fdr_dotplot_data.csv")),c("celltype","ID","p.adjust","NES"))
  if (anyNA(d[c("celltype","ID","p.adjust","NES")]) || any(!is.finite(d$p.adjust) | d$p.adjust >= .05 | d$p.adjust < 0) ||
      any(!is.finite(d$NES)) || any(if (direction=="up") d$NES<=0 else d$NES>=0) || anyDuplicated(d[c("celltype","ID")]))
    stop("Invalid Hallmark ",direction," plotting table. Re-run codes/08_postdeg/postdeg.R.")
  d <- d[d$celltype %in% eligible,,drop=FALSE]
  if (!nrow(d)) return(dnote(paste("No significant Hallmark pathways in DEG-positive cell types:",toupper(direction))))
  d <- d[order(d$p.adjust, match(d$celltype,dtypes), d$ID), , drop=FALSE]
  d$ID <- factor(d$ID,levels=rev(unique(d$ID)))
  d$celltype <- factor(d$celltype,levels=dtypes_in(d$celltype,c("MG","EC","VSMC","PC","NR","ASC","CPC","ARP","MAC")))
  d$logFDR <- -log10(pmax(d$p.adjust,.Machine$double.xmin))
  ggplot(d,aes(celltype,ID,colour=logFDR,size=abs(NES))) + geom_point() +
    scale_y_discrete(labels=function(x) tools::toTitleCase(tolower(gsub("_"," ",sub("^HALLMARK_","",x))))) +
    scale_colour_gradientn(colours=c("#FFE000","#FF9300","#E60000"),name="-log10(FDR)") +
    scale_size_continuous(range=c(1,3.8),name="|NES|") +
    guides(colour=guide_colourbar(barheight=grid::unit(12,"mm"),barwidth=grid::unit(2,"mm")),size=guide_legend(ncol=1)) +
    labs(title=paste0("Hallmark ",toupper(direction)," in DEG-positive cell types"),x=NULL,y=NULL) +
    theme_minimal(base_size=7) + theme(axis.text=element_text(colour="black"),axis.text.x=element_text(angle=45,hjust=1),
      axis.text.y=element_text(size=6),plot.title=element_text(size=8,face="bold",hjust=.5),
      legend.title=element_text(size=6),legend.text=element_text(size=6),legend.key.height=grid::unit(2.8,"mm"),
      plot.margin=margin(1,1,1,1,"mm"))
}

dsets <- c(A="clozapine_related_genelist.txt",B="scz_related_genelist.txt",C="PGC_SCZ_Primary_magma_genelist.txt")
dset_titles <- c(A="CTD: Clozapine",B="CTD: Schizophrenia",C="PGC SCZ Primary MAGMA")
# Pin the physical heatmap body, not the full figure viewport. Labels and guides
# have separate gtable columns; unused page width goes to a spacer on the right.
dknown_fixed_tiles <- function(p, n_cells, tile_mm=5.2) {
  g <- ggplotGrob(p)
  idx <- which(g$layout$name=="panel")
  if (length(idx)!=1L || g$layout$l[idx]!=g$layout$r[idx] || n_cells<1L)
    stop("Expected a single nonempty heatmap body.")
  g$widths[g$layout$l[idx]] <- grid::unit(n_cells*tile_mm,"mm")
  gtable::gtable_add_cols(g,grid::unit(1,"null"),pos=-1L)
}

dknown_width_smoke <- function() {
  grDevices::pdf(NULL,width=3,height=5); on.exit(grDevices::dev.off())
  draw <- function(n) {
    cells <- head(c("MG","EC","PC","VSMC"),n)
    d <- expand.grid(celltype=cells,gene=c("Mouse1","LongMouseGene2"),stringsAsFactors=FALSE)
    d$logFC <- rep(c(-1,1),length.out=nrow(d))
    p <- dheat(d,unique(d$gene),cells)
    g <- dknown_fixed_tiles(p,n)
    width <- grid::convertWidth(g$widths[g$layout$l[g$layout$name=="panel"]],"mm",valueOnly=TRUE)
    # Scale must cover exactly n grid cells (not n+margin half cells).
    pp <- ggplot_build(p)$layout$panel_params[[1L]]
    stopifnot(isTRUE(all.equal(as.numeric(diff(pp$x.range)),as.numeric(n))))
    width/n
  }
  stopifnot(all(abs(vapply(c(1L,2L,4L),draw,numeric(1))-5.2)<1e-8))
  invisible(TRUE)
}

dknown <- local({
  cache <- NULL
  function(tag) {
    if (is.null(cache)) {
      genesets <- lapply(dsets,function(f) unique(toupper(scan(need(file.path("known_genesets",f)),what="",quiet=TRUE,comment.char="#"))))
      z <- dtable(file.path(droot,"all_celltypes_limma_DEG_human_ortholog.csv"),c("celltype","mouse_gene","human_gene","logFC","adj.P.Val"))
      z <- z[dsignif(z) & z$celltype %in% c("MG","EC","PC","VSMC") & !is.na(z$human_gene) & !is.na(z$mouse_gene),,drop=FALSE]
      h <- strsplit(as.character(z$human_gene),";",fixed=TRUE)
      z <- z[rep(seq_len(nrow(z)),lengths(h)),,drop=FALSE]
      z$human_gene <- trimws(as.character(unlist(h,use.names=FALSE)))
      z$gene <- trimws(z$mouse_gene); z$key <- toupper(z$human_gene)
      sets <- lapply(genesets,function(g) {
        a <- z[nzchar(z$gene) & nzchar(z$key) & z$key %in% g,,drop=FALSE]
        a <- a[order(a$adj.P.Val,-abs(a$logFC),a$mouse_gene,a$human_gene),,drop=FALSE]
        a[!duplicated(a[c("celltype","gene")]),,drop=FALSE]
      })
      vals <- unlist(lapply(sets,function(a) abs(a$logFC)),use.names=FALSE)
      cache <<- list(sets=sets,lim=if(length(vals)) max(vals) else 1)
    }
    a <- cache$sets[[tag]]
    if (!nrow(a)) return(dnote(paste(dset_titles[[tag]],"No significant overlapping genes",sep="\n")))
    genes <- unique(a$gene[order(-a$logFC,a$gene)])
    p <- dheat(a,genes,c("MG","EC","PC","VSMC"),dset_titles[[tag]],cache$lim)
    dknown_fixed_tiles(p,length(unique(a$celltype)))
  }
})

dvolcano <- function(ct) {
  z <- dlimma(ct)
  z <- z[is.finite(z$logFC) & is.finite(z$adj.P.Val) & z$adj.P.Val >= 0 & z$adj.P.Val <= 1,,drop=FALSE]
  if (!nrow(z)) return(dnote(paste(ct,"No finite tests",sep="\n")))
  z$y <- -log10(pmax(z$adj.P.Val,.Machine$double.xmin))
  z$class <- ifelse(dsignif(z),ifelse(z$logFC>0,"Up","Down"),"NS")
  top <- function(dir) {
    d <- z[z$class==dir,,drop=FALSE]
    head(d[order(d$adj.P.Val,-abs(d$logFC),d$gene),,drop=FALSE],3L)
  }
  lab <- rbind(top("Up"),top("Down"))
  p <- ggplot(z,aes(logFC,y,colour=class)) +
    geom_point(size=.45,alpha=.7) + geom_hline(yintercept=-log10(.05),colour="grey40",linetype="dashed",size=.25) +
    geom_vline(xintercept=0,colour="grey55",size=.2) +
    scale_colour_manual(values=c(Down="#335DE5",NS="grey67",Up="#DB3D3A")) +
    labs(title=ct,x="log2 FC",y="-log10(FDR)") + theme_minimal(base_size=7) +
    theme(legend.position="none",plot.title=element_text(hjust=.5,face="bold"),plot.margin=margin(1,1,1,1,"mm"))
  if (nrow(lab)) p <- p + ggrepel::geom_text_repel(data=lab,aes(label=gene),size=1.9,max.overlaps=Inf,
                                  min.segment.length=0,segment.size=.15,seed=1,show.legend=FALSE)
  p
}
# ---- End deg_panels ----
# ---- s4_pages ----
# Paginate the original, direction-specific mouse DEG matrices without omitting labels.
s4_panel <- function(factory, side) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  t <- attr(factory(),"mouse_deg_tiles",exact=TRUE)
  stopifnot(is.data.frame(t),all(c("gene_order","gene","group_order","group","group_shown","plotted_logFC") %in% names(t)),
            !anyDuplicated(t[c("gene","group")]))
  genes <- unique(as.character(t$gene[order(t$gene_order)]))
  s <- t[t$group_shown,,drop=FALSE]
  cts <- unique(as.character(s$group[order(s$group_order)]))
  vals <- matrix(NA_real_,length(genes),length(cts),dimnames=list(genes,cts))
  if (nrow(s)) {
    vals[cbind(match(s$gene,genes),match(s$group,cts))] <- s$plotted_logFC
    stopifnot(all(rowSums(is.finite(vals))>0),all(colSums(is.finite(vals))>0))
  }
  hit <- vals[is.finite(vals)]
  stopifnot(!length(hit) || all(if (side=="A") hit>0 else hit<0))
  bound <- if (length(hit)) max(abs(hit)) else 1
  t$axis_label <- rep(TRUE,nrow(t))
  t$panel_page <- (t$gene_order-1L)%/%135L+1L
  t$block_on_page <- ((t$gene_order-1L)%/%45L)%%3L+1L
  t$row_in_block <- (t$gene_order-1L)%%45L+1L
  list(side=side,genes=genes,cts=cts,vals=vals,tiles=t,bound=bound,np=max(1L,ceiling(length(genes)/135)))
}

s4_draw <- function(d, j, heading, pnum, np) {
  # Native coordinates are PDF points measured from the top left.
  W <- 684; H <- 738
  grid::pushViewport(grid::viewport(xscale=c(0,W),yscale=c(H,0)))
  on.exit(grid::popViewport())
  g <- grid::gpar; u <- function(x) grid::unit(x,"native"); pt <- function(x) grid::unit(x,"bigpts")
  k <- min(1.12,max(.94,fig_text_scale()/1.22))
  ink <- "#222C34"; muted <- "#475967"; rule <- "#C8D1D6"; dimcol <- "#E0E4E7"
  up <- d$side=="A"; accent <- if (up) "#A11C27" else "#2F41A3"
  ramp <- scales::gradient_n_pal(if(up) c("white","#F01D2B") else c("white","#3030DB"))
  tx <- function(s,x,y,size=9,col=ink,face="plain",just="left",family="sans")
    grid::grid.text(s,u(x),u(y),just=just,gp=g(fontfamily=family,fontface=face,fontsize=size*k,col=col))
  ln <- function(x,y,x2,y2,col=rule,lwd=.7)
    grid::grid.segments(u(x),u(y),u(x2),u(y2),gp=g(col=col,lwd=lwd))
  rc <- function(x,y,w,h,fill,border=NA,lwd=.45)
    grid::grid.rect(u(x),u(y),pt(w),pt(h),gp=g(fill=fill,col=border,lwd=lwd))
  tx(heading,24,26,15,face="bold",family="serif")
  tx(d$side,
     24,57,15,col=accent,face="bold")
  tx("log2 fold change",534,50,8,muted)
  xx <- seq(536,649,length.out=96)
  rc(xx,64,(xx[2]-xx[1])*1.08,7,ramp(if(up) seq(0,1,length.out=96) else seq(1,0,length.out=96)))
  tx(if(up) "0" else sprintf("%.2f",-d$bound),534,77,7.5,muted)
  tx(if(up) sprintf("%.2f",d$bound) else "0",651,77,7.5,muted,just="right")
  ln(24,92,660,92)
  offset <- (j-1L)*135L
  if (!length(d$genes)) tx("No significant mouse DEGs in this direction.",24,157,12)
  for (b in 0:2) {
    first <- offset+b*45L+1L
    if (first>length(d$genes)) break
    ids <- seq.int(first,min(length(d$genes),first+44L))
    left <- 24+b*215; spacing <- min(24,103/length(d$cts))
    x <- left+(seq_along(d$cts)-.5)*spacing; gx <- left+spacing*length(d$cts)+6
    tx(sprintf("Genes %d-%d",first,tail(ids,1)),left,109,9,muted,face="bold")
    tx(d$cts,x,130,7.8,muted,face="bold",just="centre")
    tx("Gene",gx,130,8,muted,face="bold")
    y <- 147+(seq_along(ids)-1)*12.0
    for (i in seq_along(d$cts)) {
      v <- d$vals[ids,i]; ok <- is.finite(v); fill <- rep("white",length(ids))
      fill[ok] <- ramp(abs(v[ok])/d$bound)
      rc(x[i],y,spacing,12,fill,dimcol)
    }
    gp <- g(fontfamily="sans",fontsize=8.4*k)
    gw <- max(grid::convertWidth(grid::grobWidth(grid::textGrob(d$genes[ids],gp=gp)),"bigpts",valueOnly=TRUE))
    fs <- 8.4*min(1,(left+207-gx)/max(gw,1))
    if (fs*k<6.5) stop("Gene label too long for the page: increase the S4 block width.")
    tx(d$genes[ids],gx,y,fs)
  }
  ln(24,704,660,704)
}

s4_pdf <- function(path,which_pages,draw) {
  grDevices::cairo_pdf(path,width=9.5,height=10.25,onefile=TRUE,family="sans",bg="white")
  d <- grDevices::dev.cur(); on.exit(if (d %in% grDevices::dev.list()) grDevices::dev.off(d))
  for (n in which_pages) {grid::grid.newpage(); draw(n)}
  grDevices::dev.off(d)
}
s4_png <- function(path, draw) {
  ragg::agg_png(path,width=9.5,height=10.25,units="in",res=fig_dpi(),background="white")
  d <- grDevices::dev.cur(); on.exit(if(d %in% grDevices::dev.list()) grDevices::dev.off(d))
  grid::grid.newpage(); draw(); grDevices::dev.off(d)
}
s4_tiffs <- function(out,files) {
  if (length(files)==1L) {
    if(!file.copy(files,out)) stop("Cannot publish panel TIFF: ",out)
  } else {
    cp <- Sys.which("tiffcp")
    status <- if(nzchar(cp)) system2(cp,shQuote(c(files,out))) else {
      py <- Sys.which("python3")
      if(!nzchar(py)) stop("S4 multipage TIFF needs either tiffcp or python3 (no Python packages required).")
      script <- tempfile("s4-join-tiff-",fileext=".py")
      on.exit(unlink(script),add=TRUE)
      writeLines(c(
        "#!/usr/bin/env python3",
        "\"\"\"Join single-page classic strip/tile TIFFs from ragg without re-encoding pixels.\"\"\"",
        "import os",
        "import struct",
        "import sys",
        "",
        "",
        "def append_page(stream, name, byte_order, previous_next):",
        "    with open(name, \"rb\") as src:",
        "        data = bytearray(src.read())",
        "    order = {b\"II\": \"<\", b\"MM\": \">\"}.get(bytes(data[:2]))",
        "    if not order or (byte_order and byte_order != order):",
        "        raise ValueError(\"inconsistent TIFF byte order\")",
        "    sizes = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1,",
        "             8: 2, 9: 4, 10: 8, 11: 4, 12: 8}",
        "    get = lambda code, off: struct.unpack_from(order + code, data, off)[0]",
        "    put = lambda code, off, val: struct.pack_into(order + code, data, off, val)",
        "    if get(\"H\", 2) != 42:",
        "        raise ValueError(\"expected classic TIFF (not BigTIFF)\")",
        "    if stream.tell() % 2:",
        "        stream.write(b\"\\0\")",
        "    base = stream.tell()",
        "    main = get(\"I\", 4)",
        "    n = get(\"H\", main)",
        "    next_loc = main + 2 + 12*n",
        "    if get(\"I\", next_loc):",
        "        raise ValueError(\"expected a single-page TIFF\")",
        "    for i in range(n):",
        "        at = main + 2 + 12*i",
        "        tag, typ, cnt = struct.unpack_from(order + \"HHI\", data, at)",
        "        if typ not in sizes or tag in (288, 330, 34665, 34853, 40965, 513, 519, 520, 521):",
        "            raise ValueError(\"unsupported nested TIFF pointer/type: %d/%d\" % (tag, typ))",
        "        slot = at + 8",
        "        pos = get(\"I\", slot) if cnt*sizes[typ] > 4 else slot",
        "        if pos + cnt*sizes[typ] > len(data):",
        "            raise ValueError(\"invalid TIFF field location\")",
        "        if tag in (273, 324):  # StripOffsets / TileOffsets",
        "            if typ not in (3, 4):",
        "                raise ValueError(\"unexpected offset data type\")",
        "            fmt = \"H\" if typ == 3 else \"I\"",
        "            offsets = [base + get(fmt, pos+k*sizes[typ]) for k in range(cnt)]",
        "            put(\"H\", at + 2, 4)",
        "            if cnt == 1:",
        "                put(\"I\", slot, offsets[0])",
        "            else:",
        "                if len(data) % 2:",
        "                    data.append(0)",
        "                put(\"I\", slot, base+len(data))",
        "                data.extend(struct.pack(order + \"I\"*cnt, *offsets))",
        "        elif cnt*sizes[typ] > 4:",
        "            put(\"I\", slot, base+pos)",
        "    if base+len(data) >= 2**32:",
        "        raise ValueError(\"joined file exceeds classic TIFF size limit\")",
        "    stream.write(data)",
        "    if previous_next is not None:",
        "        stream.seek(previous_next)",
        "        stream.write(struct.pack(order+\"I\", base+main))",
        "        stream.seek(0, 2)",
        "    return order, base+next_loc",
        "",
        "",
        "def main():",
        "    if len(sys.argv) < 3:",
        "        raise SystemExit(\"usage: s4_join_tiff.py OUTPUT INPUT [INPUT ...]\")",
        "    # Stage is private and newly created. Do not clobber a previous partial file.",
        "    dest, sources = sys.argv[1], sys.argv[2:]",
        "    order = previous = None",
        "    with open(dest, \"xb\") as out:",
        "        for path in sources:",
        "            order, previous = append_page(out, path, order, previous)",
        "    return os.path.getsize(dest)",
        "",
        "",
        "if __name__ == \"__main__\":",
        "    main()"
      ),script,useBytes=TRUE)
      system2(py,shQuote(c(script,out,files)))
    }
    if (status!=0L || !file.exists(out)) stop("Could not assemble multipage TIFF: ",out)
  }
}

# Commit only this renderer's files and remove stale pages from earlier runs.
# Preserve unrelated files and restore all previous managed files on error.
s4_publish <- function(stage,dest) {
  lock <- paste0(dest,".publish-lock")
  if(!dir.create(lock,showWarnings=FALSE)) stop("Cannot lock S4 destination: ",lock)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  link <- function(p) {z <- Sys.readlink(p); !is.na(z) & nzchar(z)}
  fixed <- c("figureS4.pdf","figureS4.tiff","title.txt","status.tsv",
             file.path("panels",as.vector(outer(c("figureS4_A","figureS4_B"),
                       c(".pdf",".tiff","_tiles.tsv","_all_genes.pdf"),paste0))))
  valid <- function(x) x %in% fixed | grepl("^pages/figureS4_p[0-9]+[.](tiff|png)$",x)
  fresh <- list.files(stage,recursive=TRUE)
  if(!all(valid(fresh))) stop("Unexpected staged file")
  if(any(link(c(dest,file.path(dest,c("panels","pages")))))) stop("S4 destination must not be symlinked.")
  if(!dir.exists(dest)) {
    if(!file.rename(stage,dest)) stop("Cannot publish ",dest)
    return(invisible(TRUE))
  }
  for (sub in c("panels","pages")) {
    d <- file.path(dest,sub)
    if(!dir.exists(d) && !dir.create(d)) stop("Cannot create ",d)
  }
  pg <- list.files(file.path(dest,"pages"),pattern="^figureS4_p[0-9]+[.](tiff|png)$")
  rel <- unique(c(fresh,fixed,if(length(pg)) file.path("pages",pg)))
  target <- file.path(dest,rel)
  if(any(dir.exists(target) | link(target))) stop("Unsafe managed target in ",dest)
  old <- tempfile(".figureS4-backup-",tmpdir=dirname(dest)); if(!dir.create(old)) stop("Cannot back up old S4")
  moved <- saved <- integer(); done <- FALSE
  on.exit({
    ok <- TRUE
    if(!done) {
      if(length(moved)) ok <- unlink(target[moved])==0L
      for(i in rev(saved)) if(!file.rename(file.path(old,as.character(i)),target[i])) ok <- FALSE
    }
    if(ok) unlink(old,recursive=TRUE) else warning("Rollback incomplete; originals retained in ",old)
  },add=TRUE)
  for(i in which(file.exists(target))) {
    if(!file.rename(target[i],file.path(old,as.character(i)))) stop("Cannot preserve ",target[i])
    saved <- c(saved,i)
  }
  for(i in which(rel %in% fresh)) {
    if(!file.rename(file.path(stage,rel[i]),target[i])) stop("Cannot install ",target[i])
    moved <- c(moved,i)
  }
  done <- TRUE
}

s4_render <- function(id,title,panels,allow_override=FALSE) {
  stopifnot(id=="figureS4",identical(names(panels),c("A","B")),identical(allow_override,FALSE))
  if(!capabilities("cairo") || !requireNamespace("ragg",quietly=TRUE)) stop("S4 requires Cairo PDF and ragg.")
  base <- fig_output_root(); dir.create(base,recursive=TRUE,showWarnings=FALSE)
  stage <- tempfile(".figureS4-stage-",tmpdir=base)
  if(!dir.create(stage)) stop("Cannot create S4 staging directory.")
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  pdir <- file.path(stage,"panels"); dir.create(pdir)
  pages <- file.path(stage,"pages"); dir.create(pages)
  heading <- paste0("Supplementary Figure 4. ",title)
  data <- lapply(names(panels),function(k) s4_panel(panels[[k]],k)); names(data) <- names(panels)
  np <- vapply(data,function(x) as.integer(x$np),integer(1))
  side <- rep(names(data),np); j <- sequence(np)
  draw <- function(n) s4_draw(data[[side[n]]],j[n],heading,n,length(side))
  for(k in names(data)) {
    ix <- which(side==k)
    data[[k]]$tiles$figure_page <- data[[k]]$tiles$panel_page+ix[1L]-1L
    utils::write.table(data[[k]]$tiles,file.path(pdir,paste0(id,"_",k,"_tiles.tsv")),sep="\t",row.names=FALSE,na="NA")
    s4_pdf(file.path(pdir,paste0(id,"_",k,".pdf")),ix,draw)
  }
  s4_pdf(file.path(stage,paste0(id,".pdf")),seq_along(side),draw)
  stems <- file.path(pages,sprintf("figureS4_p%02d",seq_along(side)))
  for(n in seq_along(side)) {
    message("Rendering S4 page ",n,"/",length(side)," (",side[n],")")
    fig_device(paste0(stems[n],".tiff"),9.5,10.25,function() draw(n))
    s4_png(paste0(stems[n],".png"),function() draw(n))
  }
  tiffs <- paste0(stems,".tiff")
  for(k in names(data)) s4_tiffs(file.path(pdir,paste0(id,"_",k,".tiff")),tiffs[side==k])
  s4_tiffs(file.path(stage,paste0(id,".tiff")),tiffs)
  writeLines(heading,file.path(stage,"title.txt"))
  status <- data.frame(panel=names(panels),status="ready",source="revision code",message="")
  utils::write.table(status,file.path(stage,"status.tsv"),sep="\t",row.names=FALSE)
  s4_publish(stage,file.path(base,id))
  message("Published ",length(side),"-page Supplementary Figure 4: ",file.path(base,id))
  invisible(TRUE)
}
# ---- End s4_pages ----
# This entry point uses a paginated renderer rather than thinning gene labels.
render_figure <- s4_render
render_figure("figureS4", "Up- and downregulated mouse DEGs by cell type", list(
  A=function() dall_mouse("up"), B=function() dall_mouse("down")
), allow_override=FALSE)
