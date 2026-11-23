# Standalone figure script. From codes/: Rscript figure_scripts/figure7.R
# Compare identical EC-to-MG edges using each batch's own fitted probabilities.
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figure7.R"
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
# ---- cci_panels ----
# Replot revision CellChat estimates, separately by batch. No inference is rerun here.
# The screening RDS is written by codes/10_cci/cci_selected_pathway.R, called by cci.R.
cci_root <- Sys.getenv("CCI_DIR", "plots/cci")
cci_cache <- new.env(parent=emptyenv())
cci_palette <- c("#5e4fa2", "#3288bd", "#66c2a5", "#e6f598", "#fee08b", "#f46d43", "#9e0142")

cci_run <- function(batch) {
  if (!batch %in% c("batch1","batch2")) stop("Expected batch1 or batch2.")
  if (is.null(cci_cache[[batch]])) {
    x <- readRDS(need(file.path(cci_root, batch, "screening_results.rds")))
    if (!all(c("settings","screens") %in% names(x)) ||
        !all(c("EC_to_MG","MG_to_EC") %in% names(x$screens))) stop("Invalid screening_results.rds for ", batch)
    cci_cache[[batch]] <- x
  }
  cci_cache[[batch]]
}

cci_data <- function(batch, direction, overview=FALSE) {
  stopifnot(batch %in% c("batch1","batch2"),direction %in% c("EC_to_MG","MG_to_EC"))
  batches <- if(overview) batch else c("batch1","batch2")
  runs <- stats::setNames(lapply(batches,cci_run),batches)
  settings <- lapply(runs,`[[`,"settings"); cfg <- settings[[1L]]
  required <- c("ec","mg","p_cutoff","fold_cutoff","min_mg")
  for (s in settings) {
    if (!all(required %in% names(s))) stop("Missing screening settings.")
    for (k in setdiff(required,"mg")) if (!isTRUE(all.equal(s[[k]],cfg[[k]],check.attributes=FALSE)))
      stop("Incompatible screening settings: ",k)
    if (!setequal(s$mg,cfg$mg)) stop("MG subtype labels differ between batches.")
  }
  ec <- as.character(cfg$ec); mg <- as.character(cfg$mg); cut <- cfg$p_cutoff
  stopifnot(identical(ec,c("EC_i","EC_o")),length(mg)>0L,!anyDuplicated(c(ec,mg)),length(cut)==1L,is.finite(cut),cut>0,cut<1)
  lab <- c("interaction_name","interaction_name_2","pathway_name")
  cols <- c(lab,"MG","prob_EC_i","prob_EC_o","p_EC_i","p_EC_o","pattern","support_i","support_o")
  screens <- lapply(runs,function(r) r$screens[[direction]])
  for (scr in screens) {
    stopifnot(all(cols %in% names(scr$details)),all(c(lab,"n_MG_support_i","n_MG_support_o","selected") %in% names(scr$lr)),
              !anyNA(scr$details$interaction_name),!anyNA(scr$lr$interaction_name),
              !anyDuplicated(scr$details[c("interaction_name","MG")]),!anyDuplicated(scr$lr$interaction_name))
  }
  selected <- lapply(screens,function(scr) scr$lr[scr$lr$selected %in% TRUE,,drop=FALSE])
  ann <- if(overview) unique(screens[[batch]]$details[lab]) else {
    ids <- intersect(as.character(selected$batch1$interaction_name),as.character(selected$batch2$interaction_name))
    a <- selected$batch1[match(ids,selected$batch1$interaction_name),,drop=FALSE]
    b <- selected$batch2[match(ids,selected$batch2$interaction_name),,drop=FALSE]
    if (anyNA(c(a$pathway_name,b$pathway_name)) || !identical(as.character(a$pathway_name),as.character(b$pathway_name)))
      stop("Pathway annotations for shared LR IDs differ between batches.")
    a[lab]
  }
  ann[] <- lapply(ann,as.character); stopifnot(!anyDuplicated(ann$interaction_name))
  ann <- ann[order(ann$pathway_name,ann$interaction_name),,drop=FALSE]
  grid <- expand.grid(id=ann$interaction_name,MG=mg,EC=ec,stringsAsFactors=FALSE,KEEP.OUT.ATTRS=FALSE)
  grid$direction <- rep(direction,nrow(grid)); grid$pathway <- ann$pathway_name[match(grid$id,ann$interaction_name)]
  grid$label <- ann$interaction_name_2[match(grid$id,ann$interaction_name)]
  grid$source <- if(direction=="EC_to_MG") grid$EC else grid$MG
  grid$target <- if(direction=="EC_to_MG") grid$MG else grid$EC
  grid$pair <- if(nrow(grid)) paste(grid$source,grid$target,sep=" -> ") else character()
  extract <- function(scr) {
    d <- scr$details
    j <- if(nrow(grid)) match(paste(grid$id,grid$MG,sep="\r"),paste(d$interaction_name,d$MG,sep="\r")) else integer()
    if (anyNA(j)) stop("Incomplete LR-by-MG table in a screening result; cannot treat missing rows as no detection.")
    choose <- function(a,b) {v <- a[j]; take <- grid$EC==ec[2]; v[take] <- b[j[take]]; v}
    p <- as.numeric(choose(d$p_EC_i,d$p_EC_o)); prob <- as.numeric(choose(d$prob_EC_i,d$prob_EC_o))
    data.frame(prob=prob,p=p,detected=is.finite(prob)&is.finite(p)&prob>0&p<cut,
               screen_supports_this_EC=as.logical(choose(d$support_i,d$support_o)),pattern=as.character(d$pattern[j]),stringsAsFactors=FALSE)
  }
  scores <- lapply(screens,extract)
  keep <- if(overview) scores[[batch]]$detected else scores$batch1$detected & scores$batch2$detected
  if (!overview) {
    out <- getOption("FIG_ACTIVE_RUN_DIR")
    if (!is.null(out)) {
      audit <- grid
      for (b in batches) audit <- cbind(audit,stats::setNames(scores[[b]],paste0(b,"_",names(scores[[b]]))))
      audit$shown_in_both_batches <- keep
      utils::write.csv(audit,file.path(out,paste0(direction,"_shared_edge_audit.csv")),row.names=FALSE,na="NA")
      # Record the selection denominator: union of directional LR IDs passing at least one batch's screen.
      ids <- sort(union(as.character(selected$batch1$interaction_name),as.character(selected$batch2$interaction_name)))
      lr <- data.frame(direction=rep(direction,length(ids)),id=ids,stringsAsFactors=FALSE)
      for (b in batches) {
        t <- selected[[b]]; j <- match(ids,t$interaction_name); lr[[paste0(b,"_selected")]] <- !is.na(j)
        lr[[paste0(b,"_n_support_EC_i")]] <- t$n_MG_support_i[j]; lr[[paste0(b,"_n_support_EC_o")]] <- t$n_MG_support_o[j]
      }
      lr$selected_in_both <- lr$batch1_selected & lr$batch2_selected
      lr$same_EC_state_supported_in_both <- (lr$batch1_n_support_EC_i>=cfg$min_mg & lr$batch2_n_support_EC_i>=cfg$min_mg) |
        (lr$batch1_n_support_EC_o>=cfg$min_mg & lr$batch2_n_support_EC_o>=cfg$min_mg)
      lr$n_shared_directed_edges <- tabulate(match(grid$id[keep],lr$id),nbins=nrow(lr))
      utils::write.csv(lr,file.path(out,paste0(direction,"_LR_screen_audit.csv")),row.names=FALSE,na="NA")
    }
  }
  z <- cbind(grid,scores[[batch]][c("prob","p")]); z <- z[keep,,drop=FALSE]
  ann <- ann[ann$interaction_name %in% z$id,,drop=FALSE]
  if(overview) ann <- ann[order(ann$interaction_name_2,decreasing=TRUE),,drop=FALSE]
  xo <- if (direction=="EC_to_MG") unlist(lapply(ec,function(e) paste(e,mg,sep=" -> "))) else unlist(lapply(mg,function(m) paste(m,ec,sep=" -> ")))
  colour_max <- if(any(keep)) max(unlist(lapply(scores,function(s) s$prob[keep]),use.names=FALSE)) else 1
  mode <- if(overview) "all detected" else "shared edges"
  list(z=z,ann=ann,xo=xo,cutoff=cut,direction=direction,mode=mode,batch=batch,groups=c(ec,mg),colour_max=colour_max)
}

cci_batch_title <- function(direction,batch) {
  paste(gsub("_"," ",direction,fixed=TRUE),"|",switch(batch,batch1="Batch 1",batch2="Batch 2",stop("Invalid batch.")))
}

cci_title_style <- function() ggplot2::theme(plot.title.position="plot",
  plot.title=ggplot2::element_text(family="sans",face="plain",colour="black",size=12,hjust=0,
                                   margin=ggplot2::margin(b=5)))

# Keep the original probability range. Change only the guide dimensions and tick labels.
cci_prob_scale <- function(upper,width_mm) {
  stopifnot(length(upper)==1L,is.finite(upper),upper>0)
  ticks <- c(0,upper/2,upper)
  w <- grid::unit(width_mm,"mm"); h <- grid::unit(3.5,"mm")
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    guide <- ggplot2::guide_colourbar(direction="horizontal",theme=ggplot2::theme(
      legend.key.width=w,legend.key.height=h,legend.title.position="top",legend.text.position="bottom",
      legend.title=ggplot2::element_text(hjust=.5)))
  } else {
    guide <- ggplot2::guide_colourbar(direction="horizontal",barwidth=w,barheight=h,
      title.position="top",title.hjust=.5,label.position="bottom")
  }
  ggplot2::scale_colour_gradientn(colours=cci_palette,limits=c(0,upper),breaks=ticks,
    labels=trimws(formatC(ticks,format="g",digits=3,decimal.mark=".")),name="Comm. prob.",guide=guide)
}

cci_bubble <- function(x, colour_max=NULL, dense=FALSE, title=NULL) {
  if (is.null(title)) title <- cci_batch_title(x$direction,x$batch)
  ann <- x$ann; z <- x$z
  if (!nrow(ann)) return(ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,
    label=if(dense) "No detected LR edges" else "No shared LR edges passed the criteria",size=3.5)+ggplot2::ggtitle(title)+ggplot2::theme_void()+cci_title_style())
  labs <- stats::setNames(as.character(ann$interaction_name_2),ann$interaction_name)
  z$pathway <- factor(ann$pathway_name[match(z$id,ann$interaction_name)],levels=unique(ann$pathway_name))
  z$id <- factor(z$id,levels=rev(ann$interaction_name))
  scaff <- data.frame(pair=x$xo[1],id=factor(ann$interaction_name,levels=levels(z$id)),
                      pathway=factor(ann$pathway_name,levels=levels(z$pathway)))
  if (is.null(colour_max)) colour_max <- x$colour_max
  p <- ggplot2::ggplot(z,ggplot2::aes(pair,id))+
    ggplot2::geom_blank(data=scaff,ggplot2::aes(pair,id),inherit.aes=FALSE)+
    ggplot2::geom_point(ggplot2::aes(colour=prob),size=if(dense) 1.5 else 2.2)+
    ggplot2::scale_x_discrete(limits=x$xo,drop=FALSE)+ggplot2::scale_y_discrete(labels=labs)+
    cci_prob_scale(colour_max,48)+ggplot2::labs(x=NULL,y=NULL,title=title)+
    ggplot2::theme_bw(base_size=if(dense) 9 else 10)+
    ggplot2::theme(axis.text=ggplot2::element_text(colour="black"),axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=.5),
      axis.text.y=ggplot2::element_text(size=if(dense) 8 else 9),strip.text.y=ggplot2::element_text(angle=-90),
      strip.background=ggplot2::element_blank(),panel.grid.minor=ggplot2::element_blank(),
      panel.spacing.y=grid::unit(.22,"lines"),legend.position="top",plot.margin=ggplot2::margin(4,4,4,4))+
    cci_title_style()
  if (!dense) p <- p+ggplot2::facet_grid(pathway~.,space="free_y",scales="free_y")
  p
}

cci_overview_data <- function(direction) {
  batches <- c("batch1","batch2")
  runs <- stats::setNames(lapply(batches,cci_data,direction=direction,overview=TRUE),batches)
  if (!setequal(runs[[1]]$xo,runs[[2]]$xo)) stop("The batch overviews have incompatible EC or MG group labels.")
  ann <- unique(do.call(rbind,lapply(runs,`[[`,"ann")))
  if (anyDuplicated(ann$interaction_name)) stop("Annotations for the same LR ID differ between the batch overviews.")
  ann <- ann[order(ann$interaction_name_2,ann$interaction_name,decreasing=TRUE),,drop=FALSE]
  edges <- lapply(batches,function(b) {
    z <- runs[[b]]$z
    z$batch <- rep(b,nrow(z))
    z
  })
  z <- do.call(rbind,edges)
  list(z=z,ann=ann,xo=runs[[1]]$xo,cuts=vapply(runs,`[[`,numeric(1),"cutoff"),
       colour_max=if(nrow(z)) max(z$prob) else 1)
}

cci_overview <- function(direction) {
  x <- cci_overview_data(direction); z <- x$z; ann <- x$ann; batches <- names(x$cuts)
  out <- getOption("FIG_ACTIVE_RUN_DIR")
  if (!is.null(out)) for (b in batches) utils::write.csv(z[z$batch==b,,drop=FALSE],
    file.path(out,paste0(b,"_",direction,"_all_detected.csv")),row.names=FALSE)
  title <- gsub("_"," ",direction,fixed=TRUE)
  if (!nrow(ann)) return(ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,
    label="No LR edges detected in either batch",size=4)+ggplot2::theme_void()+ggplot2::ggtitle(title))
  ids <- rev(ann$interaction_name); label <- stats::setNames(ann$interaction_name_2,ann$interaction_name)
  z$batch <- factor(z$batch,levels=batches); z$id <- factor(z$id,levels=ids)
  counts <- table(z$batch); heads <- stats::setNames(paste0("Batch ",seq_along(batches),"  |  ",
    as.integer(counts)," detected edges"),batches)
  ggplot2::ggplot(z,ggplot2::aes(pair,id))+
    ggplot2::geom_point(ggplot2::aes(colour=prob),size=2.05)+
    ggplot2::facet_grid(.~batch,drop=FALSE,labeller=ggplot2::labeller(batch=heads))+
    ggplot2::scale_x_discrete(limits=x$xo,drop=FALSE)+ggplot2::scale_y_discrete(limits=ids,labels=label)+
    cci_prob_scale(x$colour_max,72)+
    ggplot2::labs(x=NULL,y=NULL,title=title)+ggplot2::theme_bw(base_size=10)+
    ggplot2::theme(axis.text=ggplot2::element_text(colour="black",size=8.5),
      axis.text.x=ggplot2::element_text(angle=90,hjust=1,vjust=.5),strip.text=ggplot2::element_text(face="bold"),
      legend.position="top",legend.key.height=grid::unit(3,"mm"),panel.spacing.x=grid::unit(5,"mm"),
      panel.grid.minor=ggplot2::element_blank(),plot.margin=ggplot2::margin(4,4,4,4))
}

cci_shared_matrix <- function(obj,path) {
  groups <- obj$groups
  mat <- matrix(0,length(groups),length(groups),dimnames=list(groups,groups))
  z <- obj$z[obj$z$pathway==path,,drop=FALSE]
  if(nrow(z)) {
    edges <- stats::aggregate(prob~source+target,data=z,FUN=sum)
    mat[cbind(match(edges$source,groups),match(edges$target,groups))] <- edges$prob
  }
  mat
}

# Keep isolated groups on the ring without adding artificial weights or edges.
cci_chord_geometry <- function(m) {
  pal <- c(EC_i="#FF9900",EC_o="#FF69B4",M0="#FF0000","M0/1"="#008BC4","M0/2"="#00C43B",M1="#AB4CB3")
  if (!is.matrix(m) || !identical(rownames(m),colnames(m)) || !all(rownames(m) %in% names(pal)) ||
      !all(c("EC_i","EC_o") %in% rownames(m)) || any(!is.finite(m)) || any(m<0)) stop("Invalid directed chord matrix.")
  ord <- intersect(c("EC_o","M0","M0/1","M0/2","M1","EC_i"),rownames(m)); m <- m[ord,ord,drop=FALSE]
  load <- rowSums(m)+colSums(m)
  # A minimum display sector leaves room for labels. Only positive entries create a ribbon.
  capacity <- pmax(load,if(any(load>0)) max(load)*.15 else 1)
  gap <- 4*pi/180; unit <- (2*pi-gap*length(ord))/sum(capacity)
  start <- pi/2-c(0,head(cumsum(capacity*unit+gap),-1L)); end <- start-capacity*unit
  cursor <- (capacity-load)/2
  point <- function(theta,r) cbind(x=r*cos(theta),y=r*sin(theta))
  arcs <- function(a,b,r) point(seq(a,b,length.out=max(5,ceiling(abs(a-b)*24))),r)
  sectors <- do.call(rbind,lapply(seq_along(ord),function(i) {
    v <- rbind(arcs(start[i],end[i],1),arcs(end[i],start[i],.94))
    data.frame(x=v[,1],y=v[,2],group=ord[i],active=load[i]>0)
  }))
  centers <- point((start+end)/2,1.065)
  labels <- data.frame(group=ord,x=centers[,1],y=centers[,2],hjust=ifelse(abs(centers[,1])<.1,.5,ifelse(centers[,1]>0,0,1)))
  take <- function(i,v) { p <- start[i]-cursor[i]*unit; cursor[i] <<- cursor[i]+v; c(p,p-v*unit) }
  # The two sides of a ribbon curve to the receiver, leaving all other sectors empty.
  curve <- function(a,b) {
    t <- seq(0,1,length.out=35); from <- point(a,.94); to <- point(b,.94)
    cbind(x=(1-t)^2*from[1]+t^2*to[1],y=(1-t)^2*from[2]+t^2*to[2])
  }
  idx <- which(m>0,arr.ind=TRUE)
  paths <- lapply(seq_len(nrow(idx)),function(k) {
    i <- idx[k,1]; j <- idx[k,2]; w <- m[i,j]; src <- take(i,w); tgt <- take(j,w)
    v <- rbind(arcs(src[1],src[2],.94),curve(src[2],tgt[1]),arcs(tgt[1],tgt[2],.94),curve(tgt[2],src[1]))
    data.frame(x=v[,1],y=v[,2],ribbon=k,source=ord[i],target=ord[j],weight=w)
  })
  list(sectors=sectors,labels=labels,ribbons=if(length(paths)) do.call(rbind,paths) else
    data.frame(x=numeric(),y=numeric(),ribbon=integer(),source=character(),target=character(),weight=numeric()),colours=pal)
}

cci_chord <- function(m,path) {
  g <- cci_chord_geometry(m)
  ggplot2::ggplot()+
    ggplot2::geom_polygon(data=g$ribbons,ggplot2::aes(x,y,group=ribbon,fill=source),alpha=.57,colour=NA)+
    ggplot2::geom_polygon(data=g$sectors,ggplot2::aes(x,y,group=group,fill=group,alpha=active),colour=NA)+
    ggplot2::geom_text(data=g$labels,ggplot2::aes(x,y,label=group,hjust=hjust),size=3)+
    ggplot2::scale_fill_manual(values=g$colours,guide="none")+
    ggplot2::scale_alpha_manual(values=c("TRUE"=1,"FALSE"=.38),guide="none")+
    ggplot2::coord_fixed(xlim=c(-1.58,1.58),ylim=c(-1.21,1.21),expand=FALSE)+
    ggplot2::theme_void()+ggplot2::labs(title=path)+
    ggplot2::theme(plot.title=ggplot2::element_text(size=10,face="bold",hjust=.5),plot.margin=ggplot2::margin(2,2,2,2))
}

cci_panel <- function(batch, direction, kind) {
  obj <- cci_data(batch,direction)
  if (kind=="bubble") return(cci_bubble(obj))
  if (kind!="chord") stop("Unknown CCI display: ",kind)
  paths <- unique(as.character(obj$ann$pathway_name))
  title <- cci_batch_title(direction,batch)
  if (!length(paths)) return(ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,label="No pathways with shared LR edges",size=4)+
    ggplot2::theme_void()+ggplot2::ggtitle(title)+cci_title_style())
  ps <- lapply(paths,function(path) cci_chord(cci_shared_matrix(obj,path),path))
  body <- cowplot::plot_grid(plotlist=ps,ncol=min(2,length(ps)))
  cowplot::ggdraw(body)+ggplot2::labs(title=title)+
    ggplot2::theme(plot.margin=ggplot2::margin(4,4,4,4))+cci_title_style()
}

# Expand the physical figure only as needed; a long LR list must not be silently truncated.
cci_resize_for_data <- function(layout,supplement=FALSE) {
  h <- tryCatch({
    if (supplement) {
      vapply(c("EC_to_MG","MG_to_EC"),function(dr) 140+14*nrow(cci_overview_data(dr)$ann),numeric(1))
    } else {
      x <- cci_data("batch1","EC_to_MG")
      rep(max(140+14*nrow(x$ann)+6*length(unique(x$ann$pathway_name)),
        80+168*ceiling(length(unique(x$ann$pathway_name))/2)),2)
    }
  },error=function(e) NULL) # Panel factories report missing/invalid inputs in status.tsv.
  if (is.null(h)) return(layout)
  rows <- if (supplement) list("A","B") else list(c("A","B"),c("C","D"))
  delta <- 0
  for (i in seq_along(rows)) {
    r <- rows[[i]]; original <- layout$cells[r,,drop=FALSE]
    extra <- max(0,h[i]-(max(original[,4])-min(original[,2])))
    layout$cells[r,2] <- original[,2]+delta; layout$cells[r,4] <- original[,4]+delta+extra
    delta <- delta+extra
  }
  layout$frame[4] <- layout$frame[4]+delta
  layout
}

cci_export_batch_chords <- function() {
  folder <- fig_new_dir(fig_output_root(),"figureS6_networks")
  for (b in c("batch1","batch2")) {
    obj <- cci_data(b,"EC_to_MG",overview=TRUE)
    dest <- file.path(folder,b); dir.create(dest)
    utils::write.csv(obj$z,file.path(dest,"detected_EC_to_MG_edges.csv"),row.names=FALSE)
    paths <- sort(unique(as.character(obj$z$pathway)))
    for (i in seq_along(paths)) {
      nm <- sprintf("%03d_%s",i,gsub("[^[:alnum:]_.-]","_",paths[i]))
      p <- cci_chord(cci_shared_matrix(obj,paths[i]),paste(b,"| EC to MG |",paths[i]))
      fig_save_pair(dest,nm,4.2,3.7,function() fig_text_context(grid::grid.draw(fig_grob(p))))
    }
    message(b,": ",length(paths)," independent EC to MG networks exported.")
  }
  message("OPTIONAL NETWORKS: ",folder)
  invisible(folder)
}
# ---- End cci_panels ----
fig_layouts$figure7 <- cci_resize_for_data(fig_layouts$figure7)
complete <- render_figure("figure7", "Shared endothelial-to-microglial signaling by batch", list(
  A=function() cci_panel("batch1","EC_to_MG","bubble"),
  B=function() cci_panel("batch1","EC_to_MG","chord"),
  C=function() cci_panel("batch2","EC_to_MG","bubble"),
  D=function() cci_panel("batch2","EC_to_MG","chord")),allow_override=FALSE)
if (!isTRUE(complete)) stop("Figure 7 is incomplete; see status.tsv.",call.=FALSE)
