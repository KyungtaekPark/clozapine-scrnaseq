# Standalone: R4 --vanilla --slave -f figure_scripts/figureS5.R
# Fine-cluster panels carried forward from the previous Figure 4 A/B/E/F.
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
fig_boxes <- function(frame, cells, tags=TRUE, tag_size=14, title_size=14) {
  cells <- matrix(cells,ncol=4,byrow=TRUE,dimnames=list(LETTERS[seq_len(length(cells)/4)],NULL))
  list(frame=frame, cells=cells, tags=tags, tag_size=tag_size, title_size=title_size)
}
# Use the same physical size for the panels as in the predecessor; remove its middle row.
fig_layouts <- list(figureS5=fig_boxes(c(0,0,722,812),
  c(10,8,310,304, 322,8,712,304, 10,312,271,802, 283,312,712,802),tag_size=14))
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
library(ggplot2)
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
mg_clusters <- c("2","1","14","3","6")
mg_dir <- file.path("results","deg_pseudobulk","mg","limma_voom")
mg_hdir <- file.path(mg_dir, "pathway_enrichment", "hallmark_gsea")
mg_theme <- function(base=8) theme_classic(base_size=base) + theme(
  text=element_text(family="sans", colour="black"), axis.text=element_text(colour="black"),
  plot.margin=margin(2,2,2,2), legend.title=element_text(size=rel(.8)), legend.text=element_text(size=rel(.75)))
mg_req <- function(df, cols) {
  missing <- setdiff(cols, names(df)); if (length(missing)) stop("Missing columns: ", paste(missing,collapse=", "))
  df
}
mg_file <- function(rel) {
  candidates <- fig_checkpoint_paths(rel)
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) stop("Missing revised Seurat object: ", rel, ". Set FIG_DATA_ROOT.")
  hit[1]
}
mg_obj <- local({
  cache <- new.env(parent=emptyenv())
  function(type) {
    if (!exists(type, cache, inherits=FALSE)) {
      path <- if (type=="full") mg_file("04_batchcorrection/schizo_merge_afbc.rds") else if (nzchar(Sys.getenv("MG_RDS"))) need(Sys.getenv("MG_RDS")) else mg_file("05_subcelltype/schizo_merge_afbc_MG_add_pseudotime.rds")
      assign(type, readRDS(path), cache)
    }
    get(type, cache, inherits=FALSE)
  }
})
mg_axis <- function() mg_theme() + theme(axis.text=element_blank(), axis.ticks=element_blank(), legend.position="none")
mg_global_umap <- function() {
  o <- mg_obj("full")
  Seurat::DimPlot(o, reduction="umap", group.by="COBRA_snn_res.0.5", label=TRUE, label.size=2.6, pt.size=.12, raster=FALSE) +
    labs(title=NULL, x="UMAP 1", y="UMAP 2") + mg_axis()
}
mg_frequency <- function() {
  meta <- mg_req(mg_obj("full")[[]], c("ind","pheno","celltype","COBRA_snn_res.0.5"))
  if (anyNA(meta[,c("ind","pheno","celltype","COBRA_snn_res.0.5")])) stop("Missing cell annotations in the frequency denominator.")
  animal <- unique(data.frame(ind=as.character(meta$ind), pheno=as.character(meta$pheno)))
  if (anyDuplicated(animal$ind) || !all(animal$pheno %in% c("Control","Clozapine"))) stop("Cannot assign one condition to each animal.")
  animal$pheno <- factor(animal$pheno, levels=c("Clozapine","Control"))
  ids <- factor(meta$ind, levels=animal$ind)
  den <- as.numeric(table(ids)); in_mg <- meta$celltype=="MG"
  get_freq <- function(which_cells) as.numeric(table(ids[which_cells]))/den
  df <- do.call(rbind, lapply(c("MG",mg_clusters), function(k) {
    keep <- if (k=="MG") in_mg else in_mg & as.character(meta$COBRA_snn_res.0.5)==k
    transform(animal, cluster=k, freq=get_freq(keep))
  }))
  df$cluster <- factor(df$cluster,levels=c("MG",mg_clusters))
  p <- ggplot(df,aes(pheno,freq,fill=pheno)) + geom_boxplot(width=.62, outlier.size=.45, linewidth=.22) +
    facet_wrap(~cluster,ncol=3,scales="free_y") + scale_fill_manual(values=c(Clozapine="#F8766D",Control="#00BFC4")) +
    labs(x="Group", y="Proportion of all cells", fill=NULL) + mg_theme(7) +
    theme(axis.text.x=element_blank(),strip.background=element_blank(),legend.position="top",legend.key.size=grid::unit(2.2,"mm"))
  # S5B is descriptive, with all cells from that animal as denominator.
  # Figure 4C uses a different denominator and shows its own state-level tests.
  p
}
mg_blank <- function(msg) ggplot() + annotate("text",x=0,y=0,label=msg,size=2.6) + theme_void()
mg_csv <- function(path) read.csv(need(path), stringsAsFactors=FALSE, check.names=FALSE)
mg_mouse_heat <- function(transpose=FALSE) {
  z <- mouse_tests(mg_dir,paste0("cl",mg_clusters),mg_clusters)
  mouse_deg_heat(z,mg_clusters,transpose=transpose)
}
mg_hname <- function(x) tools::toTitleCase(tolower(gsub("_"," ",sub("^HALLMARK_","",x))))
mg_hallmark_data <- function() {
  f <- file.path(mg_hdir,"Hallmark_GSEA_up_fdr_dotplot_data.csv")
  d <- mg_req(mg_csv(f),c("celltype","ID","NES","p.adjust"))
  d$cluster <- sub("^cl","",as.character(d$celltype))
  if (anyNA(d$cluster) || !all(d$cluster %in% mg_clusters) ||
      any(!is.finite(d$NES) | d$NES<=0) || any(!is.finite(d$p.adjust) | d$p.adjust<0 | d$p.adjust>=.05))
    stop("Expected positive NES and FDR < 0.05 for the MG subclusters in ",f)
  if (anyDuplicated(d[c("ID","cluster")])) stop("Duplicate MG subcluster/pathway.")
  d$cluster <- factor(d$cluster,levels=mg_clusters); d$logFDR <- -log10(pmax(d$p.adjust,.Machine$double.xmin)); d
}
s5_pt <- function(size) size/fig_text_scale()
s5_center <- function(g) {
  g <- gtable::gtable_add_cols(g,grid::unit(1,"null"),pos=0L)
  gtable::gtable_add_cols(g,grid::unit(1,"null"),pos=-1L)
}

# Enlarge the existing square panel without changing either coordinate range.
s5_old_side <- 149.926
s5_side <- 240
s5_extra_height <- 100
s5_A <- function() {
  p <- mg_global_umap()
  if (inherits(p,"patchwork")) p <- p[[1L]]
  b <- ggplot_build(p); pars <- b$layout$panel_params[[1L]]
  xr <- pars$x.range; yr <- pars$y.range; k <- s5_side/s5_old_side
  stopifnot(length(xr)==2L,length(yr)==2L,all(is.finite(c(xr,yr))),diff(xr)>0,diff(yr)>0)
  ylim <- mean(yr)+c(-.5,.5)*diff(yr)*(271.691/s5_old_side)
  # Scale the same vector points and cluster labels that Seurat drew; no rerun of UMAP.
  for (i in seq_along(p$layers)) {
    geom <- p$layers[[i]]$geom
    fields <- if (inherits(geom,"GeomPoint")) c("size","stroke") else if (inherits(geom,"GeomText")) "size" else character()
    for (field in fields) {
      value <- unique(b$data[[i]][[field]])
      if (length(value)==1L && is.numeric(value) && is.finite(value)) p$layers[[i]]$aes_params[[field]] <- k*value
    }
  }
  p <- p+coord_cartesian(xlim=xr,ylim=ylim,expand=FALSE)+theme(
    axis.title.x=element_text(size=8*k,margin=margin(t=2*k)),
    axis.title.y=element_text(size=8*k,margin=margin(r=2*k)),
    axis.line=element_line(linewidth=(8/22)*k),plot.margin=margin(2*k,2*k,2*k,2*k))
  g <- ggplotGrob(p); i <- which(g$layout$name=="panel"); stopifnot(length(i)==1L)
  g$widths[g$layout$l[i]] <- grid::unit(s5_side,"bigpts")
  g$heights[g$layout$t[i]] <- grid::unit(s5_side,"bigpts")
  s5_center(g)
}

# Narrow only the six boxplot panels, not the fonts or y-axis scales.
s5_B <- function() {
  p <- mg_frequency()+theme(legend.text=element_text(size=s5_pt(9)),
    legend.key.size=grid::unit(3.1,"mm"),legend.spacing.x=grid::unit(2,"mm"))
  g <- ggplotGrob(p); cols <- unique(g$layout$l[grepl("^panel($|-)",g$layout$name)])
  stopifnot(length(cols)==3L)
  g$widths[cols] <- grid::unit(rep(107.68*.77,length(cols)),"bigpts")
  # Center the unchanged B artwork in the taller row of the assembled figure.
  grid::grobTree(s5_center(g),vp=grid::viewport(height=grid::unit(1,"npc")-grid::unit(s5_extra_height,"bigpts")))
}

s5_C <- function() {
  p <- mg_mouse_heat(); tiles <- attr(p,"mouse_deg_tiles",exact=TRUE)
  p <- p+theme(axis.text.x=element_text(size=s5_pt(10)),axis.text.y=element_text(size=s5_pt(10)),
    legend.title=element_text(size=s5_pt(9)),legend.text=element_text(size=s5_pt(9)))+
    guides(fill=guide_colourbar(direction="horizontal",title.position="top",
      barwidth=grid::unit(23,"mm"),barheight=grid::unit(2,"mm")))
  attr(p,"mouse_deg_tiles") <- tiles
  p
}

# Panel D shows positively enriched pathways from the original fine-cluster analysis.
s5_D <- function() {
  d <- mg_hallmark_data()
  if (!nrow(d)) return(mg_blank("No significant pathways: UP"))
  d <- d[order(d$p.adjust,d$cluster,d$ID),,drop=FALSE]
  d$ID <- factor(d$ID,levels=rev(unique(d$ID)))
  ggplot(d,aes(cluster,ID))+geom_point(aes(colour=logFDR,size=abs(NES)))+
    scale_size_continuous(range=c(.8,3),name="|NES|")+
    scale_colour_gradientn(colours=c("yellow","orange","red"),name="-log10(FDR)")+
    scale_y_discrete(labels=mg_hname)+labs(title="Hallmark GSEA UP",x=NULL,y=NULL)+
    theme_minimal(base_size=6.5)+theme(panel.grid.minor=element_blank(),
      axis.text=element_text(colour="black"),axis.text.y=element_text(size=s5_pt(9.5)),
      axis.text.x=element_text(size=s5_pt(8.5)),plot.title=element_text(size=s5_pt(12)),
      legend.title=element_text(size=s5_pt(9)),legend.text=element_text(size=s5_pt(8.5)),
      legend.key.height=grid::unit(3.3,"mm"),legend.spacing.y=grid::unit(1,"mm"),
      legend.margin=margin(0,0,0,0),plot.margin=margin(2,3,1,2))+
    guides(size=guide_legend(order=1),colour=guide_colourbar(order=2,barheight=grid::unit(16,"mm"),
      barwidth=grid::unit(3.8,"mm")))
}
# Publish this figure's own files only. Previous generated files remain recoverable.
fig_fixed_output <- function(id) id %in% c("figure4","figureS5","figureS6","figureS7")
fig_publish_fixed <- function(stage,dest,id,keys) {
  stopifnot(fig_fixed_output(id), identical(basename(dest),id), all(keys %in% LETTERS))
  main <- c(paste0(id,c(".pdf",".tiff")),"status.tsv","title.txt")
  panels <- file.path("panels",as.vector(outer(paste0(id,"_",keys),c(".pdf",".tiff"),paste0)))
  edges <- as.vector(outer(c("batch1_","batch2_"),c("EC_to_MG_all_detected.csv","MG_to_EC_all_detected.csv"),paste0))
  side <- switch(id, figure4=c("panels/figure4_C_frequency.tsv","panels/figure4_C_tests.tsv",
                               "panels/figure4_D_tiles.tsv","panels/figure4_E_pathways.tsv"),
    figureS5="panels/figureS5_C_tiles.tsv",
    figureS6=c("panels/figureS6_A_counts.csv","panels/figureS6_B_tiles.tsv"),
    figureS7=edges)
  mandatory <- c(main,panels,side)
  fresh <- list.files(stage,recursive=TRUE)
  can_manage <- function(z) z %in% c(main, if(id %in% c("figureS6","figureS7")) edges) |
    grepl(paste0("^panels/",id,"_[A-G]([.](pdf|tiff)|_(tiles[.]tsv|all_genes[.]pdf|counts[.]csv))$"),z) |
    (id=="figure4" & z %in% c("panels/figure4_C_frequency.tsv","panels/figure4_C_tests.tsv","panels/figure4_E_pathways.tsv")) |
    (id %in% c("figureS5","figureS6") & grepl(paste0("^pages/",id,"(_B)?_p[0-9]+[.]tiff$"),z))
  missing <- setdiff(mandatory,fresh); unknown <- fresh[!can_manage(fresh)]
  if (length(missing) || length(unknown)) stop("Staged output mismatch for ",id,
    ". Missing: ",paste(missing,collapse=", "),"; unexpected: ",paste(unknown,collapse=", "))
  if (any(file.info(file.path(stage,fresh))$size<=0)) stop("Empty staged file for ",id)
  link <- function(p) { s <- Sys.readlink(p); !is.na(s) & nzchar(s) }
  lock <- paste0(dest,".publish-lock")
  if (!dir.create(lock,showWarnings=FALSE)) stop("Output locked: ",lock)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  if (any(link(c(dest,file.path(dest,c("panels","pages")))))) stop("Refusing to write through a figure symlink.")
  if (!dir.exists(dest)) {
    if (!file.rename(stage,dest)) stop("Cannot publish: ",dest)
    return(invisible(TRUE))
  }
  if (!dir.exists(file.path(dest,"panels")) && !dir.create(file.path(dest,"panels"))) stop("Cannot create panels directory.")
  existing <- list.files(dest,recursive=FALSE)
  for (sub in c("panels","pages")) if (dir.exists(file.path(dest,sub)))
    existing <- c(existing,file.path(sub,list.files(file.path(dest,sub))))
  old <- existing[can_manage(existing)]; allpaths <- file.path(dest,union(old,fresh))
  if (any(dir.exists(allpaths) | link(allpaths))) stop("A managed file is a directory or symlink.")
  backup <- NULL; saved <- installed <- character(); committed <- FALSE
  on.exit({
    if (!committed) {
      for (s in rev(installed)) if (!file.rename(file.path(dest,s),file.path(stage,s))) warning("Rollback failed: ",s)
      for (s in rev(saved)) if (!file.rename(file.path(backup,s),file.path(dest,s))) warning("Old file retained at ",file.path(backup,s))
    }
  },add=TRUE,after=FALSE)
  if (length(old)) {
    base <- file.path(dirname(dest),"_previous")
    if (link(base) || (!dir.exists(base) && !dir.create(base))) stop("Cannot use backup folder: ",base)
    backup <- tempfile(paste0(id,"_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=base)
    if (!dir.create(backup)) stop("Cannot create backup of ",id)
    for (sub in intersect(unique(dirname(old)),c("panels","pages")))
      if (!dir.create(file.path(backup,sub))) stop("Cannot back up ",sub)
    for (s in old) {
      if (!file.rename(file.path(dest,s),file.path(backup,s))) stop("Cannot back up ",s)
      saved <- c(saved,s)
    }
  }
  for (s in fresh) {
    if (!file.rename(file.path(stage,s),file.path(dest,s))) stop("Cannot install ",s)
    installed <- c(installed,s)
  }
  committed <- TRUE
  if (!is.null(backup)) message("Previous ",id," files: ",backup)
  invisible(TRUE)
}
complete <- render_figure("figureS5","Microglial cluster frequencies, differential expression and pathway enrichment",
                          list(A=s5_A,B=s5_B,C=s5_C,D=s5_D),allow_override=FALSE)
if (!isTRUE(complete)) stop("Figure S5 is incomplete; see panel messages.",call.=FALSE)
