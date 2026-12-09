# Standalone figure script. From codes/: Rscript figure_scripts/figure4.R
# From codes/: R4 --vanilla --slave -f figure_scripts/figure4.R --args --overwrite
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figure4.R"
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
# Bounding boxes in PDF points (left, top, right, bottom); y increases down.
fig_boxes <- function(frame, cells, tags=TRUE, tag_size=14, title_size=14) {
  cells <- matrix(cells,ncol=4,byrow=TRUE,dimnames=list(LETTERS[seq_len(length(cells)/4)],NULL))
  list(frame=frame, cells=cells, tags=tags, tag_size=tag_size, title_size=title_size)
}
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
  list(lines=heading,width=max(width,1.025*fig_title_width(heading,size)))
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
render_figure <- function(id,title,panels,allow_override=TRUE) {
  L <- fig_layouts[[id]]; keys <- names(panels)
  if (is.null(L) || !length(keys) || anyDuplicated(keys) || !all(keys %in% rownames(L$cells))) stop("Invalid figure layout: ",id)
  if (!capabilities("cairo") || !requireNamespace("ragg",quietly=TRUE)) stop("Install ragg and use an R build with Cairo.")
  base <- fig_output_root(); fixed <- fig_fixed_output(id)
  if (!fixed || allow_override) stop("Figure 4 must be regenerated from the revision inputs.")
  if (fixed) {
    dir.create(base,showWarnings=FALSE,recursive=TRUE)
    dest <- file.path(base,id)
    out <- tempfile(paste0(".",id,"-stage-"),tmpdir=base)
    if (!dir.create(out)) stop("Cannot create figure staging directory: ",out)
    on.exit(unlink(out,recursive=TRUE),add=TRUE)
  }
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
      make <- function() {
        grDevices::pdf(NULL,width=w,height=h); on.exit(grDevices::dev.off())
        fig_text_context({
          p <- panels[[i]]()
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
      parts <- attr(g,"hallmark_parts",exact=TRUE)
      if (!is.null(parts)) for (s in names(parts$plots)) {
        fig_save_pair(pd,paste(nm,s,sep="_"),w,parts$solo_pt[[s]]/72,
                      function() fig_draw_panel(parts$plots[[s]]))
      }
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
  if (nomination_blocks && (direction!="both" || is.null(top_per_direction) || !is.null(geneset)))
    stop("Nomination blocks require a capped, bidirectional heatmap.")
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
  show <- groups
  # Retain all three states even if a state nominated no genes.
  tile <- expand.grid(group=groups,gene=genes,stringsAsFactors=FALSE)
  ix <- if(nrow(tile)) match(paste(tile$group,tile$gene,sep="\r"),paste(z$group,z$gene,sep="\r")) else integer()
  tile$gene_order <- match(tile$gene,genes); tile$group_order <- match(tile$group,groups)
  tile$group_shown <- tile$group %in% show; tile$tested_logFC <- z$logFC[ix]; tile$adj.P.Val <- z$adj.P.Val[ix]
  tile$significant <- z$hit[ix]; tile$rank_within_direction <- rank[ix]
  tile$direction <- ifelse(tile$tested_logFC>0,"up",ifelse(tile$tested_logFC<0,"down",NA_character_))
  tile$selected <- !is.na(ix) & selected[ix]
  # Nomination selects rows, not the significant effects shown in those rows.
  painted <- if (nomination_blocks) tile$significant %in% TRUE else tile$selected
  tile$plotted_logFC <- ifelse(painted,tile$tested_logFC,NA_real_)
  # Thin only gene labels when the physical figure cannot fit them. No rows are dropped.
  available <- tryCatch(grDevices::dev.size("in")[if(transpose) 1L else 2L],error=function(e) 4)
  slots <- max(1L,floor((available-.55)*72/(8*fig_text_scale())))
  full_labels <- !is.null(top_per_direction) && (!transpose || nomination_blocks)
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
      both=ggplot2::scale_fill_gradient2(low="#3030DB",mid="white",high="#F01D2B",limits=c(-m,m),
        breaks=c(-m,0,m),labels=function(x) format(signif(x,3),trim=TRUE),na.value="white",name="log2 FC"))
    p <- p+fill+ggplot2::labs(x=NULL,y=NULL,title=title)+ggplot2::theme_minimal(base_size=7)+
      ggplot2::theme(panel.grid=ggplot2::element_blank(),axis.text=ggplot2::element_text(size=6,colour="black"),
        axis.text.x=ggplot2::element_text(angle=90,vjust=.5,hjust=1),legend.position="bottom",legend.direction="horizontal",
        legend.text=ggplot2::element_text(size=6),legend.title=ggplot2::element_text(size=6),
        plot.title=ggplot2::element_text(size=7,face="bold"),plot.margin=ggplot2::margin(1,1,1,1,"mm"))+
      ggplot2::guides(fill=ggplot2::guide_colourbar(direction="horizontal",barwidth=grid::unit(35,"mm"),
        barheight=grid::unit(2.5,"mm"),title.position="top"))
    if (nomination_blocks) {
      block_facet <- if (transpose) ggplot2::facet_grid(. ~ row_block,scales="free_x",space="free_x") else
        ggplot2::facet_grid(row_block ~ .,scales="free_y",space="free_y",switch="y")
      p <- p+block_facet+ggplot2::theme(strip.text=ggplot2::element_blank(),strip.background=ggplot2::element_blank(),
        panel.spacing.x=grid::unit(1,"mm"),panel.spacing.y=grid::unit(.7,"mm"))
    }
  }
  attr(p,"mouse_deg_tiles") <- tile
  p
}
mg_clusters <- c("2","1","14","3","6")
mg_dir <- file.path("results","deg_pseudobulk","mg","limma_voom")
mg_hdir <- file.path(mg_dir, "pathway_enrichment", "hallmark_gsea_v2")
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
      if (!requireNamespace("Seurat",quietly=TRUE)) stop("Install Seurat to render the MG checkpoint.")
      state_paths <- fig_checkpoint_paths("05_subcelltype/schizo_merge_afbc_MG_add_pseudotime_states.rds")
      path <- if (nzchar(Sys.getenv("MG_RDS"))) need(Sys.getenv("MG_RDS")) else if (any(file.exists(state_paths))) {
        state_paths[which(file.exists(state_paths))[1L]]
      } else mg_file("05_subcelltype/schizo_merge_afbc_MG_add_pseudotime.rds")
      assign(type, readRDS(path), cache)
    }
    get(type, cache, inherits=FALSE)
  }
})
mg_marker_sets <- function() list(M0=c("P2ry12","Tmem119","Fcrls","Hexb","Sall1"),
                                   M1=c("Tnf","Il1b"), M2=c("Tgfb1","Il10"))
mg_marker_panel <- function(dd, assay) {
  sets <- mg_marker_sets(); genes <- unlist(sets,use.names=FALSE)
  mapping <- setNames(rep(names(sets),lengths(sets)),genes)
  dd <- mg_req(dd,c("id","features.plot","pct.exp","avg.exp.scaled"))
  dd$id <- factor(as.character(dd$id),levels=mg_clusters)
  dd$state <- factor(unname(mapping[as.character(dd$features.plot)]),levels=names(sets))
  dd$gene <- factor(as.character(dd$features.plot),levels=rev(genes))
  if (anyNA(dd[,c("id","gene","state")]) || !all(table(dd$id,dd$gene)==1L))
    stop("Expected one marker statistic per revised microglial cluster and gene.")
  ggplot(dd,aes(id,gene,size=pct.exp,colour=avg.exp.scaled)) + geom_point() +
    facet_grid(state~.,scales="free_y",space="free_y") +
    scale_colour_gradient(low="#E2DDE7",high="#2800FE",breaks=function(lim) figure_key(lim)$breaks,labels=figure_tick_labels) +
    scale_size_area(max_size=3.8,limits=c(0,100),breaks=c(0,50,100)) +
    labs(x="Cluster",y=NULL,colour="Scaled mean",size=paste0("Cells > 0 (",assay,", %)")) +
    guides(colour=guide_colourbar(order=1,direction="horizontal",title.position="top",barwidth=grid::unit(30,"mm"),barheight=grid::unit(2.5,"mm")),
           size=guide_legend(order=2,title.position="top",nrow=1)) +
    mg_theme(8) + theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.position="bottom",
      legend.key.width=grid::unit(3.5,"mm"),legend.key.height=grid::unit(3,"mm"),
      strip.background=element_rect(fill="grey94",colour="grey55",linewidth=.3),
      strip.text.y=element_text(angle=0,face="bold",margin=margin(1,4,1,4)),
      panel.border=element_rect(fill=NA,colour="grey55",linewidth=.3),panel.spacing.y=grid::unit(2.2,"mm"))
}
mg_marker_dots <- function() {
  o <- mg_obj("mg"); meta <- mg_req(o[[]],"COBRA_snn_res.0.5")
  o$figure_cluster <- factor(as.character(meta$COBRA_snn_res.0.5),levels=mg_clusters)
  if (anyNA(o$figure_cluster)) stop("Unexpected microglial cluster in the marker checkpoint.")
  state_key <- setNames(c("M0","M0","M0","M1","M2"),mg_clusters)
  if (!"mg_state" %in% names(meta) || anyNA(meta$mg_state) ||
      any(as.character(meta$mg_state)!=unname(state_key[as.character(o$figure_cluster)])))
    stop("Expected the three-state MG object. Run 09_subcelltypes/mg_state.R or set MG_RDS to a matching checkpoint.")
  genes <- unlist(mg_marker_sets(),use.names=FALSE)
  # Preserve the revision assay; the proportion above zero is not an RNA detection rate for COBRA.
  assay <- "COBRA" # The published panel labels this assay; do not quietly substitute RNA.
  if (!all(genes %in% rownames(o[[assay]]))) stop("Missing marker(s) in assay ",assay,": ",paste(setdiff(genes,rownames(o[[assay]])),collapse=", "))
  mg_marker_panel(Seurat::DotPlot(o,assay=assay,group.by="figure_cluster",features=genes)$data,assay) +
    scale_x_discrete(labels=setNames(paste(mg_clusters,state_key,sep="\n"),mg_clusters)) +
    labs(x="MG cluster and state")
}
mg_trajectory <- function() {
  o <- mg_obj("mg"); meta <- mg_req(o[[]],c("COBRA_snn_res.0.5","pseudotime"))
  um <- SeuratObject::Embeddings(o, "umap")
  d <- data.frame(x=um[,1],y=um[,2],cluster=factor(as.character(meta[rownames(um),"COBRA_snn_res.0.5"]),levels=mg_clusters),
                  time=meta[rownames(um),"pseudotime"])
  keep <- is.finite(d$time) & !is.na(d$cluster)
  if (!all(keep)) message("Omitting ", sum(!keep)," cells without finite pseudotime or a revised MG cluster.")
  d <- d[keep,,drop=FALSE]; if (!nrow(d)) stop("No valid MG pseudotime scores.")
  cent <- aggregate(cbind(x,y)~cluster, d, median)
  p1 <- ggplot(d,aes(x,y)) + geom_point(aes(colour=time), size=.13,stroke=0) +
    geom_text(data=cent,aes(label=cluster),size=2.2) + coord_equal() +
    scale_colour_gradient(low="grey90",high="#2600EF",breaks=function(lim) figure_key(lim)$breaks,labels=figure_tick_labels) +
    guides(colour=guide_colourbar(direction="horizontal",title.position="left",barwidth=grid::unit(34,"mm"),barheight=grid::unit(2.5,"mm"))) +
    labs(x="UMAP 1", y="UMAP 2",colour="Pseudotime") + mg_theme(7) +
    theme(axis.ticks=element_blank(),axis.text=element_blank(),legend.position="bottom",legend.margin=margin(0,0,0,0))
  p2 <- ggplot(d,aes(stats::reorder(cluster,time,FUN=median), time, fill=cluster)) +
    geom_boxplot(width=.7,linewidth=.22,outlier.size=.25,outlier.alpha=.25) + coord_flip() +
    labs(x="Cluster",y="Pseudotime") + mg_theme(7) + theme(legend.position="none")
  # Two rows on the left only; the boxplot spans both rows on the right.
  gt <- ggplot2::ggplotGrob(p1)
  i <- which(gt$layout$name %in% c("guide-box-bottom","guide-box") &
             !vapply(gt$grobs,inherits,logical(1),"zeroGrob"))
  if (length(i)!=1L) stop("Expected one pseudotime legend in Figure 4B.")
  b <- gtable::gtable(widths=grid::unit(c(1.4,1),"null"),heights=grid::unit(c(.80,.20),"null"))
  b <- gtable::gtable_add_grob(b,ggplot2::ggplotGrob(p1 + theme(legend.position="none")),t=1,l=1,clip="on",name="umap")
  b <- gtable::gtable_add_grob(b,gt$grobs[[i]],t=2,l=1,clip="on",name="pseudotime-key")
  gtable::gtable_add_grob(b,ggplot2::ggplotGrob(p2),t=1,b=2,l=2,clip="on",name="cluster-boxplot")
}
mg_blank <- function(msg) ggplot() + annotate("text",x=0,y=0,label=msg,size=2.6) + theme_void()
mg_csv <- function(path) read.csv(need(path), stringsAsFactors=FALSE, check.names=FALSE)
states <- c("M0","M1","M2")
conditions <- c("Control","Clozapine")
write_panel_tsv <- function(x,stem) {
  run <- getOption("FIG_ACTIVE_RUN_DIR")
  if (!is.null(run)) write.table(x,file.path(run,"panels",paste0(stem,".tsv")),
                                 sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}

# C. One point per animal per state. Use the saved robust regression/BH results;
# no cell-level or unadjusted test is computed by this plotting script.
state_frequency <- function() {
  freqdir <- file.path("results","frequency")
  get <- function(file) read.delim(need(file.path(freqdir,file)),stringsAsFactors=FALSE,check.names=FALSE)
  d <- mg_req(get("mg_state_by_animal.tsv"),c("ind","pheno","batch","mg_state","count","total","freq"))
  q <- mg_req(get("mg_state.txt"),c("cluster","beta_pheno","pval","fdr","status"))
  if (anyNA(d) || !all(c("count","total","freq") %in% names(Filter(is.numeric,d))) ||
      any(d$count!=floor(d$count) | d$count<0 | d$total!=floor(d$total) | d$total<=0) ||
      !all(is.finite(d$freq)) || any(abs(d$freq-d$count/d$total)>1e-8) ||
      !setequal(d$mg_state,states) || !setequal(d$pheno,conditions) ||
      any(table(d$ind,d$mg_state)!=1L)) stop("Invalid counts or incomplete animal-by-state frequency table.")
  animals <- unique(d[,c("ind","batch","pheno","total")])
  totals <- tapply(d$count,as.character(d$ind),sum)
  if (anyDuplicated(animals$ind) || any(animals$total!=totals[as.character(animals$ind)]))
    stop("Conflicting denominator, treatment or batch for an animal.")
  if (anyDuplicated(q$cluster) || !setequal(q$cluster,states) || anyNA(q$status) ||
      any(q$pval<0 | q$pval>1 | q$fdr<0 | q$fdr>1,na.rm=TRUE) ||
      any(q$status=="ok" & (!is.finite(q$fdr) | !is.finite(q$pval) | !is.finite(q$beta_pheno))) ||
      any(q$status!="ok" & !is.na(q$fdr))) stop("Inconsistent saved robust regression statistics.")
  q <- q[match(states,q$cluster),,drop=FALSE]
  if (!isTRUE(all.equal(q$fdr, p.adjust(q$pval,method="BH",n=length(states)),tolerance=1e-7)))
    stop("The stored frequency FDRs are not BH-adjusted across the three MG states.")
  # Display order matches the original Figure 4B; this does not change the fitted contrast.
  palette <- c(Clozapine="#F8766D",Control="#00BFC4")
  d$mg_state <- factor(d$mg_state,levels=states); d$pheno <- factor(d$pheno,levels=names(palette))
  d <- d[order(d$mg_state,d$pheno,d$ind),,drop=FALSE]
  write_panel_tsv(d,"figure4_C_frequency"); write_panel_tsv(q,"figure4_C_tests")
  hits <- q$cluster[which(q$status=="ok" & q$fdr<.05)]
  marks <- aggregate(freq~mg_state,d,max)
  marks <- marks[marks$mg_state %in% hits,,drop=FALSE]
  p <- ggplot(d,aes(pheno,100*freq,fill=pheno)) +
    geom_boxplot(outlier.shape=NA,width=.52,linewidth=.35) +
    geom_point(shape=21,size=1.9,position=position_jitter(width=.085,height=0,seed=123),show.legend=FALSE) +
    facet_wrap(~mg_state,nrow=1,drop=FALSE) +
    scale_x_discrete(limits=names(palette)) + scale_fill_manual(values=palette,breaks=names(palette)) +
    scale_y_continuous(expand=expansion(mult=c(.03,.10))) +
    labs(x=NULL,y="Percentage of microglia",fill=NULL,caption="* BH FDR < 0.05") +
    mg_theme(9) + theme(legend.position="top",axis.text.x=element_blank(),axis.ticks.x=element_blank(),
                        strip.background=element_blank(),strip.text=element_text(face="bold"))
  if (nrow(marks)) p <- p+geom_text(data=marks,aes(x=1.5,y=100*freq+3),label="*",size=4.5,inherit.aes=FALSE)
  p
}

# D. Compare treatment within each state; nominate up to 10 up and 10 down mouse
# genes per state, then paint all significant gene-state pairs in the resulting union.
state_deg_inputs <- function() {
  s <- mg_req(mg_csv(file.path(mg_dir,"limma_state_summary.csv")),
              c("state","status","n_clozapine_up","n_control_up","n_genes_tested"))
  if (anyDuplicated(s$state) || !setequal(s$state,states) || anyNA(s$status) ||
      any(s$status!="success")) stop("limma_state_summary.csv must contain successful tests for M0, M1 and M2.")
  z <- mouse_tests(mg_dir,states,states)
  for (g in states) {
    y <- z[z$group==g,,drop=FALSE]; a <- s[s$state==g,,drop=FALSE]
    if (!isTRUE(all(c(nrow(y),sum(y$hit & y$logFC>0),sum(y$hit & y$logFC<0)) ==
                    c(a$n_genes_tested,a$n_clozapine_up,a$n_control_up))))
      stop("The full limma results and summary disagree for ",g)
  }
  z
}
state_tile_pt <- function(n) if (n<=10L) 17 else if (n<=16L) 14 else 12
state_heat <- function(z) {
  p <- mouse_deg_heat(z,states,top_per_direction=10L,nomination_blocks=TRUE,transpose=FALSE)
  tiles <- attr(p,"mouse_deg_tiles",exact=TRUE)
  p <- p+theme(axis.text=element_text(size=8,colour="black"),
               axis.text.x=element_text(angle=0,hjust=.5,vjust=.5),
               legend.position="bottom",legend.direction="horizontal",legend.box.spacing=grid::unit(2,"mm"),
               legend.title=element_text(size=8),legend.text=element_text(size=7.5),
               strip.text.y=element_blank(),strip.text.y.left=element_blank(),strip.switch.pad.grid=grid::unit(0,"pt")) +
    guides(fill=guide_colourbar(direction="horizontal",title.position="top",
      barwidth=grid::unit(27,"mm"),barheight=grid::unit(2.5,"mm")))
  g <- fig_grob(p)
  if (nrow(tiles)) {
    # Columns are the three MG states. Each nominated gene contributes one square row.
    one <- tiles[tiles$group_order==1L,,drop=FALSE]
    one <- one[order(one$gene_order),,drop=FALSE]
    block_n <- rle(paste(one$first_nominating_group,one$first_nominating_direction))$lengths
    panels <- g$layout[grepl("^panel($|-)",g$layout$name),,drop=FALSE]
    cols <- sort(unique(panels$l)); rows <- sort(unique(panels$t))
    stopifnot(length(cols)==1L,length(rows)==length(block_n))
    pitch <- state_tile_pt(nrow(one))*fig_text_scale()
    g$widths[cols] <- grid::unit(length(states)*pitch,"pt")
    g$heights[rows] <- grid::unit(block_n*pitch,"pt")
    # Center at natural size even if a plot beside D needs a taller panel.
    g <- grid::grobTree(g,vp=grid::viewport(x=.5,y=.5,just="center",width=sum(g$widths),height=sum(g$heights)))
  }
  attr(g,"mouse_deg_tiles") <- tiles
  g
}

# E. Use all *positively* enriched state-level Hallmark terms. Never substitute
# the fine-cluster GSEA or infer enrichment from the list of significant DEGs.
state_hallmark_inputs <- function() {
  fields <- c("celltype","ID","NES","p.adjust")
  f <- file.path(mg_hdir,"Hallmark_GSEA_up_fdr_dotplot_data.csv")
  dd <- mg_req(mg_csv(f), fields)[,fields,drop=FALSE]
  if (anyNA(dd) || !all(dd$celltype %in% states) ||
      any(!startsWith(as.character(dd$ID),"HALLMARK_")) ||
      any(!is.finite(dd$NES) | dd$NES<=0) ||
      any(!is.finite(dd$p.adjust) | dd$p.adjust<0 | dd$p.adjust>=.05) ||
      anyDuplicated(dd[c("celltype","ID")]))
    stop("Invalid positive state-level Hallmark results in ",f)
  # The public analysis writes an empty table when no gene set can be tested.
  for (g in states) {
    state_csv <- file.path(mg_hdir,paste0(g,"_Hallmark_GSEA.csv"))
    if (!file.exists(state_csv))
      stop("Missing state GSEA file: ",state_csv,". An absent file cannot establish an untestable state. ",
           "Run codes/09_subcelltypes/postdeg_state.R to re-export all three states.")
    full <- mg_req(mg_csv(state_csv),fields)
    if (anyNA(full$celltype) || any(full$celltype!=g)) stop("Wrong state in full GSEA results: ",g)
    hits <- full[which(is.finite(full$NES) & full$NES>0 & is.finite(full$p.adjust) & full$p.adjust<.05),,drop=FALSE]
    shown <- dd[dd$celltype==g,,drop=FALSE]
    if (anyDuplicated(hits$ID) || !setequal(hits$ID,shown$ID)) stop("Full and directional GSEA results disagree for ",g)
    if (nrow(hits)) {
      k <- match(hits$ID,shown$ID)
      if (!isTRUE(all.equal(hits$NES,shown$NES[k],tolerance=1e-8)) ||
          !isTRUE(all.equal(hits$p.adjust,shown$p.adjust[k],tolerance=1e-8))) stop("Mismatching Hallmark values for ",g)
    }
  }
  dd$celltype <- factor(dd$celltype,levels=states)
  dd$direction <- rep("up",nrow(dd))
  dd$logFDR <- -log10(pmax(dd$p.adjust,.Machine$double.xmin))
  dd[order(dd$p.adjust,dd$ID,dd$celltype),,drop=FALSE]
}
hallmark_labels <- function(ids) {
  words <- tools::toTitleCase(tolower(gsub("_"," ",sub("^HALLMARK_","",ids))))
  vapply(words,function(s) paste(strwrap(s,width=30),collapse="\n"),character(1),USE.NAMES=FALSE)
}
hallmark_body_pt <- function(dd) {
  vapply(c("up","down"),function(s) {
    ids <- unique(dd$ID[dd$direction==s])
    if (!length(ids)) return(65)
    labels <- hallmark_labels(ids)
    lines <- lengths(strsplit(labels,"\n",fixed=TRUE))
    # Discrete axis slots have equal height, even when only one label wraps.
    max(85,45 + length(ids)*max(12,10*max(lines)+2))
  },numeric(1))
}
figure_key <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(list(limits=c(0,1),breaks=numeric()))
  r <- range(x); ticks <- pretty(r,n=3)
  ticks <- ticks[ticks>=r[1] & ticks<=r[2]]
  if (length(ticks)<2L) ticks <- unique(r)
  if (length(ticks)>3L) ticks <- ticks[round(seq(1,length(ticks),length.out=3))]
  if (diff(r)==0) r <- r + c(-1,1)*max(.01,abs(r[1])*.01)
  list(limits=r,breaks=ticks)
}
figure_tick_labels <- function(x) {
  # A compact display label must not collapse two neighbouring ticks into one.
  for (digits in 2:8) {
    ans <- format(signif(x,digits),trim=TRUE,scientific=FALSE)
    if (!anyDuplicated(ans)) return(ans)
  }
  format(x,trim=TRUE)
}
state_hallmark_up <- function(d, colour_key, size_key) {
  heading <- "Hallmark / GSEA (UP)"
  if (!nrow(d)) return(mg_blank("No significant UP pathways (BH FDR < 0.05)") +
    labs(title=heading) + theme(plot.title=element_text(size=10,face="bold")))
  d$path <- factor(d$ID,levels=rev(unique(d$ID)))
  ggplot(d,aes(celltype,path)) + geom_point(aes(colour=logFDR,size=abs(NES))) +
    scale_x_discrete(drop=TRUE) + scale_y_discrete(labels=hallmark_labels) +
    scale_colour_gradientn(colours=c("#FFDC35","#FF9912","#CC1925"),name="-log10(FDR)",
      limits=colour_key$limits,breaks=colour_key$breaks,labels=figure_tick_labels) +
    scale_size_continuous(name="|NES|",range=c(1.6,4.1),
      limits=size_key$limits,breaks=size_key$breaks,labels=figure_tick_labels) +
    guides(colour=guide_colourbar(direction="horizontal",title.position="top",order=1,
             barwidth=grid::unit(46,"mm"),barheight=grid::unit(2.5,"mm")),
           size=guide_legend(nrow=1,byrow=TRUE,title.position="left",order=2)) +
    labs(title=heading,x=NULL,y=NULL) + theme_minimal(base_size=9) +
    theme(panel.grid.minor=element_blank(),axis.text=element_text(colour="black",size=8.2),
      plot.title=element_text(size=10,face="bold"),legend.position="bottom",legend.box="vertical",
      legend.text=element_text(size=8),legend.title=element_text(size=8),
      legend.spacing.y=grid::unit(1,"mm"),legend.margin=margin(1,2,1,2),plot.margin=margin(4,6,4,4))
}
state_hallmark_plot <- function(dd) {
  dd <- dd[dd$direction=="up" & dd$NES>0,,drop=FALSE]
  write_panel_tsv(dd,"figure4_E_pathways")
  p <- state_hallmark_up(dd,figure_key(dd$logFDR),figure_key(abs(dd$NES)))
  g <- fig_grob(p)
  h <- (hallmark_body_pt(dd)["up"] + if (nrow(dd)) 89 else 0)*fig_text_scale()
  attr(g,"hallmark_parts") <- list(plots=list(up=g),solo_pt=h)
  g
}

# Publish this figure's own files only. Previous generated files remain recoverable.
fig_fixed_output <- function(id) id %in% c("figure4","figureS5","figureS6","figureS7")
fig_publish_fixed <- function(stage,dest,id,keys) {
  stopifnot(fig_fixed_output(id), identical(basename(dest),id), all(keys %in% LETTERS))
  main <- c(paste0(id,c(".pdf",".tiff")),"status.tsv","title.txt")
  panels <- file.path("panels",as.vector(outer(paste0(id,"_",keys),c(".pdf",".tiff"),paste0)))
  edges <- as.vector(outer(c("batch1_","batch2_"),c("EC_to_MG_all_detected.csv","MG_to_EC_all_detected.csv"),paste0))
  directional <- file.path("panels",as.vector(outer(c("figure4_E_up","figure4_E_down"),c(".pdf",".tiff"),paste0)))
  side <- switch(id, figure4=c("panels/figure4_C_frequency.tsv","panels/figure4_C_tests.tsv",
                               "panels/figure4_D_tiles.tsv","panels/figure4_E_pathways.tsv",directional),
    figureS5="panels/figureS5_C_tiles.tsv",
    figureS6=c("panels/figureS6_A_counts.csv","panels/figureS6_B_tiles.tsv"),
    figureS7=edges)
  # Keep old DOWN exports managed so that publishing archives them with this figure's previous outputs.
  retired <- if (id=="figure4") file.path("panels",paste0("figure4_E_down",c(".pdf",".tiff"))) else character()
  mandatory <- setdiff(c(main,panels,side),retired)
  fresh <- list.files(stage,recursive=TRUE)
  can_manage <- function(z) z %in% c(main,side, if(id %in% c("figureS6","figureS7")) edges) |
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

z4 <- state_deg_inputs()
h4 <- state_hallmark_inputs()
rank4 <- mouse_deg_ranks(z4,z4$hit)
genes4 <- unique(z4$gene[which(rank4<=10L)])
figure4_layout <- function(genes,hallmark) {
  k <- fig_text_scale(); tag <- ceiling(14*fig_header_scale()+2)
  n <- length(genes); xscale <- max(1,k/1.22); pad <- 10; gap <- 14
  w <- ceiling(776*xscale)-2*pad
  # Reserve natural space for square DEG tiles and their right-hand gene labels.
  tile_pt <- state_tile_pt(n); longest <- max(c(0,nchar(genes,type="width")))
  d_min_w <- k*max(100,length(states)*tile_pt+6.4*longest+18)
  inner <- max(w-2*gap,ceiling(d_min_w/.22))
  w <- inner+2*gap; frame_w <- w+2*pad; right <- frame_w-pad
  top_split <- pad+.46*w
  c_end <- pad+.36*inner; d_start <- c_end+gap; d_end <- d_start+.22*inner; e_start <- d_end+gap
  top_end <- pad+tag+ceiling(167*k); row_y <- top_end+gap
  # One axis and legend for E. Give each direction only the height its rows require.
  rows <- vapply(c("up","down"),function(s) {
    ids <- unique(hallmark$ID[hallmark$direction==s])
    if (!length(ids)) return(0)
    lines <- max(lengths(strsplit(hallmark_labels(ids),"\n",fixed=TRUE)))
    length(ids)*max(12,9*lines+1)
  },numeric(1))
  # All lower panels have identical outer bounds in y. Tiles keep their own aspect ratio.
  low <- row_y+tag+ceiling(k*max(146,75+n*tile_pt+3*min(5L,max(0L,n-1L)),82+sum(rows)))
  cells <- c(pad,pad,top_split,top_end, top_split+gap,pad,right,top_end,
             pad,row_y,c_end,low, d_start,row_y,d_end,low, e_start,row_y,right,low)
  fig_boxes(c(0,0,frame_w,low+pad),cells)
}
fig_layouts <- list(figure4=figure4_layout(genes4,h4))
complete <- render_figure("figure4","Microglial states and their responses to clozapine",list(
  A=mg_marker_dots,B=mg_trajectory,C=state_frequency,D=function() state_heat(z4),
  E=function() state_hallmark_plot(h4)),allow_override=FALSE)
if (!isTRUE(complete)) stop("Figure 4 is incomplete.",call.=FALSE)
