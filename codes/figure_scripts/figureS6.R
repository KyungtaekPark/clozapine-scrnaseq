# Supplementary Figure 6. Endothelial activation markers and subcluster DEGs.
# Rscript codes/figure_scripts/figureS6.R
# Optional: FIG_EC_TILES may point to the complete, previous EC DEG tile table (not a top-gene subset).
# ---- Project paths ----
# Project root contains results/; FIG_DATA_ROOT can point to a separate checkpoint tree.
fig_script_dir <- local({
  name <- "figureS6.R"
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

# ---- End mouse_deg_heat ----
ec_ids <- c("4","0","5","9","17") # Historical tie-break for DEG ordering; display order is 0/4/5/9/17.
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
ec_mouse_tests <- function() {
  if (!exists("mouse_tests",ec_cache,inherits=FALSE))
    assign("mouse_tests",mouse_tests(ec_dir,paste0("cl",ec_ids),ec_ids),ec_cache)
  get("mouse_tests",ec_cache,inherits=FALSE)
}
ec_deg_heatmap <- function(title=NULL,top_per_direction=NULL) {
  mouse_deg_heat(ec_mouse_tests(),ec_ids,title=title,top_per_direction=top_per_direction)
}
# All genes appear on one sheet. Extra rows are assigned to the leftmost blocks.
s6_blocks <- function(n_genes) {
  sizes <- rep.int(n_genes %/% 4L,4L) + as.integer(seq_len(4L)<=n_genes %% 4L)
  data.frame(block=rep(seq_len(4L),times=sizes),
    row=as.integer(unlist(lapply(sizes,seq_len),use.names=FALSE)))
}

s6_data <- function() {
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
  ids <- c("0","4","5","9","17") # Table and heatmap columns; preserve the original gene row order.
  stopifnot(!anyDuplicated(ids),setequal(ids,ec_ids))
  t$gene <- as.character(t$gene); t$group <- as.character(t$group)
  if (nrow(t) && (!setequal(unique(t$group),ids) || anyNA(t$gene) || any(!nzchar(t$gene)) ||
      anyDuplicated(t[c("gene","group")]) || anyNA(t$gene_order))) stop("Invalid/mismatched EC gene or cluster IDs.")
  if (!nrow(t) && nzchar(previous)) stop("An empty tile table cannot verify the EC clusters; use the original limma inputs.")
  hit <- is.finite(t$adj.P.Val) & t$adj.P.Val<.05 & is.finite(t$tested_logFC) & t$tested_logFC!=0
  if (any((t$significant %in% TRUE)!=hit) || any(is.finite(t$plotted_logFC)!=hit) ||
      any(t$tested_logFC[hit]!=t$plotted_logFC[hit])) stop("Expected the uncapped, bidirectional EC DEG heatmap; significance and plotted effects must agree.")
  if (nzchar(previous)) {
    # A capped 6D export may correctly color every row it contains and still omit other DEGs.
    # Check the complete set of significant gene-cluster pairs against the original limma tables.
    ref <- ec_mouse_tests()
    ref <- ref[ref$hit,c("gene","group","logFC","adj.P.Val"),drop=FALSE]
    key <- function(g,cid) if (length(g)) paste(g,cid,sep="\r") else character()
    observed <- key(t$gene[hit],t$group[hit]); expected <- key(ref$gene,ref$group)
    if (!setequal(observed,expected)) stop("FIG_EC_TILES does not contain exactly the significant EC gene-cluster pairs. Unset FIG_EC_TILES to rebuild S6 from limma.")
    ix <- match(observed,expected)
    if (!isTRUE(all.equal(t$plotted_logFC[hit],ref$logFC[ix],check.attributes=FALSE,tolerance=1e-12)) ||
        !isTRUE(all.equal(t$adj.P.Val[hit],ref$adj.P.Val[ix],check.attributes=FALSE,tolerance=1e-12)))
      stop("FIG_EC_TILES disagrees with the original EC limma values. Unset FIG_EC_TILES.")
  }
  go <- unique(t[c("gene_order","gene")]); go <- go[order(go$gene_order),,drop=FALSE]; genes <- go$gene
  if (anyDuplicated(genes) || !identical(as.integer(go$gene_order),seq_along(genes)) ||
      nrow(t)!=length(genes)*length(ids)) stop("Incomplete gene-by-cluster matrix, or inconsistent gene order.")
  m <- matrix(NA_real_,nrow=length(genes),ncol=length(ids),dimnames=list(genes,ids))
  if (nrow(t)) m[cbind(match(t$gene,genes),match(t$group,ids))] <- t$plotted_logFC
  if (any(rowSums(is.finite(m))==0)) stop("A heatmap row has no significant DEG.")
  cnt <- data.frame(cluster=ids,up=as.integer(colSums(m>0,na.rm=TRUE)),down=as.integer(colSums(m<0,na.rm=TRUE)))
  stopifnot(sum(cnt$up+cnt$down)==sum(hit))
  pos <- s6_blocks(length(genes))
  t$axis_label <- rep(TRUE,nrow(t)); t$panel_page <- rep.int(1L,nrow(t))
  t$block_on_page <- pos$block[t$gene_order]; t$row_in_block <- pos$row[t$gene_order]
  t$group_order <- match(t$group,ids)
  t <- t[order(t$gene_order,t$group_order),,drop=FALSE]
  list(t=t,genes=genes,ids=ids,m=m,counts=cnt,pos=pos,source=src,lim=if (any(hit)) max(abs(m),na.rm=TRUE) else 1)
}

s6_draw <- function(d,mode=c("counts","degs"),w=842,h=595) {
  mode <- match.arg(mode)
  grid::pushViewport(grid::viewport(xscale=c(0,w),yscale=c(h,0))); on.exit(grid::popViewport())
  n <- function(x) grid::unit(x,"native"); gp <- grid::gpar
  ink <- "#1F2E38"; soft <- "#495E6B"; line <- "#CCD6DB"; red <- "#F01D2B"; blue <- "#3030DB"
  tx <- function(s,x,y,sz=9,col=ink,bold=FALSE,just="left",family="sans")
    grid::grid.text(s,n(x),n(y),just=just,gp=gp(fontfamily=family,fontsize=sz,fontface=if(bold) 2L else 1L,col=col))
  ln <- function(x,y,xx,yy) grid::grid.segments(n(x),n(y),n(xx),n(yy),gp=gp(col=line,lwd=.7))
  box <- function(x,y,ww,hh,fill,border=NA) grid::grid.rect(n(x),n(y),grid::unit(ww,"bigpts"),grid::unit(hh,"bigpts"),gp=gp(fill=fill,col=border,lwd=.35))
  if (mode=="counts") {
    ix <- match(d$ids,as.character(d$counts$cluster))
    stopifnot(!anyNA(ix),!anyDuplicated(ix),nrow(d$counts)==length(ix))
    grid::grid.text("B",n(18),n(10),just=c("left","top"),gp=gp(fontsize=14,fontface="bold"))
    x <- seq(103,w-22,length.out=length(ix)); y0 <- max(37,(h-52)/2)
    tx("EC cluster",12,y0,9,soft,TRUE); tx(d$ids,x,y0,9,soft,TRUE,"centre")
    ln(9,y0+12,w-9,y0+12)
    tx("Clozapine-up",12,y0+26,9); tx(d$counts$up[ix],x,y0+26,10,just="centre")
    tx("Clozapine-down",12,y0+52,9); tx(d$counts$down[ix],x,y0+52,10,just="centre")
    return(invisible(NULL))
  }
  top <- 18
  tx("C",18,top,14,bold=TRUE)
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

s6_width <- function(genes,h) {
  default <- max(842,ceiling(h*842/595))
  if (!length(genes)) return(default)
  probe <- tempfile("s6-width-",fileext=".pdf"); grDevices::cairo_pdf(probe); device <- grDevices::dev.cur()
  on.exit({if (device %in% grDevices::dev.list()) grDevices::dev.off(device); unlink(probe)})
  widths <- vapply(genes,function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s,
    gp=grid::gpar(fontfamily="sans",fontsize=9))),"bigpts",valueOnly=TRUE),numeric(1))
  max(default,ceiling(36+4*(79+max(widths)*1.08+12)))
}

# Publish this figure's own files only. Previous generated files remain recoverable.
fig_publish_fixed <- function(stage,dest,id,keys) {
  stopifnot(identical(id,"figureS6"), identical(basename(dest),id), identical(keys,c("A","B","C")))
  main <- c(paste0(id,c(".pdf",".tiff")),"status.tsv","title.txt")
  panels <- file.path("panels",as.vector(outer(paste0(id,"_",keys),c(".pdf",".tiff"),paste0)))
  side <- c("panels/figureS6_B_counts.csv","panels/figureS6_C_tiles.tsv")
  mandatory <- c(main,panels,side)
  fresh <- list.files(stage,recursive=TRUE)
  can_manage <- function(z) z %in% mandatory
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

# EC_MARKERS_S6A_V1
s6_A <- function() {
  # EC_TARGET_SPLIT_V1
  f6_ids <- c("0","4","5","9","17")
  obj <- ec_obj()
  modules <- list(
    "Type 1 activation"=list("PLC-\u03b2"=c("Gnai1",paste0("Plcb",1:4),paste0("Calm",1:3),"Mylk"),
      "Rho GEF"=c("Gnai2","Gnai3","Arhgef1","Arhgef2","Rock1","Rock2","Ppp1r12a"),Targets=c("Myh9","Myh10","Myh11","Vwf","Selp")),
    "Type 2 activation"=list(TNF=c("Tnf","Tnfrsf1a","Tnfrsf1b","Ripk1","Ripk3","Tradd","Traf2","Map3k1","Map3k2","Mapk8","Mapk9","Mapk10"),
      "IL-1\u03b2"=c("Il1b","Il1r1","Il1rap","Myd88","Irak1","Irak2","Irak4","Traf6","Mapk1","Mapk3","Mapk14"),
      Targets=c("Nfkbia","Nfkb1","Nfkb2","Fos","Jun","Icam1","Vcam1","Sele")))
  genes <- intersect(unique(unlist(modules,use.names=FALSE)),rownames(obj[["COBRA"]]))
  if (!length(genes)) stop("No activation genes in the COBRA assay.")
  avg <- Seurat::AverageExpression(obj,assays="COBRA",features=genes,group.by="COBRA_snn_res.0.5",slot="data",return.seurat=TRUE,verbose=FALSE)
  avg <- Seurat::ScaleData(avg,assay="COBRA",features=genes,verbose=FALSE)
  mat <- as.matrix(Seurat::GetAssayData(avg,assay="COBRA",slot="scale.data"))
  colnames(mat) <- sub("^g(?=[0-9]+$)","",colnames(mat),perl=TRUE)
  if (anyDuplicated(colnames(mat)) || !setequal(colnames(mat),f6_ids)) stop("Unexpected activation matrix cluster IDs.")
  mat <- mat[,f6_ids,drop=FALSE] # Reorder expression values by ID, not just the printed labels.
  modules <- lapply(modules,function(g) g[names(g)!="Targets"])
  stopifnot(identical(unname(lengths(modules)),c(2L,2L)))
  header_col <- setNames(scales::hue_pal()(5),c("0","4","5","9","17")) # Preserve the original color of every cluster.
  plots <- lapply(names(modules),function(title) {
    a <- modules[[title]]; gs <- unlist(a,use.names=FALSE); block <- rep(names(a),lengths(a)); strips <- c("",names(a))
    missing <- setdiff(gs,rownames(mat))
    if (length(missing)) warning("Unavailable activation markers: ",paste(missing,collapse=", "))
    d <- expand.grid(gene=gs,cluster=f6_ids,stringsAsFactors=FALSE)
    d$val <- mat[cbind(match(d$gene,rownames(mat)),match(d$cluster,colnames(mat)))]
    d$module <- factor(block[match(d$gene,gs)],levels=strips)
    d$gene <- factor(d$gene,levels=c(rev(gs),".cluster")); d$cluster <- factor(d$cluster,levels=f6_ids)
    p <- ggplot(d,aes(cluster,gene,fill=val)) + geom_tile() + facet_grid(module~.,scales="free_y",space="free_y") +
      scale_x_discrete(position="top",limits=f6_ids,expand=c(0,0)) + scale_y_discrete(expand=c(0,0),labels=function(x) ifelse(x==".cluster","",x)) +
      scale_fill_gradient2(low="magenta",mid="black",high="yellow",midpoint=0,limits=c(-2.5,2.5),oob=scales::squish,na.value="grey80") +
      labs(x=NULL,y=NULL,title=title,fill="Expression\n(z-score)") + ec_theme(10) +
      theme(strip.background=element_blank(),strip.text.y=element_text(size=9),axis.ticks=element_blank(),axis.line=element_blank(),
        axis.text.y=element_text(size=9),axis.text.x=element_text(size=8,angle=45,hjust=0),legend.position="bottom",
        legend.title=element_text(size=8),legend.text=element_text(size=8))
    for (id in f6_ids) {
      hdr <- data.frame(cluster=factor(id,levels=f6_ids),gene=factor(".cluster",levels=levels(d$gene)),module=factor("",levels=strips))
      p <- p + geom_tile(data=hdr,aes(cluster,gene),inherit.aes=FALSE,fill=unname(header_col[id]))
    }
    p
  })
  cowplot::plot_grid(plotlist=plots,nrow=1)
}

s6_run <- function() {
  if (!capabilities("cairo") || !requireNamespace("ragg",quietly=TRUE)) stop("Cairo PDF and ragg are required.")
  base <- fig_output_root(); dir.create(base,recursive=TRUE,showWarnings=FALSE)
  stage <- tempfile(".ec-S6-stage-",tmpdir=base)
  if (!dir.create(stage)) stop("Cannot stage Supplementary Figure 6.")
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  panels <- file.path(stage,"panels"); dir.create(panels)
  d <- s6_data(); max_rows <- max(1L,d$pos$row)
  # 166 genes fit on A4 landscape; larger inputs enlarge the sheet at the same type size.
  h <- max(595,151+(max_rows-1L)*10+5+29); w <- s6_width(d$genes,h)
  write.csv(d$counts,file.path(panels,"figureS6_B_counts.csv"),row.names=FALSE)
  write.table(d$t,file.path(panels,"figureS6_C_tiles.tsv"),row.names=FALSE,sep="\t",na="NA")
  ch <- 410; gap <- 12; bw <- 310; aw <- w-gap-bw; cp <- s6_A()
  fig_save_pair(panels,"figureS6_B",bw/72,130/72,function() s6_draw(d,"counts",bw,130))
  drawA <- function() {
    grid::grid.text("A",x=grid::unit(18,"bigpts"),y=grid::unit(1,"npc")-grid::unit(10,"bigpts"),
                    just=c("left","top"),gp=grid::gpar(fontsize=14,fontface="bold"))
    grid::pushViewport(grid::viewport(y=.475,width=.96,height=.92)); on.exit(grid::popViewport())
    grid::grid.draw(ggplot2::ggplotGrob(cp))
  }
  title <- "Supplementary Figure 6. Endothelial activation markers and subcluster DEGs"
  fig_save_pair(panels,"figureS6_A",aw/72,ch/72,drawA)
  fig_save_pair(panels,"figureS6_C",w/72,(h-90)/72,function() s6_draw(d,"degs",w,h-90))
  heights <- c(30,ch,h-90)
  fig_save_pair(stage,"figureS6",w/72,sum(heights)/72,function() {
    lay <- grid::grid.layout(3,3,widths=grid::unit(c(aw,gap,bw),"bigpts"),heights=grid::unit(heights,"bigpts"))
    grid::pushViewport(grid::viewport(layout=lay)); on.exit(grid::popViewport())
    cell <- function(i,j,f) { grid::pushViewport(grid::viewport(layout.pos.row=i,layout.pos.col=j)); on.exit(grid::popViewport()); f() }
    cell(1,1:3,function() grid::grid.text(title,x=grid::unit(18,"bigpts"),just="left",gp=grid::gpar(fontfamily="serif",fontface="bold",fontsize=15)))
    cell(2,1,drawA); cell(2,3,function() s6_draw(d,"counts",bw,ch))
    cell(3,1:3,function() s6_draw(d,"degs",w,h-90))
  })
  writeLines(title,file.path(stage,"title.txt"))
  write.table(data.frame(panel=c("A","B","C"),status="ready",source=c("EC COBRA marker z-scores",d$source,d$source),message=""),file.path(stage,"status.tsv"),row.names=FALSE,sep="\t")
  dest <- file.path(base,"figureS6"); fig_publish_fixed(stage,dest,"figureS6",c("A","B","C"))
  message("COMPLETE: ",file.path(dest,"figureS6.pdf")," (one page, ",length(d$genes)," unique mouse genes)")
}
s6_run()
