# Figure 7: reproduce the manuscript panel from separate batch-level CellChat fits.
# Run from codes/: Rscript figure_scripts/figure7.R  (default p < 0.05; optional sensitivity: 0.01).
# Standalone: run from the project root, codes/, or figure_scripts/, or set FIG_PROJECT_ROOT.
v6_project <- function() {
  explicit <- Sys.getenv("FIG_PROJECT_ROOT")
  if (nzchar(explicit)) return(normalizePath(explicit,mustWork=TRUE))
  args <- commandArgs(FALSE)
  pos <- which(args %in% c("-f","--file"))
  files <- c(sub("^--file=","",args[startsWith(args,"--file=")]),args[pos[pos<length(args)]+1L])
  starts <- unique(c(getwd(),dirname(files[file.exists(files)])))
  for (start in starts) {
    d <- normalizePath(start)
    repeat {
      if (dir.exists(file.path(d,"plots","cci_v6")) ||
          dir.exists(file.path(d,"codes","figure_scripts"))) return(d)
      parent <- dirname(d); if (parent==d) break
      d <- parent
    }
  }
  stop("Set FIG_PROJECT_ROOT to the clozapine project directory.")
}

v6_save <- function(out,stem,w,h,draw) {
  if (!dir.exists(out) && !dir.create(out,recursive=TRUE)) stop("Cannot create ",out)
  if (!capabilities("cairo")) stop("The R build needs Cairo (no X11 is used).")
  dpi <- suppressWarnings(as.integer(Sys.getenv("FIG_DPI","600")))
  if (is.na(dpi) || dpi < 300L || dpi > 1200L) stop("Set FIG_DPI to 300–1200.")
  save_one <- function(ext) {
    path <- file.path(out,paste0(stem,".",ext))
    if (ext=="pdf") grDevices::cairo_pdf(path,width=w,height=h,family="sans",onefile=TRUE)
    else if (requireNamespace("ragg",quietly=TRUE)) {
      ragg::agg_tiff(path,width=w,height=h,units="in",res=dpi,compression="lzw",background="white")
    } else {
      if (!capabilities("tiff")) stop("Headless TIFF output requires Cairo TIFF support or ragg.")
      grDevices::tiff(path,width=w,height=h,units="in",res=dpi,compression="lzw",type="cairo",bg="white")
    }
    dev <- grDevices::dev.cur()
    on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev),add=TRUE)
    grid::grid.newpage(); draw()
    grDevices::dev.off(dev)
    if (!file.exists(path) || !isTRUE(file.size(path)>0)) stop("Empty output: ",path)
  }
  save_one("pdf"); save_one("tiff")
}

v6_write <- function(df,out,filename) utils::write.table(df,file.path(out,filename),sep="\t",
  row.names=FALSE,quote=FALSE,na="NA",fileEncoding="UTF-8")

# Write into a temporary sibling first; keep any previous complete figure recoverable.
v6_publish <- function(base,name,render) {
  stopifnot(name %in% c("figure7","figure7_p001","figureS7","figureS7_p001"))
  if (!dir.exists(base) && !dir.create(base,recursive=TRUE)) stop("Cannot create ",base)
  dest <- file.path(base,name); lock <- paste0(dest,".lock")
  link <- function(x) { y <- Sys.readlink(x); !is.na(y) && nzchar(y) }
  if (link(dest) || (file.exists(dest) && !dir.exists(dest))) stop("Not a regular output directory: ",dest)
  if (!dir.create(lock,showWarnings=FALSE)) stop("Another run may be active: ",lock)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  stage <- tempfile(paste0(".",name,"-stage-"),tmpdir=base)
  if (!dir.create(stage)) stop("Cannot create staging directory.")
  on.exit(if (dir.exists(stage)) unlink(stage,recursive=TRUE),add=TRUE)
  render(stage)
  stem <- sub("_p001$","",name)
  if (!isTRUE(file.size(file.path(stage,paste0(stem,".pdf")))>0) ||
      !length(list.files(stage,pattern="[.]tiff$",recursive=TRUE)) ||
      !length(list.files(file.path(stage,"panels"),pattern="[.]pdf$"))) stop("Missing figure or panel files.")
  backup <- NULL
  if (dir.exists(dest)) {
    prev <- file.path(base,"_previous")
    if (link(prev) || (!dir.exists(prev) && !dir.create(prev))) stop("Cannot back up ",dest)
    backup <- tempfile(paste0(name,"_"),tmpdir=prev)
    if (!file.rename(dest,backup)) stop("Cannot back up ",dest)
  }
  if (!file.rename(stage,dest)) {
    if (!is.null(backup) && !file.rename(backup,dest)) warning("Previous output retained at ",backup)
    stop("Could not publish ",dest)
  }
  if (!is.null(backup)) message("Previous figure: ",backup)
  message("COMPLETE: ",file.path(dest,paste0(stem,".pdf")))
}

# v6 is the pooled, within-batch fit: EC_i = clusters 4/5, EC_o = 0/9/17.
v6_ec <- c("EC_i","EC_o")
v6_mg <- c("M0","M1","M2")
v6_dirs <- c("EC_to_MG","MG_to_EC")
v6_batches <- c("batch1","batch2")
v6_groups <- c(v6_ec,v6_mg)
v6_rawgroups <- c("EC_i","EC_o",v6_mg)
v6_keys <- c("view","dir","id","stratum","favored")
v6_hit <- function(prob,p,cutoff) is.finite(prob) & is.finite(p) & prob>0 & p<cutoff
v6_vote <- function(a,pa,b,pb,cutoff) {
  ok <- is.finite(a) & is.finite(pa) & is.finite(b) & is.finite(pb)
  x <- v6_hit(a,pa,cutoff); y <- v6_hit(b,pb,cutoff)
  ifelse(!ok,0L,ifelse(x & (!y | a>=2*b),1L,ifelse(y & (!x | b>=2*a),-1L,0L)))
}
v6_empty <- function() data.frame(batch=character(),view=character(),dir=character(),id=character(),
                                  stratum=character(),favored=character(),stringsAsFactors=FALSE)
v6_fields <- function(x,required,where) {
  missing <- setdiff(required,names(x))
  if(length(missing)) stop(where,": missing ",paste(missing,collapse=", "),call.=FALSE)
}
v6_sizes <- function(n,batch,allow_missing=FALSE) {
  v <- as.numeric(n[v6_rawgroups])
  if(!allow_missing && (any(!is.finite(v)) || any(v<0 | v!=floor(v))))
    stop(batch,": missing/invalid group sizes in the pooled v6 inputs.")
  data.frame(batch=batch,group=v6_groups,n_cells=v,stringsAsFactors=FALSE)
}
v6_edges <- function(batch,dir,id,pathway,lr,ec,mg,prob,p) {
  data.frame(batch=batch,dir=dir,id=as.character(id),pathway=as.character(pathway),lr=as.character(lr),
             ec=ec,mg=mg,prob=as.numeric(prob),p=as.numeric(p),stringsAsFactors=FALSE)
}
v6_check_edges <- function(d,b) {
  keys <- c("id","ec","mg","dir")
  if(!nrow(d) || anyNA(d[c(keys,"pathway","lr")]) ||
     any(!nzchar(d$id) | !nzchar(d$pathway) | !nzchar(d$lr)) ||
     anyDuplicated(d[keys]) || !setequal(d$dir,v6_dirs) ||
     !setequal(d$ec,v6_ec) || !setequal(d$mg,v6_mg) ||
     nrow(d)!=length(unique(d$id))*length(v6_dirs)*length(v6_ec)*length(v6_mg))
    stop(b,": incomplete or duplicate v6 interaction × direction × EC × MG rows.")
  if(any(is.infinite(d$prob) | is.infinite(d$p)) || any(d$prob<0 | d$p<0 | d$p>1,na.rm=TRUE))
    stop(b,": invalid communication probabilities or p-values.")
  invisible(d)
}

# The original plot_selected() saves every tested LR x MG combination in
# details, not only the subset in lr or flagged by LR_selected. Preserve NAs.
v6_read_screen <- function(file,b,main) {
  x <- readRDS(file); s <- x$settings; folder <- dirname(file)
  if(!identical(as.character(s$ec),c("EC_i","EC_o")) || !setequal(as.character(s$mg),v6_mg) ||
     (main && (!isTRUE(s$fold_cutoff==2) || !isTRUE(s$min_mg==2) || !is.numeric(s$p_cutoff) ||
     length(s$p_cutoff)!=1L || !is.finite(s$p_cutoff) || s$p_cutoff<=0 || s$p_cutoff>=1)))
    stop("Unexpected EC/MG settings in ",file)
  to_edges <- function(dir) {
    d <- x$screens[[dir]]$details
    cols <- c("interaction_name","interaction_name_2","pathway_name","MG",if(main) "LR_selected",
              "prob_EC_i","p_EC_i","prob_EC_o","p_EC_o")
    v6_fields(d,cols,paste(file,dir))
    rawcols <- c("prob_EC_i","p_EC_i","prob_EC_o","p_EC_o")
    if(!nrow(d) || !all(vapply(d[rawcols],is.numeric,logical(1))) ||
       (main && (!is.logical(d$LR_selected) || anyNA(d$LR_selected))) || anyNA(d$interaction_name) || anyNA(d$MG))
      stop("Invalid full pair-score fields in ",file,": ",dir)
    # Validate the stored flags against the raw estimates at the CACHE threshold,
    # separately from the cutoff subsequently used by either figure.
    if(main) {
      vote <- v6_vote(d$prob_EC_i,d$p_EC_i,d$prob_EC_o,d$p_EC_o,s$p_cutoff)
      keep <- ave(vote,as.character(d$interaction_name),FUN=function(z) max(sum(z==1L),sum(z== -1L))>=2L)
      if(!all(d$LR_selected==as.logical(keep))) stop("Inconsistent raw scores and LR_selected in ",file,": ",dir)
    }
    manifest <- file.path(folder,paste0(dir,"_LR_screening.csv"))
    if(file.exists(manifest)) {
      tab <- utils::read.csv(manifest,stringsAsFactors=FALSE,check.names=FALSE)
      v6_fields(tab,"interaction_name",manifest)
      if(anyDuplicated(tab$interaction_name) || !setequal(tab$interaction_name,d$interaction_name))
        stop("The full LR roster and cached scores differ: ",manifest)
    } else if(!main || all(d$LR_selected)) stop("Cannot verify the complete LR roster from this cache: ",file)
    do.call(rbind,lapply(seq_along(v6_ec),function(j) {
      tag <- c("EC_i","EC_o")[j]
      v6_edges(b,dir,d$interaction_name,d$pathway_name,d$interaction_name_2,v6_ec[j],as.character(d$MG),
               d[[paste0("prob_",tag)]],d[[paste0("p_",tag)]])
    }))
  }
  edges <- do.call(rbind,lapply(v6_dirs,to_edges)); v6_check_edges(edges,b)
  sf <- file.path(folder,"group_sizes.csv")
  if(file.exists(sf)) {
    z <- utils::read.csv(sf,stringsAsFactors=FALSE,check.names=FALSE); v6_fields(z,c("group","n_cells"),sf)
    if(anyDuplicated(z$group) || !is.numeric(z$n_cells)) stop("Invalid group sizes: ",sf)
    sizes <- v6_sizes(setNames(z$n_cells,z$group),b)
  } else {
    if(main) stop("Missing ",sf," (needed for the MG-state screen).")
    sizes <- v6_sizes(setNames(rep(NA_real_,5),v6_rawgroups),b,TRUE); sf <- NA_character_
  }
  list(edges=edges,sizes=sizes,inputs=data.frame(batch=b,source="v6 pooled: all raw scores in screening_results",path=file,size_path=sf))
}

v6_raw_annotation <- function(obj,ids) {
  a <- data.frame(id=ids,pathway=NA_character_,lr=NA_character_,stringsAsFactors=FALSE)
  for(tab in list(obj@LR$LRsig,obj@DB$interaction)) {
    if(is.null(tab) || !nrow(tab)) next
    tab <- as.data.frame(tab); ix <- match(ids,rownames(tab))
    if("interaction_name" %in% names(tab)) {
      id <- as.character(tab$interaction_name); key <- match(ids,id)
      if(anyDuplicated(id[id %in% ids])) stop("Ambiguous LR IDs in the CellChat annotations.")
      ix[!is.na(key)] <- key[!is.na(key)]
    }
    for(nm in c("pathway","lr")) {
      from <- if(nm=="pathway") "pathway_name" else "interaction_name_2"
      if(!from %in% names(tab)) next
      v <- as.character(tab[[from]][ix]); ok <- is.na(a[[nm]]) & !is.na(v) & nzchar(v)
      a[[nm]][ok] <- v[ok]
    }
  }
  if(anyNA(a$pathway)) stop("No pathway annotation in the v6 CellChat database for ",paste(head(a$id[is.na(a$pathway)]),collapse=", "))
  a$lr[is.na(a$lr)] <- a$id[is.na(a$lr)]
  a
}
v6_read_raw <- function(file,b) {
  if(!requireNamespace("CellChat",quietly=TRUE)) stop("CellChat is required to read the fitted RDS: ",file)
  obj <- readRDS(file)
  if(!inherits(obj,"CellChat") || is.list(obj@idents)) stop("Expected an unmerged v6 CellChat fit in ",file)
  prob <- obj@net$prob; pv <- obj@net$pval
  for(ar in list(prob,pv)) {
    dn <- dimnames(ar)
    if(length(dim(ar))!=3L || length(dn)!=3L || !is.numeric(ar) ||
       any(vapply(dn,function(z) !length(z) || anyNA(z) || any(!nzchar(z)) || anyDuplicated(z)>0L,logical(1))) ||
       !setequal(dn[[1]],v6_rawgroups) || !setequal(dn[[2]],v6_rawgroups))
      stop("Expected all five v6 groups and unfiltered per-LR CellChat arrays: ",file)
  }
  ids <- dimnames(prob)[[3]]
  if(!setequal(ids,dimnames(pv)[[3]])) stop("Prob/p-value LR rosters differ in ",file)
  a <- v6_raw_annotation(obj,ids); out <- list()
  for(dir in v6_dirs) for(j in seq_along(v6_ec)) for(m in v6_mg) {
    e <- v6_rawgroups[j]; src <- if(dir=="EC_to_MG") e else m; dst <- if(dir=="EC_to_MG") m else e
    out[[length(out)+1L]] <- v6_edges(b,dir,ids,a$pathway,a$lr,v6_ec[j],m,prob[src,dst,ids],pv[src,dst,ids])
  }
  edges <- do.call(rbind,out); v6_check_edges(edges,b)
  sizes <- v6_sizes(table(obj@idents),b)
  list(edges=edges,sizes=sizes,inputs=data.frame(batch=b,source="v6 pooled: fitted CellChat net",path=file,size_path=file))
}

v6_classify <- function(edges,sizes,cutoff=.05) {
  selected <- v6_empty()
  for(b in v6_batches) for(dir in v6_dirs) {
    d <- edges[edges$batch==b & edges$dir==dir,,drop=FALSE]; ids <- unique(d$id)
    if(!length(ids)) next
    sz <- sizes[sizes$batch==b,,drop=FALSE]; ns <- setNames(sz$n_cells,sz$group)
    get <- function(e,m) {
      g <- d[d$ec==e & d$mg==m,,drop=FALSE]; at <- match(ids,g$id)
      if(anyNA(at) || anyDuplicated(g$id)) stop("Incomplete paired grid for ",b," ",dir," ",e," ",m)
      g[at,c("prob","p"),drop=FALSE]
    }
    vote <- function(a,b) v6_vote(a$prob,a$p,b$prob,b$p,cutoff)
    add <- function(view,stratum,favored) {
      i <- which(!is.na(favored)); if(!length(i)) return(NULL)
      data.frame(batch=b,view=view,dir=dir,id=ids[i],stratum=stratum,favored=favored[i],stringsAsFactors=FALSE)
    }
    ev <- do.call(cbind,lapply(v6_mg,function(m) vote(get(v6_ec[1],m),get(v6_ec[2],m))))
    favored <- ifelse(rowSums(ev==1L)>=2L,v6_ec[1],ifelse(rowSums(ev== -1L)>=2L,v6_ec[2],NA_character_))
    selected <- rbind(selected,add("EC","all",favored))
    for(e in v6_ec) {
      if(!all(is.finite(ns[c(e,v6_mg)]) & ns[c(e,v6_mg)]>10)) next
      m0 <- get(e,"M0"); u <- vote(m0,get(e,"M1")); v <- vote(m0,get(e,"M2"))
      favored <- ifelse(u==1L & v==1L,"M0",ifelse(u== -1L & v== -1L,"M1/M2",NA_character_))
      selected <- rbind(selected,add("MG",e,favored))
    }
  }
  common <- merge(selected[selected$batch==v6_batches[1],v6_keys,drop=FALSE],
                  selected[selected$batch==v6_batches[2],v6_keys,drop=FALSE],by=v6_keys)
  list(selected=selected,common=common)
}

v6_load <- function(project,data_root,cutoff=.05,s7_cutoff=.05,main=TRUE) {
  stopifnot(length(cutoff)==1L,length(s7_cutoff)==1L,is.finite(cutoff),is.finite(s7_cutoff),
            cutoff>0,cutoff<1,s7_cutoff>0,s7_cutoff<1)
  runs <- lapply(seq_along(v6_batches),function(i) {
    b <- v6_batches[i]
    roots <- unique(c(project,data_root)); roots <- roots[!is.na(roots) & nzchar(roots)]
    caches <- file.path(roots,"plots","cci_v6",b,"screening_results.rds")
    for(f in caches[file.exists(caches)]) {
      y <- tryCatch(v6_read_screen(f,b,main),error=function(e) e)
      if(!inherits(y,"error")) {message("Reading pooled v6 ",b,": ",f); return(y)}
      warning("Cannot use cached all-pair scores (",conditionMessage(y),"); trying the fitted v6 object.",call.=FALSE)
    }
    choices <- file.path(roots,"10_cci",sprintf("cellchat_%d_v6.rds",i))
    present <- choices[file.exists(choices)]
    if(!length(present)) stop("No usable pooled v6 input for ",b,". Checked ",paste(c(caches,choices),collapse=", "),call.=FALSE)
    message("Reading pooled v6 ",b,": ",present[1]); v6_read_raw(present[1],b)
  })
  bind <- function(nm) do.call(rbind,lapply(runs,"[[",nm))
  d <- bind("edges"); sizes <- bind("sizes")
  if(anyDuplicated(unique(d[c("id","pathway","lr")])$id)) stop("Inconsistent LR annotations across the v6 batches.")
  d$shown_main <- v6_hit(d$prob,d$p,cutoff); d$shown_s7 <- v6_hit(d$prob,d$p,s7_cutoff)
  selections <- if(main) v6_classify(d,sizes,cutoff) else list(selected=v6_empty(),common=v6_empty()[v6_keys])
  c(list(edges=d,sizes=sizes,inputs=bind("inputs")),selections)
}

# Aggregate only detected edges in the selected roster for this batch.
v7_chord_edges <- function(cells) {
  g <- c("dir","batch","pathway","ec","mg")
  v6_fields(cells,c(g,"id","prob","detected"),"Selected interaction scores")
  if (anyNA(cells[c(g,"id","detected")]) || !is.logical(cells$detected) ||
      anyDuplicated(cells[c("dir","batch","ec","mg","id")])) stop("Invalid or duplicated cells in chord input.")
  d <- cells[cells$detected,,drop=FALSE]
  if (!nrow(d)) {z <- d[g]; z$weight <- numeric(); z$n_lr <- integer(); return(z)}
  if (any(!is.finite(d$prob) | d$prob<=0)) stop("Detected LR probabilities must be positive and finite.")
  z <- stats::aggregate(data.frame(weight=d$prob,n_lr=rep.int(1L,nrow(d))),by=d[g],FUN=sum)
  rownames(z) <- NULL; z
}

# Compare detection masks across batches without any endothelial/microglial preference screen.
v7_pattern_select <- function(data,cutoff=.05) {
  stopifnot(is.numeric(cutoff),length(cutoff)==1L,is.finite(cutoff),cutoff>0,cutoff<1)
  key <- c("dir","id"); labels <- c("pathway","lr"); grid <- c("batch","ec","mg")
  fields <- c(key,labels,grid,"prob","p")
  if (!is.data.frame(data$edges)) stop("Full CellChat scores are required.")
  v6_fields(data$edges,fields,"CellChat scores")
  e <- data$edges[,fields,drop=FALSE]
  for (k in c(key,labels,grid)) e[[k]] <- as.character(e[[k]])
  if (anyNA(e[c(key,labels,grid)]) || any(!nzchar(e$id) | !nzchar(e$pathway) | !nzchar(e$lr)) ||
      any(!e$dir %in% v6_dirs) || any(!e$batch %in% v6_batches) || any(!e$ec %in% v6_ec) ||
      any(!e$mg %in% v6_mg) || anyDuplicated(e[c(key,grid)]) || !is.numeric(e$p) || !is.numeric(e$prob) ||
      any(is.infinite(e$prob) | is.infinite(e$p)) || any(e$prob<0 | e$p<0 | e$p>1,na.rm=TRUE))
    stop("Invalid or duplicated directional LR scores.")
  e$detected <- v6_hit(e$prob,e$p,cutoff)
  audit <- unique(e[c(key,labels)])
  if (anyDuplicated(audit[key])) stop("Inconsistent pathway or LR label for the same direction and LR ID.")
  audit <- audit[order(match(audit$dir,v6_dirs),audit$pathway,audit$lr,audit$id,method="radix"),,drop=FALSE]
  n <- nrow(audit)
  for (k in c("mask_batch1","mask_batch2","match_class","reason")) audit[[k]] <- character(n)
  for (k in c("n_batch1","n_batch2","n_shared","n_union","n_diff")) audit[[k]] <- integer(n)
  audit$retained <- logical(n)
  if (!n) return(list(cells=e,audit=audit))

  ids <- audit[key]; ids$ix <- seq_len(n)
  d <- merge(e,ids,by=key,sort=FALSE)
  col <- (match(d$batch,v6_batches)-1L)*6L+(match(d$ec,v6_ec)-1L)*3L+match(d$mg,v6_mg)
  mask <- matrix(NA_integer_,nrow=n,ncol=12L)
  ok <- is.finite(d$prob) & is.finite(d$p)
  mask[cbind(d$ix[ok],col[ok])] <- as.integer(d$detected[ok])
  a <- mask[,1:6,drop=FALSE]; b <- mask[,7:12,drop=FALSE]
  encode <- function(x) { x[is.na(x)] <- "?"; do.call(paste0,as.data.frame(x,stringsAsFactors=FALSE)) }
  audit$mask_batch1 <- encode(a); audit$mask_batch2 <- encode(b)
  complete <- rowSums(is.na(mask))==0L
  audit$n_batch1 <- as.integer(rowSums(a)); audit$n_batch2 <- as.integer(rowSums(b))
  audit$n_shared <- as.integer(rowSums(a==1L & b==1L)); audit$n_union <- as.integer(rowSums(a==1L | b==1L))
  audit$n_diff <- as.integer(rowSums(a!=b))
  for (k in c("n_shared","n_union","n_diff")) audit[[k]][!complete] <- NA_integer_
  audit$retained <- complete & audit$n_shared>=1L & audit$n_diff<=1L
  audit$match_class <- ifelse(audit$retained,ifelse(audit$n_diff==0L,"exact","one_difference"),"not_retained")
  audit$reason <- ifelse(!complete,"unavailable_score",ifelse(audit$n_shared==0L,"no_shared_detection",
                         ifelse(audit$n_diff>1L,"more_than_one_difference","retained")))
  d <- d[order(d$ix,col),,drop=FALSE]
  cells <- d[audit$retained[d$ix],c(fields,"detected"),drop=FALSE]
  stopifnot(!anyNA(audit$retained),nrow(cells)==12L*sum(audit$retained))
  rownames(cells) <- rownames(audit) <- NULL
  list(cells=cells,audit=audit)
}

# Draw one directional row (one batch). The caller supplies the screened LR roster.
v7_row_plan <- function(cells,dir,batch,hi) {
  es <- c("EC_i","EC_o"); ms <- c("M0","M1","M2"); nodes <- c(es,ms)
  stopifnot(dir %in% c("EC_to_MG","MG_to_EC"),batch %in% c("batch1","batch2"),
            length(hi)==1L,is.finite(hi),hi>=0)
  a <- cells[cells$dir==dir & cells$batch==batch,,drop=FALSE]
  stopifnot(all(a$ec %in% es),all(a$mg %in% ms),is.logical(a$detected),!anyNA(a$detected),
            !anyDuplicated(a[c("id","ec","mg")]))
  if (any(a$detected)) stopifnot(all(is.finite(a$prob[a$detected])),all(a$prob[a$detected]>0),
                                 max(a$prob[a$detected])<=hi*(1+1e-12))
  for (k in c("id","lr","pathway","ec","mg")) a[[k]] <- as.character(a[[k]])
  keys <- unique(a[c("id","lr","pathway")])
  stopifnot(!anyNA(keys),!anyDuplicated(keys$id),all(as.integer(table(as.character(a$id)))==6L))
  keys <- keys[order(keys$pathway,keys$lr,keys$id,method="radix"),,drop=FALSE]
  keys$label <- as.character(keys$lr)
  du <- duplicated(keys[c("pathway","lr")]) | duplicated(keys[c("pathway","lr")],fromLast=TRUE)
  if (any(du)) keys$label[du] <- paste0(keys$label[du]," [",keys$id[du],"]")
  paths <- unique(as.character(keys$pathway)); np <- length(paths)
  net <- if (nrow(a)) v7_chord_edges(a) else NULL
  east <- dir=="EC_to_MG"
  title <- paste(if(east) "EC to MG" else "MG to EC","|",if(batch=="batch1") "Batch 1" else "Batch 2")
  # Physical coordinates measured from the panel's upper-left corner.
  u <- function(x) grid::unit(x,"bigpts")
  top <- function(y) grid::unit(1,"npc")-u(y)
  ink <- "#192B35"; line_col <- "#53606A"; faint <- "#E7EBED"
  txt <- function(s,x,y,sz=9,face=1,just="left",rot=0,col=ink) {
    if (length(s)) grid::grid.text(s,u(x),top(y),just=c(just,"centre"),rot=rot,
      gp=grid::gpar(col=col,fontsize=sz,fontface=face,fontfamily="sans"))
  }
  line <- function(x,y,xx,yy,col=faint,lwd=.55)
    grid::grid.segments(u(x),top(y),u(xx),top(yy),gp=grid::gpar(col=col,lwd=lwd))
  rect <- function(x,y,w,h,fill=NA,border=NA,lwd=.65)
    grid::grid.rect(u(x),top(y),u(w),u(h),just=c("left","top"),
                    gp=grid::gpar(fill=fill,col=border,lwd=lwd))
  poly <- function(q,col) grid::grid.polygon(u(q[,1]),top(q[,2]),gp=grid::gpar(fill=col,col=NA))
  measure <- function(s,sz,face=1) {
    if (!length(s)) return(0)
    max(vapply(unique(s),function(v) grid::convertWidth(grid::grobWidth(grid::textGrob(v,
      gp=grid::gpar(fontsize=sz,fontfamily="sans",fontface=face))),"bigpts",valueOnly=TRUE),numeric(1)))
  }
  dims <- local({
    grDevices::pdf(NULL)
    tryCatch(list(lr=measure(keys$label,9),path=vapply(paths,measure,numeric(1),sz=8),
                  wheel=measure(paths,10,2),edge=measure(c("EC_o -> M0","M0 -> EC_o"),8)),
             finally=grDevices::dev.off())
  })
  left <- max(100,ceiling(dims$lr)+12); pitch <- 25; gx <- left; end <- gx+6*pitch
  wdot <- max(304,end+19); xc <- gx+(seq_len(6)-.5)*pitch
  path_id <- match(keys$pathway,paths)
  # Minimum height per facet allows the rotated pathway strip to remain legible.
  gh <- vapply(seq_along(paths),function(j) max(sum(path_id==j)*14+4,dims$path[j]+6,20),numeric(1))
  starts <- if (np) 65+c(0,head(cumsum(gh+3),-1L)) else numeric()
  floor_y <- if (np) tail(starts+gh,1L) else 81
  n_wheel_col <- 2L; wheel_h <- 132
  slot_w <- max(154,ceiling(dims$wheel)+12); wchord <- n_wheel_col*slot_w+8
  h <- max(floor_y+dims$edge+14,28L+max(1L,ceiling(np/n_wheel_col))*wheel_h,132)
  cols <- expand.grid(mg=ms,ec=es,stringsAsFactors=FALSE)
  labels <- if(east) paste(cols$ec,cols$mg,sep=" -> ") else paste(cols$mg,cols$ec,sep=" -> ")
  nodecol <- setNames(c("#E5AF61","#E364AD","#D95647","#A255AB","#3DA96A"),nodes)
  pal <- grDevices::colorRampPalette(c("#524A88","#2D87AC","#73C6AD","#F9E893","#F39C53","#B31B47"))(160)
  shade <- function(x) pal[1L+pmin(length(pal)-1L,round((length(pal)-1L)*x/max(hi,.Machine$double.xmin)))]
  panel_head <- function(tag) {
    if (length(tag) && nzchar(tag)) txt(tag,4,11,15,2)
    txt(title,if(length(tag) && nzchar(tag)) 26 else 5,11,11,2)
  }
  prob_key <- function() {
    if (hi<=0) return(invisible(NULL))
    x <- gx+8; w <- 6*pitch-16; mid <- x+w/2; step <- w/length(pal)
    txt("Comm. prob.",mid,30,8.5,1,"centre")
    rect(x+(seq_along(pal)-1)*step,38,step+.07,6,pal)
    fmt <- function(v) if (v==0) "0" else format(signif(v,3),trim=TRUE,scientific=(abs(v)<.001))
    txt(vapply(hi*c(0,.5,1),fmt,character(1)),x+c(0,.5,1)*w,52,7.3,1,"centre")
  }
  dot <- function(tag="") {
    panel_head(tag); prob_key()
    if (!np) { txt("No shared pairs",5,74,9); return(invisible(NULL)) }
    for (j in seq_along(paths)) {
      idx <- which(path_id==j); yt <- starts[j]; ht <- gh[j]; yb <- yt+ht
      rr <- yt+ht/2 + (seq_along(idx)-(length(idx)+1)/2)*14
      rect(gx,yt,6*pitch,ht,"white",line_col)
      line(xc,yt,xc,yb)
      if (length(idx)>1L) line(gx,head(rr,-1)+7,end,head(rr,-1)+7)
      txt(keys$label[idx],gx-5,rr,9,1,"right")
      txt(paths[j],end+7,yt+ht/2,8,1,"centre",270)
      b <- a[a$detected & a$id %in% keys$id[idx],,drop=FALSE]
      if (nrow(b)) {
        ix <- (match(b$ec,es)-1L)*3L+match(b$mg,ms)
        grid::grid.circle(u(xc[ix]),top(rr[match(b$id,keys$id[idx])]),r=u(2.65),
                          gp=grid::gpar(col=NA,fill=shade(b$prob)))
      }
    }
    txt(labels,xc,floor_y+4,8,1,"right",90)
    invisible(NULL)
  }
  arc <- function(x,y,r,t1,t2,n=35L) {
    th <- seq(t1,t2,length.out=n)*pi/180
    cbind(x+r*cos(th),y-r*sin(th))
  }
  bez <- function(a,b,xc,yc) {
    t <- seq(0,1,length.out=30); s <- 1-t
    s^3 %o% a + t^3 %o% b + (3*s*t) %o% c(xc,yc)
  }
  wheel <- function(path,x,y) {
    z <- net[net$pathway==path & net$weight>0,,drop=FALSE]
    txt(path,x,y+8,10,2,"centre")
    if (!nrow(z)) {txt("No qualifying edges",x,y+67,8.5,1,"centre"); return(invisible(NULL))}
    z$ec <- as.character(z$ec); z$mg <- as.character(z$mg)
    src <- if(east) z$ec else z$mg; dst <- if(east) z$mg else z$ec
    z <- z[order(match(src,nodes),match(dst,nodes)),,drop=FALSE]
    stopifnot(all(is.finite(z$weight)),all(z$weight>0),!anyDuplicated(z[c("ec","mg")]))
    w <- vapply(nodes,function(g) sum(z$weight[z$ec==g | z$mg==g]),numeric(1))
    # Each edge consumes the same angular width at both endpoints. The minimum
    # sector arc leaves zero-weight groups visible, without manufacturing links.
    gap <- 5; base <- 18; scale <- (360-length(nodes)*(gap+base))/sum(w)
    span <- base+scale*w; start <- setNames(92-c(0,head(cumsum(span+gap),-1L)),nodes)
    pos <- start-base/2; mid <- start-span/2; yc <- y+74; r <- 35
    for (i in seq_len(nrow(z))) {
      nd <- if(east) c(z$ec[i],z$mg[i]) else c(z$mg[i],z$ec[i]); da <- scale*z$weight[i]
      sa <- arc(x,yc,r,pos[nd[1]],pos[nd[1]]-da); sb <- arc(x,yc,r,pos[nd[2]],pos[nd[2]]-da)
      poly(rbind(sa,bez(sa[nrow(sa),],sb[1,],x,yc),sb,bez(sb[nrow(sb),],sa[1,],x,yc)),
           grDevices::adjustcolor(nodecol[nd[1]],alpha.f=.64))
      pos[nd] <- pos[nd]-da
    }
    for (nd in nodes) {
      st <- start[nd]; en <- st-span[nd]
      poly(rbind(arc(x,yc,r+1,st,en),arc(x,yc,r+4.1,en,st)),nodecol[nd])
    }
    # Keep adjacent, very small sectors' labels separated on each side.
    ang <- mid*pi/180; xx <- x+(r+7)*cos(ang); yy <- yc-(r+7)*sin(ang)
    for (sx in c(-1,1)) {
      ii <- which(if (sx<0) xx<x else xx>=x); ii <- ii[order(yy[ii])]
      if (length(ii)>1L) for (k in 2:length(ii)) yy[ii[k]] <- max(yy[ii[k]],yy[ii[k-1L]]+8.7)
      if (length(ii)) txt(nodes[ii],xx[ii],yy[ii],7.9,1,if(sx<0) "right" else "left")
    }
  }
  chord <- function(tag="") {
    panel_head(tag)
    if (!np) {txt("No shared pairs",5,74,9); return(invisible(NULL))}
    for (j in seq_along(paths)) {
      col <- (j-1L) %% n_wheel_col; row <- (j-1L) %/% n_wheel_col
      x <- if(np==1L) wchord/2 else 4+(col+.5)*slot_w
      wheel(paths[j],x,25+row*wheel_h)
    }
    invisible(NULL)
  }
  list(wdot=wdot,wchord=wchord,h=h,dot=dot,chord=chord)
}

# Use the same selection, row order and probability scale for both batch displays.
v7_selected_pages <- function(data,cutoff,batch) {
  stopifnot(batch %in% v6_batches)
  sel <- data$patterns; stopifnot(is.list(sel),is.data.frame(sel$cells),is.data.frame(sel$audit))
  cells <- sel$cells
  hi <- max(c(0,cells$prob[cells$detected]))
  build <- function(dir) {
    z <- cells[cells$dir==dir,,drop=FALSE]
    ann <- unique(z[c("id","pathway","lr")])
    ann <- ann[order(ann$pathway,ann$lr,ann$id,method="radix"),,drop=FALSE]
    if (!nrow(ann)) return(list(v7_row_plan(z,dir,batch,hi)))
    bundles <- list(); current <- character(); npath <- 0L; cap <- 26L
    flush <- function() {
      if (length(current)) bundles[[length(bundles)+1L]] <<- current
      current <<- character(); npath <<- 0L
    }
    for (path in unique(ann$pathway)) {
      ids <- ann$id[ann$pathway==path]
      if (length(ids)>cap) {
        flush()
        for (group in split(ids,ceiling(seq_along(ids)/cap))) bundles[[length(bundles)+1L]] <- group
      } else {
        if (npath>=6L || length(current)+length(ids)>cap) flush()
        current <- c(current,ids); npath <- npath+1L
      }
    }
    flush()
    lapply(bundles,function(ids) {
      chunk <- z[z$id %in% ids,,drop=FALSE]; p <- v7_row_plan(chunk,dir,batch,hi)
      whole <- z[z$pathway %in% chunk$pathway,,drop=FALSE]
      if (nrow(whole)>nrow(chunk)) {
        # A very long pathway can span dot sheets, but its chord always uses the complete pathway.
        full <- v7_row_plan(whole,dir,batch,hi); p$chord <- full$chord; p$wchord <- full$wchord
      }
      p
    })
  }
  e <- build("EC_to_MG"); m <- build("MG_to_EC")
  both <- c(e,m); wdot <- max(vapply(both,`[[`,numeric(1),"wdot")); wchord <- max(vapply(both,`[[`,numeric(1),"wchord"))
  at <- function(a,j) {if(j>length(a)) return(NULL); p <- a[[j]]; p$left_width <- wdot; p}
  pages <- lapply(seq_len(max(length(e),length(m))),function(j) list(e=at(e,j),m=at(m,j)))
  list(sel=sel,pages=pages,width=wdot+12+wchord,wdot=wdot,wchord=wchord,hi=hi)
}

v7_write_selected <- function(obj,out,stem,batch) {
  s <- obj$sel; b <- s$cells[s$cells$batch==batch,,drop=FALSE]
  v6_write(s$audit,out,paste0(stem,"_pattern_audit.tsv"))
  v6_write(b,out,paste0(stem,"_plotted_scores.tsv"))
  v6_write(v7_chord_edges(b),out,paste0(stem,"_chord_edges.tsv"))
}
v7_place <- function(x,y,w,h,draw) {
  u <- function(x) grid::unit(x,"bigpts")
  grid::pushViewport(grid::viewport(x=u(x),y=grid::unit(1,"npc")-u(y),width=u(w),height=u(h),
    just=c("left","top"),clip="on")); on.exit(grid::popViewport()); draw()
}
v7_draw_row <- function(plan,left_tag,right_tag,x=0,y=0) {
  v7_place(x,y,plan$wdot,plan$h,function() plan$dot(left_tag))
  v7_place(x+plan$left_width+12,y,plan$wchord,plan$h,function() plan$chord(right_tag))
}

# Fixed A/B and C/D, even if a direction has no retained LR.
v6_main <- function(data,out,cutoff=.05) {
  batch <- "batch1"; plan <- v7_selected_pages(data,cutoff,batch)
  panels <- file.path(out,"panels"); dir.create(panels,recursive=TRUE,showWarnings=FALSE)
  v7_write_selected(plan,out,"figure7",batch)
  title <- "Figure 7. Shared endothelial–microglial interactions in batch 1"
  dir_order <- c("m","e")
  panel_tags <- function(k) if(k==dir_order[1L]) c("A","B") else c("C","D")
  header <- 28; gap <- 14
  draw_title <- function() grid::grid.text(title,x=grid::unit(5,"bigpts"),y=grid::unit(1,"npc")-grid::unit(11,"bigpts"),
    just=c("left","centre"),gp=grid::gpar(fontsize=14,fontface=2,fontfamily="serif"))
  heights <- function(r) vapply(r,function(y) y$h,numeric(1))
  pg <- list()
  sheets <- plan$pages
  if (isTRUE(data$mgfirst)) {
    parts <- function(k) Filter(Negate(is.null),lapply(plan$pages,`[[`,k))
    m <- parts("m"); e <- parts("e"); stopifnot(length(m)>0L,length(e)>0L)
    sheets <- c(lapply(head(m,-1L),function(x) list(m=x)),list(list(m=m[[length(m)]],e=e[[1L]])),
                lapply(e[-1L],function(x) list(e=x)))
  }
  for (p in sheets) {
    r <- Filter(Negate(is.null),p[dir_order])
    if (length(r)==2L && (sum(heights(r))+gap+header)>1100) {
      for (tag in names(r)) pg[[length(pg)+1L]] <- r[tag]
    } else pg[[length(pg)+1L]] <- r
  }
  hh <- vapply(pg,function(r) header+sum(heights(r))+gap*(length(r)-1L)+5,numeric(1))
  W <- plan$width
  render <- function(j) {
    draw_title(); y <- header
    for (k in names(pg[[j]])) {
      r <- pg[[j]][[k]]; t <- panel_tags(k)
      v7_draw_row(r,t[1],t[2],y=y); y <- y+r$h+gap
    }
  }
  multi <- function(f,w,h,n,draw) {
    grDevices::cairo_pdf(f,width=w/72,height=h/72,onefile=TRUE)
    tryCatch(for (j in seq_len(n)) {grid::grid.newpage(); draw(j)},finally=grDevices::dev.off())
  }
  if (length(pg)==1L) v6_save(out,"figure7",W/72,hh[1]/72,function() render(1L))
  else {
    for (j in seq_along(pg))
      v6_save(file.path(out,"pages"),sprintf("figure7_p%02d",j),W/72,hh[j]/72,function() render(j))
    multi(file.path(out,"figure7.pdf"),W,max(hh),length(pg),render)
  }
  map <- list()
  for (k in dir_order) {
    jj <- which(vapply(pg,function(r) k %in% names(r),logical(1)))
    rows <- lapply(pg[jj],`[[`,k)
    tags <- panel_tags(k)
    for (i in 1:2) {
      tag <- tags[i]; what <- c("dot","chord")[i]; wfield <- c("wdot","wchord")[i]
      stem <- paste0("figure7_",tag); multiple <- length(rows)>1L
      input_dir <- if(multiple) file.path(panels,"pages") else panels
      for (j in seq_along(rows)) {
        r <- rows[[j]]; name <- if(multiple) sprintf("%s_p%02d",stem,j) else stem
        v6_save(input_dir,name,r[[wfield]]/72,r$h/72,function() r[[what]](tag))
        map[[length(map)+1L]] <- data.frame(panel=tag,sheet=jj[j],batch=batch,
          direction=if(k=="e") "EC_to_MG" else "MG_to_EC",content=what,
          panel_file=paste0(if(multiple) "panels/pages/" else "panels/",name,".pdf"))
      }
      if (multiple) multi(file.path(panels,paste0(stem,".pdf")),max(vapply(rows,`[[`,numeric(1),wfield)),
                          max(heights(rows)),length(rows),function(j) rows[[j]][[what]](tag))
    }
  }
  v6_write(do.call(rbind,map),out,"figure7_panel_map.tsv")
  message("Figure 7: ",sum(plan$sel$audit$retained)," directional pairs retained from ",
          nrow(plan$sel$audit),if(is.null(data$patterns)) " shared-preference candidates." else " tested directional LR IDs.")
  invisible(NULL)
}

v7_contrast_select <- function(data, cutoff=.05) {
  s <- if (is.null(data$ab)) v7_pattern_select(data, cutoff) else data$ab
  a <- s$audit; co <- data$common
  stopifnot(is.data.frame(co), all(v6_keys %in% names(co)))
  key <- function(z) if (nrow(z)) paste(z$dir, z$id, sep="\t") else character()
  effect <- function(view, stratum, high, low) {
    z <- co[co$view==view & co$stratum==stratum, , drop=FALSE]
    stopifnot(!anyDuplicated(key(z)), all(z$favored %in% c(high,low)))
    f <- z$favored[match(key(a),key(z))]
    ifelse(is.na(f), "", ifelse(f==high, "higher", "lower"))
  }
  a$EC_i_effect <- effect("EC","all","EC_i","EC_o")
  a$M0_in_EC_i <- effect("MG","EC_i","M0","M1/M2")
  a$M0_in_EC_o <- effect("MG","EC_o","M0","M1/M2")
  contrast <- nzchar(a$EC_i_effect) | nzchar(a$M0_in_EC_i) | nzchar(a$M0_in_EC_o)
  a$reason[a$retained & !contrast] <- "no_replicated_state_contrast"
  a$retained <- a$retained & contrast
  a$match_class[!a$retained] <- "not_retained"
  s$cells <- s$cells[key(s$cells) %in% key(a[a$retained, , drop=FALSE]), , drop=FALSE]
  stopifnot(nrow(s$cells)==12L*sum(a$retained))
  s$audit <- a; s
}

# One-slot manuscript policy
v7_run_contrast <- function(supp,cut=.05) {
  project <- v6_project(); root <- path.expand(Sys.getenv("FIG_DATA_ROOT",Sys.getenv("CLOZ_DATA",project)))
  base <- path.expand(Sys.getenv("FIG_OUT","figures"))
  if (!startsWith(base,"/")) base <- file.path(project,base)
  d <- v6_load(project,root,cutoff=cut,s7_cutoff=cut,main=TRUE)
  d$ab <- v7_pattern_select(d,cut)
  d$patterns <- v7_contrast_select(d,cut)
  d$mgfirst <- TRUE
  kept <- subset(d$patterns$audit,retained)
  print(table(factor(kept$dir,levels=v6_dirs),factor(kept$match_class,levels=c("exact","one_difference")),
              dnn=c("Direction","Pattern")))
  name <- paste0(if(supp) "figureS7" else "figure7",if(cut==.01) "_p001" else "")
  v6_publish(base,name,function(out) {
    v6_write(d$inputs,out,"input_files.tsv"); v6_write(d$sizes,out,"group_sizes.tsv")
    v6_write(kept,out,"selected_LR.tsv"); v6_write(d$selected,out,"preferences_by_batch.tsv")
    v6_write(data.frame(pheno="all",EC_i="4,5",EC_o="0,9,17",cellchat_p_lt=cut,fold_min=2,min_shared=1,max_discordant=1,
      S7_AB="shared hit; 0 or 1 mismatch; no preference required",F7_and_S7_CD="same mask rule plus replicated EC or M0 preference",equal_prob_required=FALSE,
      EC_rule="EC_i vs EC_o: same sign in >=2/3 MG states per batch",
      MG_rule="M0 vs both M1 and M2 in the same EC group; each group >10 cells",
      rule="EC OR MG; same contrast and sign in both batches; all six scores available in each"),
      out,"settings.tsv")
    if (supp) v6_write(d$ab$audit,out,"S7_AB_pattern_audit.tsv")
    v6_main(d,out,cut)
  })
}

# The manuscript figure and the optional stricter sensitivity run have separate output directories.
v6_cli <- function(supp) {
  args <- commandArgs(trailingOnly=TRUE); args <- args[args!="--overwrite"]
  if (length(args)>0L && identical(tail(args,1L),"contrast")) args <- head(args,-1L)
  if (length(args)>1L || (length(args)==1L && !args %in% c("0.05","0.01")))
    stop("Expected no arguments (manuscript) or one CellChat p-value cutoff: 0.05 or 0.01.")
  v7_run_contrast(supp,if (length(args)) as.numeric(args) else .05)
}

if (sys.nframe()==0L) v6_cli(supp=FALSE)
