# Resolve inputs relative to the repository, not to the original analysis server.
code_dir <- local({
  a <- commandArgs(FALSE); f <- grep("^--file=",a,value=TRUE)
  p <- if (length(f)) sub("^--file=","",f[1]) else if ("-f" %in% a) a[match("-f",a)+1L] else NULL
  if (is.null(p)) normalizePath(".") else dirname(dirname(normalizePath(p,mustWork=TRUE)))
})
project_dir <- if (basename(code_dir) %in% c("codes_public","codes")) dirname(code_dir) else code_dir

library(Seurat) 
library(Matrix)
library(ggplot2)
library(dplyr)
library(tidyverse)

if(R.Version()$major!=4 | sessionInfo()$otherPkgs$Seurat$Version!="4.4.0") quit(save="no")
# R version 4.1.1 and Seurat version 4.4.0

setwd(project_dir)

schizo_m <- readRDS(file.path(project_dir,"04_batchcorrection/schizo_merge_afbc.rds"))
dim(schizo_m)
# 24510 82530

# Caculate celltype frequency
GetCelltypeFreq <- function(dat,groupby="celltype") {
        tdat <- dat@meta.data %>% modify_if(is.character, as.factor)

        if (groupby=="celltype") {
                tmp <- tdat %>% group_by(celltype,pheno,.drop=F) %>% summarize(count = n())
        }

        tmp2 <- tdat %>% group_by(pheno,.drop=F) %>% summarize(count = n())
        tmp3 <- data.frame(tmp,total=tmp2$count)
        celltype_freq <- tmp3[tmp3$total!=0,]
        celltype_freq <- data.frame(celltype_freq,freq=celltype_freq$count/celltype_freq$total)
        return(celltype_freq)
}

celltype_freq <- GetCelltypeFreq(schizo_m,groupby="celltype")
celltype_freq <- data.frame(celltype_freq,label=paste0(round(celltype_freq$freq*100,1), '%'))
write.table(celltype_freq,"results/frequency/celltype.txt",quote=F,row.names=F,sep="\t")

celltype_freq$label[which(celltype_freq$freq < 0.05)] <- NA

library(ggrepel)
options(ggrepel.max.overlaps = Inf)

ggplot(celltype_freq[celltype_freq$pheno=="Control",], aes(x='', y=freq, fill=celltype, color=celltype,label=label))+ geom_bar(stat='identity') + theme_void() + coord_polar('y', start=0,direction=-1) + NoLegend() + geom_text_repel(position=position_stack(vjust=0.5),color='white', size=8)
ggsave("plots/piechart_ctrl_per_celltype.png",height=5, width=5, dpi=300)

ggplot(celltype_freq[celltype_freq$pheno=="Clozapine",], aes(x='', y=freq, fill=celltype, color=celltype,label=label))+ geom_bar(stat='identity') + theme_void() + coord_polar('y', start=0,direction=-1) + NoLegend() + geom_text_repel(position=position_stack(vjust=0.5),color='white', size=8)
ggsave("plots/piechart_cloz_per_celltype.png",height=5, width=5, dpi=300)

df <- schizo_m[[]] %>% count(ind, celltype) %>% group_by(ind) %>% mutate(pct = 100 * n / sum(n), label=ifelse(pct > 5, sprintf("%.1f", pct), "")) %>% ungroup()

ggplot(df, aes(x = factor(ind), y = pct, fill = celltype, group = celltype)) + geom_col(width = 0.9) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 6) + labs(x = "Individual", y = "Frequency (%)", fill = "Celltype") + theme_classic(base_size = 14)
ggsave("plots/barplot_celltype_per_inds.png",height=5, width=15, dpi=300)


# compare frequencies between the two groups
library(MASS)
library(robustbase)

GetCelltypeFreq <- function(dat,groupby) {
        tdat <- dat@meta.data %>% modify_if(is.character, as.factor)

        if(groupby=="cluster") {
                tmp <- tdat %>% group_by(COBRA_snn_res.0.5,ind,pheno,.drop=F) %>% summarize(count = n())
        } else if (groupby=="celltype") {
                tmp <- tdat %>% group_by(celltype,ind,pheno,.drop=F) %>% summarize(count = n())
        }

        tmp2 <- tdat %>% group_by(ind,pheno,.drop=F) %>% summarize(count = n())
        tmp3 <- data.frame(tmp,total=tmp2$count)
        celltype_freq <- tmp3[tmp3$total!=0,]
        celltype_freq <- data.frame(celltype_freq,freq=celltype_freq$count/celltype_freq$total)
        return(celltype_freq)
}

DiffTest_ct <- function(dat,groupby) {

        freq <- GetCelltypeFreq(dat,groupby)

        pvals <- c()
        for (sub in levels(freq[,1])) {
                tmp <- data.frame(freq[freq[,1]==sub,])
                if (sum(tmp$count==0) != 16) {
			tmp$pheno <- ifelse(tmp$pheno=="Clozapine",1,0)
                        res_rlm <- rlm(freq~pheno,tmp)
                        pval <- 2*(1-pt(abs(summary(res_rlm)$coefficients["pheno","t value"]),df=14))
                } else {
                        pval <- NA
                }
                pvals <- c(pvals,pval)
        }

        res <- data.frame(cluster=levels(freq[,1]),pval=pvals)
        return(res)
}

res_freq_celltype <- DiffTest_ct(schizo_m,"celltype") # no significant celltypes
res_freq_celltype$fdr <- p.adjust(res_freq_celltype$pval,method="fdr")
write.table(res_freq_celltype,"results/frequency/celltype_pvaltable.txt",quote=F,row.names=F,sep="\t")

res_freq_cluster <- DiffTest_ct(schizo_m,"cluster")
res_freq_cluster$fdr <- p.adjust(res_freq_cluster$pval,method="fdr")
write.table(res_freq_cluster,"results/frequency/cluster_pvaltable.txt",quote=F,row.names=F,sep="\t")

