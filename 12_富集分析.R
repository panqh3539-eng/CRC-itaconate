
rm(list=ls())
options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(stringr)
library(ggsci) 
library(patchwork) 
library(ggsci)
library(ggpubr)
library(RColorBrewer) 



load('data/cosg_celltype_marker_cosg.Rdata') 
head(marker_cosg)
symbols_list <-  as.list(as.data.frame(apply(marker_cosg$names,2,head,100)))


library(clusterProfiler)
library(org.Mm.eg.db)
library(ReactomePA)
library(ggplot2)
library(stringr)
enrichment_dir <- "Enrichment_Analysis_Results/"
if (!dir.exists(enrichment_dir)) {
  dir.create(enrichment_dir, recursive = TRUE)
}

source('com_go_kegg_ReactomePA_human.R')

setwd(enrichment_dir)

com_go_kegg_ReactomePA_human(symbols_list, pro='pbmc' )
setwd("../")
