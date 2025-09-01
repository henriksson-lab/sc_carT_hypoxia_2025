### HPC2N: 15 cores will work

#Load packages
library(Seurat)
library(dplyr)
library(SingleCellExperiment)
#library(scDblFinder)
library(ggplot2)
library(DESeq2)
library(pheatmap)
library(tibble)
#library(apeglm)
library(tidyr)
library(gridExtra)
library(sctransform)


#Make plots work properly
options(bitmapType="cairo") 

#Load in some functions for project
source("~/mystore/cartdata/scripts/CarT_project_functions.R")


#no d0, and no d0+i12
#deseqDat <- LoadSeuratRds("~/mystore/cartdata/data/tcell_deseqdat_singlets.rds")
#### subset by cells in here! take metadata later



#Load here to run everything from the beginning
adata <- LoadSeuratRds("~/mystore/cart/allcount_andvirus.Rdata")
adata$cell <- rownames(adata[[]])


#"/home/m/mahogny/mystore/cartdata/data/tCell_adata_with_doublets.rds"

#VST described here https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1874-1
adata@assays$RNA$counts #sparse dgCmatrix




adata <- SCTransform(adata, vars.to.regress = "percent.mt", verbose = FALSE)

adata <- RunPCA(adata, verbose = FALSE)
adata <- RunUMAP(adata, dims = 1:30, verbose = FALSE)

adata <- FindNeighbors(adata, dims = 1:30, verbose = FALSE)
adata <- FindClusters(adata, verbose = FALSE)
DimPlot(adata, label = TRUE)



#is data centered?





