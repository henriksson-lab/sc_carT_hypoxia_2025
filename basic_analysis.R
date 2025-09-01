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


#Make plots work properly
options(bitmapType="cairo") 

#Load in some functions for project
source("~/mystore/cartdata/scripts/CarT_project_functions.R")


#no d0, and no d0+i12
deseqDat <- LoadSeuratRds("~/mystore/cartdata/data/tcell_deseqdat_singlets.rds")


#Relook at umap structure
deseqDat <- FindVariableFeatures(deseqDat)
deseqDat <- ScaleData(deseqDat)
deseqDat <- RunPCA(deseqDat)

DimHeatmap(deseqDat, dims = 1:3, cells = 500, balanced = TRUE)
ElbowPlot(deseqDat, ndims = 30)

deseqDat <- FindNeighbors(deseqDat, dims = 1:25)
deseqDat <- FindClusters(deseqDat, resolution = 0.5)
deseqDat <- RunUMAP(deseqDat, dims = 1:20)




#Idents(deseqDat) = 'seurat_clusters'
DimPlot(deseqDat, group.by = 'seurat_clusters')
DimPlot(deseqDat, group.by = "CD_pred")
DimPlot(deseqDat, group.by = "CAR_pred") #Presence of CAR in cell

DimPlot(deseqDat, group.by = "hypoxia")
DimPlot(deseqDat, group.by = "CAR") #CAR type in well
DimPlot(deseqDat, group.by = "donor_id")
DimPlot(deseqDat, group.by = "day")
#DimPlot(deseqDat, group.by = "CD_pred")


deseqDat@meta.data$CAR_pred


deseqDat$hypoxia = factor(deseqDat$hypoxia)
deseqDat$CAR = factor(deseqDat$CAR)
deseqDat$donor_id = factor(deseqDat$donor_id)
deseqDat$day = factor(deseqDat$day)

#Look at which variables are biased towards certain seurat clusters
table(deseqDat$donor_id, deseqDat$seurat_clusters)
table(deseqDat$hypoxia, deseqDat$seurat_clusters)
table(deseqDat$day, deseqDat$seurat_clusters)
table(deseqDat$CAR, deseqDat$seurat_clusters)


