if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("apeglm")
BiocManager::install('glmGamPoi')


#using 15 cores

