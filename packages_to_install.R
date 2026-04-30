# set up the environment
install.packages("renv")
library(renv)
renv::init(bare = TRUE)

install.packages(c(
  "rlang",
  "RColorBrewer",
  "dplyr",
  "tidyr",
  "car",
  "emmeans",
  "forcats",
  "ggplot2",
  "ggpubr",
  "statmod",  #used by limma voom
  "fs",
  "ggstance",
  "pheatmap"
))

install.packages("BiocManager")
BiocManager::install("tximport")
BiocManager::install("limma")
BiocManager::install("rhdf5")
BiocManager::install("edgeR")
BiocManager::install("DESeq2")

renv::snapshot()