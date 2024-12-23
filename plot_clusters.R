# Title     : Annotate genes
# Objective : Create plots of clust output, mostly overlap and eigengenes
# Created by: marcus
# Created on: 19/1/2024
source("configuration.R")

base_path <- file.path('output', "gene_expression_25_36_42")

header_36 <- read.table(file.path(base_path, 'clust_output_H3', '36°C', 'Clusters_Objects.tsv'), header=T, nrow=2, check.names=F, stringsAsFactors = F, sep='\t')
genes_36 <- read.table(file.path(base_path, 'clust_output_H3', '36°C', 'Clusters_Objects.tsv'), header=F, stringsAsFactors = F, sep='\t', skip=2)
colnames(genes_36) <- colnames(header_36)
genes_36 <- lapply(as.list(genes_36), function(x){ x[x != ""]})

header_42 <- read.table(file.path(base_path, 'clust_output_H3', '42°C', 'Clusters_Objects.tsv'), header=T, nrow=2, check.names=F, stringsAsFactors = F, sep='\t')
genes_42 <- read.table(file.path(base_path, 'clust_output_H3', '42°C', 'Clusters_Objects.tsv'), header=F, stringsAsFactors = F, sep='\t', skip=2)
colnames(genes_42) <- colnames(header_42)
genes_42 <- lapply(as.list(genes_42), function(x){ x[x!= ""]})
# assess overlap
lapply(genes_36, function(x){sum(x %in% genes_42[[1]])})
lapply(genes_36, function(x){sum(x %in% genes_42[[2]])})
# Not much overlap, just plot functional enrichment (see enrichment_plots.R) to visualise this.
#
# Plot eigengenes to summarise the dynamics of each cluster.
eigengenes_36 <- read.table(file.path(base_path, 'clust_output_H3', '36°C', 'Eigengenes.tsv'), header=T, stringsAsFactors = F, check.names = F) |>
  tibble::rownames_to_column("Cluster") |>
  dplyr::mutate(temperature="36°C")
eigengenes_42 <- read.table(file.path(base_path, 'clust_output_H3', '42°C', 'Eigengenes.tsv'), header=T, stringsAsFactors = F, check.names = F) |>
  tibble::rownames_to_column("Cluster") |>
  dplyr::mutate(temperature="42°C")
eigengenes <- rbind(eigengenes_36, eigengenes_42) |>
  tidyr::pivot_longer(cols=c("1","2","3","7","10"),  names_to="day", values_to="expression") |>
  dplyr::mutate(day=as.numeric(day))

p <- ggplot2::ggplot(eigengenes, ggplot2::aes(x=day, y=expression, shape=Cluster, colour=paste0(temperature, Cluster))) +
  ggplot2::facet_wrap(~temperature, nrow=2) +
  ggplot2::scale_color_manual(values=colours_clusters, guide='none') +
  ggplot2::geom_point() +
  ggplot2::geom_smooth() +
  ggplot2::scale_x_continuous(breaks=c(1,2,3,7,10))

ggplot2::ggsave(
  p,
  filename=file.path(base_path, "clust_output_H3", "eigengenes.png"),
  width=4,
  height=4
)
