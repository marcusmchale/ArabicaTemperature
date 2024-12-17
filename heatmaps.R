# Title     : Annotate genes
# Objective : Create tables of annotated genes, e.g. for heterotic genes
# Created by: marcus
# Created on: 19/1/2024
source("helpers.R")
alpha <- 0.05

base_path_23_28 <- file.path('output', "gene_expression_23_28")
qc_path_23_28 <- file.path(base_path_23_28, 'qc')

mercator <- read.table(
	file.path('~/PycharmProjects/Canicule2/ref/mercator_gene_level.txt'),
	header=T,
	sep='\t',
	quote="\"",
	stringsAsFactors = F,
) |>
  dplyr::rename(GeneID="IDENTIFIER") |>
  dplyr::mutate(GeneID=toupper(GeneID)) |>
  dplyr::select(-TYPE) |>
  dplyr::mutate(dplyr::across(dplyr::everything(), \(x) gsub(x, pattern="^'", replacement=""))) |>
  dplyr::mutate(dplyr::across(dplyr::everything(), \(x) gsub(x, pattern="'$", replacement=""))) |>
  dplyr::group_by_at(1:3) |>
  dplyr::summarise(DESCRIPTION=paste0(DESCRIPTION, collapse=" , "))

read_degs <- function(filepath) {
  read.table(filepath, header=T, stringsAsFactors=F, sep='\t') |>
	dplyr::filter(adj.P.Val <= alpha) |>
	dplyr::pull(GeneID)
}

read_bins <- function(filepath) {
  read.table(filepath, header=T, stringsAsFactors=F, sep='\t') |>
	dplyr::filter(as.logical(enriched)) |>
	dplyr::pull(bin_code)
}

bin_genes <- function(bin_code) {
  dplyr::filter(mercator, grepl(paste0('^', bin_code, '\\..*|^', bin_code, '$'), BINCODE)) |>
	dplyr::pull(GeneID) |>
	unique()
}

outliers_23_28 <- scan(file.path(qc_path_23_28, 'outliers.txt'), what=character())
samples_23_28 <- read.table(file.path("samples", "bio_samples_23_28.csv"), sep=',', header=T) |>
  dplyr::mutate(
	heterozygosity = factor(heterozygosity, levels=c("Pure","Hybrid","Wild")),
	pedigree = factor(pedigree, levels=c("Maternal","F1","Paternal"))
  ) |>
  dplyr::arrange(family, heterozygosity) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety))
  )|>
  dplyr::arrange(variety, temperature) |>
  dplyr::filter(!sample %in% outliers_23_28)
row.names(samples_23_28) <- samples_23_28$sample
cpm_23_28 <- read.table(
  file.path(base_path_23_28, 'cpm.tsv'),
  header=T,
  sep='\t',
  stringsAsFactors = F,
  row.names=1,
  check.names = F
)

dir.create(file.path(base_path_23_28, 'heatmaps'))

result_groups <- list(
  temperature_23_28 = list(
	samples = samples_23_28 |>
	  dplyr::select(sample, temperature, heterozygosity, family,  variety) |>
	  dplyr::arrange(temperature, variety) |>
	  tibble::column_to_rownames('sample'),
	cpm = cpm_23_28,
	degs = read_degs(file.path(base_path_23_28, "temperature", "main_effect_All_28-23.tsv")),
	bins = read_bins(file.path(base_path_23_28, "temperature", "main_effect_All_28-23_bins.tsv")),
	out = file.path(base_path_23_28, 'heatmaps', 'temperature_23_28')
  ),
  domestication = list(
	samples = samples_23_28 |>
	  dplyr::select(sample, heterozygosity, family, temperature, variety) |>
	  dplyr::arrange(heterozygosity, family, temperature) |>
	  tibble::column_to_rownames('sample'),
	cpm = cpm_23_28,
	degs = read_degs(file.path(base_path_23_28, "domestication", "Pure - Wild.tsv")),
	bins = read_bins(file.path(base_path_23_28, "domestication", "Pure - Wild_bins.tsv")),
	out = file.path(base_path_23_28, 'heatmaps', 'domestication')
  )
)

plot_heatmap <- function(cpm, samples, filepath, max_genes=300) {
	if (nrow(cpm) <= 1) {
	  return(NA)
	}
	log2cpm <- log2(cpm + 1)
	p <- pheatmap::pheatmap(
	  log2cpm,
	  annotation_col = samples,
	  cluster_rows = T,
	  cluster_cols = F,
	  kmeans_k = ifelse(nrow(cpm) >=max_genes, 30, NA),
	  fontsize=4,
	  scale="row"
	)
	try(ggplot2::ggsave(
	  filepath,
	  p,
	  height=ifelse(nrow(cpm) >=max_genes, 10, dim(cpm)[1]/12 + 2),
	  width=dim(cpm)[2]/4 + max(nchar(rownames(cpm)))/30 ,
	  limitsize = F
	))
  return(NULL)
}

plot_gene <- function(gene_id, cpm, samples, filepath) {
  gene_cpm <- log2(cpm[gene_id,] + 1) |>
	t()
  d <- merge(samples, gene_cpm, by='row.names')
  colnames(d)[length(colnames(d))] <- "log_cpm"
  p <- ggplot2::ggplot(d, ggplot2::aes(x=variety, y=log_cpm, colour=temperature)) +
	ggplot2::facet_wrap(~heterozygosity, scales = "free_x") +
	ggplot2::geom_boxplot() +
	ggplot2::ylab("log2(cpm + 1)") +
	ggplot2::ggtitle(gene_id) +
	ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust=1))
  ggplot2::ggsave(p, filename=file.path(filepath), height=4, width=6)
}

for (i in seq_along(result_groups)) {
  group_name <- names(result_groups)[i]
  bins <- result_groups[[i]]$bins
  dir <- result_groups[[i]]$out
  dir.create(dir, showWarnings = F)
  for (bin in bins) {
	cpm <- result_groups[[i]]$cpm[intersect(bin_genes(bin), result_groups[[i]]$degs),][,row.names(result_groups[[i]]$samples)]
	plot_heatmap(
	  cpm,
	  result_groups[[i]]$samples,
	  file.path(dir, paste0(bin, '.png'))
	)
  }
}



