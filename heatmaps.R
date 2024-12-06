# Title     : Annotate genes
# Objective : Create tables of annotated genes, e.g. for heterotic genes
# Created by: marcus
# Created on: 19/1/2024
alpha <- 0.05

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
  dplyr::mutate(dplyr::across(dplyr::everything(), gsub, pattern="^'", replacement="")) |>
  dplyr::mutate(dplyr::across(dplyr::everything(), gsub, pattern="'$", replacement="")) |>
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

path_23_28 <- file.path("output","gene_expression_23_28")
samples_23_28 <- read.table(file.path("samples", "bio_samples_23_28.csv"), sep=',', header=T) |>
  dplyr::mutate(
	heterozygosity = factor(heterozygosity, levels=c("Pure","Hybrid","Wild")),
	pedigree = factor(pedigree, levels=c("Maternal","F1","Paternal"))
  ) |>
  dplyr::arrange(family, heterozygosity) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety))
  )|>
  dplyr::arrange(variety, temperature)
row.names(samples_23_28) <- samples_23_28$sample
cpm_23_28 <- read.table(
  file.path(path_23_28, 'normalised_counts.tsv'),
  header=T,
  sep='\t',
  stringsAsFactors = F,
  row.names=1,
  check.names = F
)
result_groups <- list(
  temperature_23_28 = list(
	samples = samples_23_28[, c('variety', 'heterozygosity', 'family', 'temperature')],
	cpm = cpm_23_28,
	degs = read_degs(file.path(path_23_28, "temperature", "additive.tsv")),
	bins = read_bins(file.path(path_23_28, "temperature", "additive_bins.tsv")),
	out = file.path(path_23_28, 'heatmaps')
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
}

for (i in seq_along(result_groups)) {
  group_name <- names(result_groups)[i]
  bins <- result_groups[[i]]$bins
  dir <- result_groups[[i]]$out
  dir.create(dir, showWarnings = F)
  for (bin in bins) {
	cpm <- result_groups[[i]]$cpm[intersect(bin_genes(bin), result_groups[[i]]$degs),][,row.names(result_groups[[i]]$samples))]
	plot_heatmap(
	  cpm,
	  result_groups[[i]]$samples,
	  file.path(dir, paste0(bin, '.png'))
	)
  }
}
