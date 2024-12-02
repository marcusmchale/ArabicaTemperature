# Title     : Annotate genes
# Objective : Create tables of annotated genes, e.g. for heterotic genes
# Created by: marcus
# Created on: 19/1/2024

heterosis_path <- file.path('output', 'gene_expression_23_28', 'heterosis')
# Load annotations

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
  dplyr::group_by_at(1:3) %>%
  dplyr::summarise(DESCRIPTION=paste0(DESCRIPTION, collapse=" , "))

# Load the data
