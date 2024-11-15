# Title     : Second analysis of TempHet data
# Objective : A repeat of the earlier analysis using latest tools to provide the same outputs used in latest workflows
# Created by: marcus
# Created on: 18/02/2021

# install.packages('statmod')
library(Transcriptomics)
alpha <- 0.05
lfc <- log2(1.2)
makeContrasts <- limma::makeContrasts

# Load the data
pathing <- Pathing$
  new('output', extra_path ="gene_expression_23_28")

outputfile <- file(file.path(pathing$base_path, 'output.txt'))
msgfile <- file(file.path(pathing$base_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

samples <- read.table(file.path('samples/samples_23_28.csv'), sep=',', header=T, stringsAsFactors = F)
samples$sample <- sub(pattern="[a-z,_].*", "", samples$sample)
samples <- dplyr::distinct(samples)

write.table(samples, file=file.path('samples/bio_samples_23_28.csv'), sep=',', row.names=F)

sample_details <- SampleDetails$
  new(
  	s2c_file_path = file.path('samples/bio_samples_23_28.csv'),
  	kallisto_dir_path = file.path('data/23_28_kallisto_100')
  )

sample_details$s2c <- sample_details$s2c |>
  dplyr::mutate(group = paste(gsub(" ", "_", variety), substr(temperature, 0, 2), sep='.'))

sample_details <- sample_details$
  set_factors(
  	c('family','heterozygosity','pedigree','variety','temperature', 'sample', 'group')
  )

reference_details <- ReferenceDetails$new()$load_t2g(
	file_path = file.path('ref', 't2g.csv'),
	sep=',',
	header=FALSE
  )$load_rRNA_genes(file.path('ref', 'rRNA_targets.txt'))

qc <- QC$
  new(pathing, sample_details, reference_details)$
  tx_import()

write.table(
	data.frame(qc$txi_kallisto$counts) %>% tibble::rownames_to_column(var='target_id'),
	file = file.path(pathing$base_path, 'raw_counts.tsv'),
	col.names = c('target_id', as.vector(qc$sample_details$s2c$sample)),
	row.names = F,
	sep='\t',
	quote = F
)

qc_plots <- QCPlots$
  new(qc)$
  depth_plot(colour = 'temperature', fill = 'variety')$
  rRNA_plot(fill = 'variety', shape = 'temperature', custom_shapes=c(21,24))$
  missing_genes_plot(fill = 'variety', shape = 'temperature', custom_shapes=c(21,24))$
  n_genes_plot(fill = 'variety', shape = 'temperature', custom_shapes=c(21,24))$
  counts_plot(colour = 'temperature', fill = 'variety', common_genes_only = FALSE)$
  counts_plot(colour = 'temperature', fill = 'variety', common_genes_only = TRUE)

qc$calculate_pc('all_samples')$
  set_outliers('n_genes')$
  calculate_pc('n_genes_outliers_removed')

qc_plots$pca_facets_plot(c('all_samples', 'n_genes_outliers_removed'), c('temperature', 'heterozygosity'))

qc_plots$
  pca_plot('all_samples', 'PC1', 'PC2', c('variety', 'heterozygosity', 'temperature'))$
  pca_plot('all_samples', 'PC2', 'PC3', c('variety', 'heterozygosity', 'temperature'))$
  pca_plot('n_genes_outliers_removed', 'PC1', 'PC2', c('variety', 'heterozygosity', 'temperature'))$
  pca_plot('n_genes_outliers_removed', 'PC2', 'PC3', c('variety', 'heterozygosity', 'temperature'))

lapply(qc$outliers, write, file.path(pathing$base_path, 'quality_control', 'outliers.txt'), append=TRUE)

rm(qc)
rm(qc_plots)

outliers <- scan(file.path(pathing$base_path, 'quality_control', 'outliers.txt'), what=character())
num_cores <- 1

sample_details$s2c <- sample_details$s2c |>
  dplyr::filter(!sample %in% outliers)

files <- file.path(sample_details$s2c$path, "abundance.h5")
txi_kallisto <- tximport::tximport(
  files,
  type = 'kallisto',
  tx2gene = reference_details$t2g,
  countsFromAbundance = "lengthScaledTPM"
)
dge_list <- edgeR::DGEList(
  counts = txi_kallisto$counts,
  genes = data.frame(rowMeans(txi_kallisto$length)),
  samples = sample_details$s2c,
  group = sample_details$s2cg$group
)
dge_list <- edgeR::sumTechReps(dge_list, sample_details$s2c$sample)
sample_details$s2c <- dge_list$samples
dge_list <- dge_list[edgeR::filterByExpr(dge_list), ] |>
  edgeR::calcNormFactors()
normalised_counts <- as.data.frame(edgeR::cpm(dge_list$counts)) |>
  tibble::rownames_to_column("GeneID")

write.table(
  normalised_counts,
  file=file.path(pathing$base_path, paste0("cpm.txt")),
  sep="\t",
  row.names = F
)

model <- ~ 0 + group
design <- model.matrix(model, sample_details$s2c)
colnames(design) <- substr(colnames(design), start=6, stop=nchar(colnames(design)))

voom_object <- limma::voom(dge_list, design)
fit <- limma::lmFit(voom_object, design)
fit <- limma::eBayes(fit)

contrast_variety_temperature_string <- function(var_name) {
  groups <- sample_details$s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(variety == var_name) |>
	dplyr::pull(group) |>
	unique()
  paste0(groups[2], ' - ', groups[1])
}
varieties <- levels(sample_details$s2c$variety)
contrast_each_variety_strings <- sapply(varieties, contrast_variety_temperature_string)
contrast_each_variety <- do.call(makeContrasts, c(contrast_each_variety_strings, list(levels=make.names(colnames(design)))))
varieties_fit <- limma::treat(limma::contrasts.fit(fit, contrast_each_variety), lfc=lfc)
variety_result <- function(var_name) {
  limma::topTreat(varieties_fit, p.value=alpha, number=Inf, coef=var_name)
}
variety_results <- lapply(varieties, variety_result)
names(variety_results) <- varieties
limma::decideTests(varieties_fit) |> summary()

contrast_all_temperature <- paste0(unname(sapply(varieties, contrast_variety_temperature_string)))
contrast_all_temperature <- do.call(makeContrasts, c(contrast_all_temperature, list(levels=make.names(colnames(design)))))
contrast_all_temperature <- rowMeans(contrast_all_temperature)
temperature_fit <- limma::treat(limma::contrasts.fit(fit, contrast_all_temperature), lfc=lfc)
temperature_result <- limma::topTreat(temperature_fit, p.value=alpha, number=Inf)
limma::decideTests(temperature_fit) |> summary()

families <- levels(sample_details$s2c$family)
family_member <- function(family_name, heterozygosity_class) {
  sample_details$s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(family == family_name, heterozygosity == heterozygosity_class) |>
	dplyr::pull(group) |>
	unique()
}
contrast_heterozygosity_string <- function(family_name, het_class1, het_class2) {
  het1 <- family_member(family_name, het_class1)
  het2 <- family_member(family_name, het_class2)
  paste0("((", paste0(het1, collapse=' + '), ') - (', paste0(het2, collapse=' + '), "))")
}
contrast_heterozygosity_strings <- list(
  "Wild - Hybrid" = paste(as.vector(sapply(families, contrast_heterozygosity_string, "Wild", "Hybrid")), collapse=' + '),
  "Wild - Inbred" = paste(as.vector(sapply(families, contrast_heterozygosity_string, "Wild", "Inbred")), collapse=' + '),
  "Inbred - Hybrid" = paste(as.vector(sapply(families, contrast_heterozygosity_string, "Inbred", "Hybrid")), collapse=' + ')
)
contrast_all_heterozygosity <- do.call(makeContrasts, c(contrast_heterozygosity_strings, list(levels=make.names(colnames(design)))))
heterozygosity_fit <- limma::treat(limma::contrasts.fit(fit, contrast_all_heterozygosity), lfc=lfc)
heterozygosity_result <- limma::topTreat(heterozygosity_fit, p.value=alpha, number=Inf)
limma::decideTests(heterozygosity_fit) |> summary()

#todo look at interaction between heterozygosity class and temperature,
# i.e. where each level of heterozygosity does not respond to temperature in the same way


sink(NULL, type="message")
sink(NULL, type="output")
