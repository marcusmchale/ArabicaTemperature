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

dir.create(file.path(pathing$base_path, 'temperature'), showWarnings = F)
variety_result <- function(var_name) {
  result <- limma::topTreat(varieties_fit, p.value=alpha, number=Inf, coef=var_name) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'temperature', paste0(var_name,'.tsv')), sep="\t", row.names = F)
}
variety_results <- lapply(varieties, variety_result)
names(variety_results) <- varieties
limma::decideTests(varieties_fit) |> summary()

contrast_all_temperature_string <- paste0(unname(sapply(varieties, contrast_variety_temperature_string)))
contrast_all_temperature <- do.call(makeContrasts, c(contrast_all_temperature_string, list(levels=make.names(colnames(design)))))
contrast_all_temperature <- rowMeans(contrast_all_temperature)
temperature_fit <- limma::treat(limma::contrasts.fit(fit, contrast_all_temperature), lfc=lfc)
temperature_result <- limma::topTreat(temperature_fit, p.value=alpha, number=Inf) |>
	tibble::rownames_to_column("GeneID")
write.table(temperature_result, file = file.path(pathing$base_path, 'temperature', 'all_varieties.tsv'), sep="\t", row.names = F)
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
contrast_domestication_string <- list(
  "Pure - Wild" = paste(as.vector(sapply(families, contrast_heterozygosity_string, "Pure", "Wild")), collapse=' + ')
)
contrast_domestication <- do.call(makeContrasts, c(contrast_domestication_string, list(levels=make.names(colnames(design)))))
domestication_fit <- limma::treat(limma::contrasts.fit(fit, contrast_domestication), lfc=lfc)
domestication_result <- limma::topTreat(domestication_fit, p.value=alpha, number=Inf) |>
	tibble::rownames_to_column("GeneID")
dir.create(file.path(pathing$base_path, "domestication"), showWarnings = F)
write.table(domestication_result, file = file.path(pathing$base_path, 'domestication', 'Pure - Wild.tsv'), sep="\t", row.names = F)
limma::decideTests(domestication_fit) |> summary()

# Contrasts for heterosis
contrast_heterosis_strings <- list(
  "Family A: Hybrid - Wild" = paste(contrast_heterozygosity_string("A", "Hybrid", "Wild"), collapse=' + '),
  "Family B: Hybrid - Wild" = paste(contrast_heterozygosity_string("B", "Hybrid", "Wild"), collapse=' + '),
  "Family C: Hybrid - Wild" = paste(contrast_heterozygosity_string("C", "Hybrid", "Wild"), collapse=' + '),
  "Family A: Hybrid - Pure" = paste(contrast_heterozygosity_string("A", "Hybrid", "Pure"), collapse=' + '),
  "Family B: Hybrid - Pure" = paste(contrast_heterozygosity_string("B", "Hybrid", "Pure"), collapse=' + '),
  "Family C: Hybrid - Pure" = paste(contrast_heterozygosity_string("C", "Hybrid", "Pure"), collapse=' + ')
)
contrast_heterosis <- do.call(makeContrasts, c(contrast_heterosis_strings, list(levels=make.names(colnames(design)))))
heterosis_fit <- limma::treat(limma::contrasts.fit(fit, contrast_heterosis), lfc=lfc)
dir.create(file.path(pathing$base_path, 'heterosis'), showWarnings = F)
heterosis_result <- function(family_name) {
  dir.create(file.path(pathing$base_path, 'heterosis', family_name), showWarnings = F)
  wild_result <- limma::topTreat(heterosis_fit, p.value=alpha, number=Inf, coef=paste0("Family ", family_name,": Hybrid - Wild")) |>
	tibble::rownames_to_column("GeneID")
  write.table(wild_result, file = file.path(pathing$base_path, 'heterosis', family_name, 'Hybrid - Wild.tsv'), sep="\t", row.names = F)
  pure_result <- limma::topTreat(heterosis_fit, p.value=alpha, number=Inf, coef=paste0("Family ", family_name,": Hybrid - Pure")) |>
	tibble::rownames_to_column("GeneID")
  write.table(pure_result, file = file.path(pathing$base_path, 'heterosis', family_name, 'Hybrid - Inbred.tsv'), sep="\t", row.names = F)
  wild_result <- wild_result |> dplyr::select(GeneID, logFC) |>
	dplyr::rename("Wild" = logFC)
  pure_result <- pure_result |> dplyr::select(GeneID, logFC) |>
	dplyr::rename("Inbred" = logFC)
  dplyr::inner_join(wild_result, pure_result, by="GeneID") |>
	dplyr::filter(sign(Wild)==sign(Inbred))
}
family_A_heterotic <- heterosis_result("A")
family_B_heterotic <- heterosis_result("B")
family_C_heterotic <- heterosis_result("C")

AB_heterotic <- dplyr::inner_join(family_A_heterotic, family_B_heterotic, by="GeneID", suffix=c(".A",".B"))
AC_heterotic <- dplyr::inner_join(family_A_heterotic, family_C_heterotic, by="GeneID", suffix=c(".A",".C"))
BC_heterotic <- dplyr::inner_join(family_B_heterotic, family_C_heterotic, by="GeneID", suffix=c(".B",".C"))
# Families A and B have 8 heterotic genes in common.
write.table(AB_heterotic, file = file.path(pathing$base_path, 'heterosis', 'heterotic_family_A_and_B.tsv'), sep="\t", row.names = F)

# Compare temperature responses across heterozygosity classes
group_members_temperature <- function(heterozygosity_class, temperature_level) {
  sample_details$s2c |> dplyr::filter(heterozygosity == heterozygosity_class, temperature == temperature_level) |>
	dplyr::pull(group) |>
	unique()
}
heterozygosity_temperature_contrast_string <- function(pair) {
  het_class1 <- pair[1]
  het_class_1_28 <- group_members_temperature(het_class1, '28°C')
  het_class_1_23 <- group_members_temperature(het_class1, '23°C')
  het_class_1_contrast_string <- paste0("(", het_class_1_28, " - ", het_class_1_23, ")", collapse = ' + ')
  het_class2 <- pair[2]
  het_class_2_28 <- group_members_temperature(het_class2, '28°C')
  het_class_2_23 <- group_members_temperature(het_class2, '23°C')
  het_class_2_contrast_string <- paste0("(", het_class_2_28, " - ", het_class_2_23, ")", collapse = ' + ')
  paste0("(", het_class_1_contrast_string, ") - (", het_class_2_contrast_string, ")")
}
het_contrast_levels <- list(c("Pure", "Wild"), c("Wild", "Hybrid"), c("Pure", "Hybrid"))
het_temperature_contrast_strings <- lapply(het_contrast_levels, heterozygosity_temperature_contrast_string)
het_temperature_contrasts <- do.call(makeContrasts, c(het_temperature_contrast_strings, list(levels=colnames(design))))
colnames(het_temperature_contrasts) <- lapply(het_contrast_levels, paste0, collapse=' - ' )

heterozygosity_temperature_fit <- limma::treat(limma::contrasts.fit(fit, het_temperature_contrasts), lfc=lfc)
dir.create(file.path(pathing$base_path, 'heterozygosity_temperature'), showWarnings = F)
heterozygosity_temperature_result <- function(het_levels) {
  result <- limma::topTreat(heterozygosity_temperature_fit, p.value=alpha, number=Inf, coef=paste0(het_levels, collapse = ' - ')) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'heterozygosity_temperature', paste0(paste0(het_levels, collapse=' - '), '.tsv')), sep="\t", row.names = F)
}
lapply(het_contrast_levels, heterozygosity_temperature_result)
limma::decideTests(heterozygosity_temperature_fit) |> summary()

sink(NULL, type="message")
sink(NULL, type="output")
