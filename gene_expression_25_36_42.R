# Title     : Analysis of heat wave data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/11/2024

# install.packages('statmod')
library(Transcriptomics)
alpha <- 0.05
lfc <- log2(1.2)
makeContrasts <- limma::makeContrasts

# Load the data
pathing <- Pathing$
  new('output', extra_path ="gene_expression_25_36_42")

outputfile <- file(file.path(pathing$base_path, 'output.txt'))
msgfile <- file(file.path(pathing$base_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)		
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

samples <- read.table(file.path('samples/samples_25_36_42.csv'), sep=',', header=T, stringsAsFactors = F)
samples$sample <- sub(pattern="[_|-].*", "", samples$sample)
samples <- dplyr::distinct(samples)

write.table(samples, file=file.path('samples/bio_samples_25_36_42.csv'), sep=',', row.names=F)

sample_details <- SampleDetails$
  new(
  	s2c_file_path = file.path('samples/bio_samples_25_36_42.csv'),
  	kallisto_dir_path = file.path('data/25_36_42_kallisto_100')
  )

sample_details <- sample_details$
  set_factors(
  		c(
		  'temperature',
		  'day',
		  'hour'
		)
	)
sample_details$s2c <- sample_details$s2c |>
  dplyr::arrange(temperature, day, hour)

sample_details$s2c$day.hour <- as.factor(paste(sample_details$s2c$day, sample_details$s2c$hour, sep='.'))
sample_details$s2c$day.hour <- factor(
  sample_details$s2c$day.hour,
  levels=unique(sample_details$s2c$day.hour)
)

sample_details$s2c$group <- as.factor(gsub("°C", "", paste(sample_details$s2c$day, sample_details$s2c$hour, sample_details$s2c$temperature, sep='.')))
sample_details$s2c$group <- factor(
  sample_details$s2c$group,
  levels=unique(sample_details$s2c$group)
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
	data.frame(qc$txi_kallisto$counts) |> tibble::rownames_to_column(var='target_id'),
	file = file.path(pathing$base_path, 'raw_counts.tsv'),
	col.names = c('target_id', as.vector(qc$sample_details$s2c$sample)),
	row.names = F,
	sep='\t',
	quote = F
)

qc_plots <- QCPlots$
  new(qc)$
  depth_plot(colour = 'temperature', fill = 'day.hour', custom_colours = c('blue','yellow','red'))$
  rRNA_plot(fill = 'day.hour', shape = 'temperature', custom_shapes = c(21,22,24))$
  missing_genes_plot(fill = 'day.hour', shape = 'temperature', custom_shapes = c(21,22,24))$
  n_genes_plot(fill = 'day.hour', shape = 'temperature', custom_shapes = c(21,22,24))$
  counts_plot(colour = 'temperature', fill = 'day.hour', custom_colours = c('blue','yellow','red'), common_genes_only = FALSE)$
  counts_plot(colour = 'temperature', fill = 'day.hour', custom_colours = c('blue','yellow','red'), common_genes_only = TRUE)

qc$
  calculate_pc('all_samples')$
  set_outliers('n_genes')$
  calculate_pc('n_genes_outliers_removed')

qc_plots$
  pca_facets_plot(c('all_samples', 'n_genes_outliers_removed'), c('sample', 'group', 'day.hour', 'day', 'hour', 'temperature'))$
  pca_plot('all_samples', 'PC1', 'PC2', c('day.hour', 'temperature'), custom_shapes = c(21,22,24))$
  pca_plot('all_samples', 'PC3', 'PC4', c('day.hour', 'temperature'), custom_shapes = c(21,22,24))$
  pca_plot('n_genes_outliers_removed', 'PC1', 'PC2', c('day.hour', 'temperature'), custom_shapes = c(21,22,24))$
  pca_plot('n_genes_outliers_removed', 'PC3', 'PC4', c('day.hour', 'temperature'), custom_shapes = c(21,22,24))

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

# prepare contrasts to assess
model <- ~ 0 + group
design <- model.matrix(model, sample_details$s2c)

voom_object <- limma::voom(dge_list, design)
fit <- limma::lmFit(voom_object, design)
fit <- limma::eBayes(fit)
group_fit <- limma::treat(fit, lfc=lfc)

group_contrast_string <- function(group) {
  paste0("group",group, ' - ', "group0.3.25")
}
groups <- levels(sample_details$s2c$group)
treatment_groups <- groups[groups != "0.3.25"]
contrast_each_group <- paste0(unname(sapply(treatment_groups, group_contrast_string)))
names(contrast_each_group) <- treatment_groups

contrast_each_group <- do.call(makeContrasts, c(contrast_each_group, list(levels=colnames(design))))
contrast_group_fit <- limma::treat(limma::contrasts.fit(fit, contrast_each_group), lfc=lfc)
limma::decideTests(contrast_group_fit) |> summary()
#
#       1.3.36 1.6.36 2.3.36 3.3.36 7.3.36 10.3.36 1.3.42 1.6.42 2.3.42 3.3.42 7.3.42 10.3.42
#Down     1741   2810   1450   1109    709     244   4612   6004   3539   4857   4431    3850
#NotSig  30937  29435  31562  31973  32546   33223  25111  22466  27221  25217  25887   26819
#Up        910   1343    576    506    333     121   3865   5118   2828   3514   3270    2919

dir.create(file.path(pathing$base_path, 'group'), showWarnings = FALSE)
group_result <- function(group) {
  result <- limma::topTreat(contrast_group_fit, number=Inf, coef=group) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'group', paste0(group,'.tsv')), sep="\t", row.names = F)
}
lapply(treatment_groups, group_result)

# write fold changes for clustering analysis
# exclude H6 due to the expected differences associated with circadian clock that are not temperature specific
deg.3.36 <- limma::decideTests(contrast_group_fit) |>
  as.data.frame() |>
  dplyr::select(dplyr::matches("3.36")) |>
  dplyr::filter_all(dplyr::any_vars(. != 0)) |>
  rownames()
length(deg.3.36)
deg.3.42 <- limma::decideTests(contrast_group_fit) |>
  as.data.frame() |>
  dplyr::select(dplyr::matches("3.42")) |>
  dplyr::filter_all(dplyr::any_vars(. != 0)) |>
  rownames()
length(deg.3.42)

logFC_36 <- contrast_group_fit$coefficients[deg.3.36,] |>
  as.data.frame() |>
  dplyr::select(dplyr::matches("3.36")) |>
  tibble::rownames_to_column("GeneID")
colnames(logFC_36) <- c("GeneID", "1", "2", "3", "7", "10")
write.table(logFC_36, file = file.path(pathing$base_path, 'group', "36°C.tsv"), sep="\t", row.names=F)
logFC_42 <- contrast_group_fit$coefficients[deg.3.42,] |>
  as.data.frame() |>
  dplyr::select(dplyr::matches("3.42")) |>
  tibble::rownames_to_column("GeneID")
colnames(logFC_42) <- c("GeneID", "1", "2", "3", "7", "10")
write.table(logFC_42, file = file.path(pathing$base_path, 'group', "42°C.tsv"), sep="\t", row.names=F)

# Compare within each time the differences between treatments
temperature_contrast_string <- function(day_hour) {
  groups <- sample_details$s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(day.hour == day_hour) |>
	dplyr::pull(group) |>
	unique()
  paste0("group",groups[2], ' - ', "group",groups[1])
}
times <- levels(sample_details$s2c$day.hour)
# remove unpaired time (t0)
paired_times <- times[times != '0.3']
contrast_temperature_each_time <- paste0(unname(sapply(paired_times, temperature_contrast_string)))
names(contrast_temperature_each_time) <- paired_times
contrast_temperature_each_time <- do.call(makeContrasts, c(contrast_temperature_each_time, list(levels=colnames(design))))
temperature_each_time_fit <- limma::treat(limma::contrasts.fit(fit, contrast_temperature_each_time), lfc=lfc)
limma::decideTests(temperature_each_time_fit) |> summary()
# note many more differences at day.hour 1.6 than other timepoints
# caution in the interpretation due to interaction between circadian clock genes and temperature
#         1.3   1.6   2.3   3.3   7.3  10.3
#Down    1015  2722   104   506  1613   701
#NotSig 31031 27396 33273 32753 30852 32455
#Up      1542  3470   211   329  1123   432
dir.create(file.path(pathing$base_path, 'temperature_each_time'), showWarnings = FALSE)
temperature_each_time_result <- function(day_hour) {
  result <- limma::topTreat(temperature_each_time_fit, number=Inf, coef=day_hour) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'temperature_each_time', paste0(day_hour,'.tsv')), sep="\t", row.names = F)
}
lapply(paired_times, temperature_each_time_result)

sink(NULL, type="message")
sink(NULL, type="output")

