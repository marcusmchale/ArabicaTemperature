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
model <- ~ group
design <- model.matrix(model, sample_details$s2c)
colnames(design)[1] <- "Intercept"

voom_object <- limma::voom(dge_list, design)
fit <- limma::lmFit(voom_object, design)
fit <- limma::eBayes(fit)

group_fit <- limma::treat(fit, lfc=lfc)
limma::decideTests(group_fit) |> summary()

dir.create(file.path(pathing$base_path, 'group'), showWarnings = FALSE)
group_result <- function(group) {
  result <- limma::topTreat(group_fit, p.value=alpha, number=Inf, coef=group) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'group', paste0(group,'.tsv')), sep="\t", row.names = F)
}
groups <- paste0("group", levels(sample_details$s2c$group))
treatment_groups <- groups[groups != "group0.3.25"]
lapply(treatment_groups, group_result)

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
dir.create(file.path(pathing$base_path, 'temperature_each_time'), showWarnings = FALSE)
temperature_each_time_result <- function(day_hour) {
  result <- limma::topTreat(temperature_each_time_fit, p.value=alpha, number=Inf, coef=day_hour) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'temperature_each_time', paste0(day_hour,'.tsv')), sep="\t", row.names = F)
}
lapply(paired_times, temperature_each_time_result)
# Summarise the treatment differences by estimating the average difference across all paired times
# Remove the single H6 measurement to avoid confounding effects of circadian clock
# temperature affects clock genes and so interactions with time of day are expected
treatment_times <- paired_times[paired_times != '1.6']
contrast_treatments_strings <- paste0(unname(sapply(treatment_times, temperature_contrast_string)))
names(contrast_treatments_strings) <- treatment_times
contrast_treatment_times <- do.call(makeContrasts, c(contrast_treatments_strings, list(levels=colnames(design))))
colnames(contrast_treatment_times) <- treatment_times
contrast_all_treatments_string <- paste0("(", paste0("(", contrast_treatments_strings, ")", collapse=' + '), ") / ", length(contrast_treatments_strings))
contrast_treatment <- do.call(makeContrasts, c(contrast_all_treatments_string, list(levels=colnames(design))))
colnames(contrast_treatment) <- 'Temperature'

# Describes the typical trajectory across days, may be interesting
day_hour_string <- function(day_hour) {
    groups <- sample_details$s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(day.hour == day_hour) |>
	dplyr::pull(group) |>
	unique()
  paste0("(group",groups[1], ' + ', "group",groups[2],")/2 - Intercept")
}
day_contrast_strings <- paste0(unname(sapply(treatment_times, day_hour_string)))
day_contrasts <- do.call(makeContrasts, c(day_contrast_strings, list(levels=colnames(design))))
colnames(day_contrasts) <- treatment_times

# and where the responses differ from the typical temperatures+time response
day_hour_interaction_string <- function(day_hour) {
  contrast_treatment_string <- contrast_treatments_strings[names(contrast_treatments_strings) == day_hour]
  other_treatment_contrasts <- contrast_treatments_strings[names(contrast_treatments_strings) != day_hour]
  other_treatment_contrast_strings <- paste0("(", other_treatment_contrasts , ")", collapse=' + ')
  interaction_string <- paste0("(", contrast_treatment_string, ") - (", other_treatment_contrast_strings, ")/", length(other_treatment_contrasts))
}
interaction_contrast_strings <- paste0(unname(sapply(treatment_times, day_hour_interaction_string)))
interaction_contrasts <- do.call(makeContrasts, c(interaction_contrast_strings, list(levels=colnames(design))))
colnames(interaction_contrasts) <- paste0("Temperature:",treatment_times)

treatment_interaction_contrasts <- cbind(contrast_treatment, day_contrasts, interaction_contrasts)
treatment_interaction_fit <- limma::treat(limma::contrasts.fit(fit, treatment_interaction_contrasts), lfc=lfc)
limma::decideTests(treatment_interaction_fit) |> summary()

dir.create(file.path(pathing$base_path, 'temperature_and_time'))
temperature_result <- function(coef) {
  result <- limma::topTreat(treatment_interaction_fit, p.value=alpha, number=Inf, coef=coef) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'temperature_and_time', paste0(coef,'.tsv')), sep="\t", row.names = F)
}
lapply(colnames(treatment_interaction_contrasts), temperature_result)
any_interaction <- limma::topTreat(treatment_interaction_fit, p.value=alpha, number=Inf, coef=colnames(interaction_contrasts)) |>
	tibble::rownames_to_column("GeneID")
write.table(any_interaction, file = file.path(pathing$base_path, 'temperature_and_time','any_interaction.tsv'), sep="\t", row.names = F)

sink(NULL, type="message")
sink(NULL, type="output")

