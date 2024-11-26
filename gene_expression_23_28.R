# Title     : Analysis of TempHet data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/1/2024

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

varieties <- levels(sample_details$s2c$variety)
families <- levels(sample_details$s2c$family)
heterozygosity_classes <- levels(sample_details$s2c$heterozygosity)

model <- ~ 0 + group
design <- model.matrix(model, sample_details$s2c)
colnames(design) <- substr(colnames(design), start=6, stop=nchar(colnames(design)))
voom_object <- limma::voom(dge_list, design)
fit <- limma::lmFit(voom_object, design)
fit <- limma::eBayes(fit)
limma::decideTests(fit) |> summary()

# First consider the temperature effect on each variety
contrast_variety_temperature_string <- function(var_name) {
  groups <- sample_details$s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(variety == var_name) |>
	dplyr::pull(group) |>
	unique()
  paste0(groups[2], ' - ', groups[1])
}
contrast_each_variety_strings <- sapply(varieties, contrast_variety_temperature_string)
contrast_each_variety <- do.call(makeContrasts, c(contrast_each_variety_strings, list(levels=make.names(colnames(design)))))
varieties_fit <- limma::treat(limma::contrasts.fit(fit, contrast_each_variety), lfc=lfc)
limma::decideTests(varieties_fit) |> summary()
# Not many DEGs due to limited replication for each variety (sometimes a single rep at each temperature).
#	    Centroamericano T5296 Rume Sudan    H3 Caturra  E531 Starmaya T4905 Marsellesa
#Down                39     8         29     0       3     1       13     4          4
#NotSig           35819 35888      35857 35898   35898 35900    35879 35891      35895
#Up                  43     5         15     3       0     0        9     6          2
table(sample_details$s2c$family, sample_details$s2c$heterozygosity, sample_details$s2c$temperature)
# Report these results
dir.create(file.path(pathing$base_path, 'temperature'), showWarnings = F)
variety_result <- function(var_name) {
  result <- limma::topTreat(varieties_fit, number=Inf, coef=var_name) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'temperature', paste0(var_name,'.tsv')), sep="\t", row.names = F)
}
lapply(varieties, variety_result)

# Consider a model with temperature as a fixed effect, then we have at least two replicates per genotype.
# First consider the evidence for interactions variety:temperature
full_design <- model.matrix(~ variety * temperature, sample_details$s2c)
colnames(full_design) <- make.names(colnames(full_design))
full_voom_object <- limma::voom(dge_list, full_design)
full_fit <- limma::lmFit(full_voom_object, full_design)
full_fit <- limma::eBayes(full_fit)
interacting <- limma::topTable(full_fit, coef=colnames(full_fit)[11:18], p.value = alpha, number=Inf)
nrow(interacting)  # 250 genes with evidence of interaction between temperature and variety

# We should also consider whether there is still a main effect of temperature
# despite the presence of such interactions
details_mod <- sample_details$s2c
contrasts(details_mod$variety) <- contr.sum(length(varieties))
var_sum_design <- model.matrix(~ variety * temperature, details_mod)
colnames(var_sum_design) <- make.names(colnames(var_sum_design))
var_sum_voom_object <- limma::voom(dge_list, var_sum_design)
var_sum_fit <- limma::lmFit(var_sum_voom_object, var_sum_design)
var_sum_fit <- limma::eBayes(var_sum_fit)
temperature_effect_var_sum <- limma::topTable(var_sum_fit, coef="temperature28.C", p.value = alpha, number=Inf)
nrow(temperature_effect_var_sum) # 5642 genes with a main effect of temperature, even considering interactions.
# Genes that have significant interactions but still have a significant main effect
length(intersect(rownames(interacting), rownames(temperature_effect_var_sum)))  # 75 genes

# So for modeling a fixed effect of temperature we should consider:
#  - genes without evidence of interaction,
#   - genes with an interaction but still a main effect.
to_remove <- rownames(interacting)[!rownames(interacting) %in% rownames(temperature_effect_var_sum)]
length(to_remove)  #175 genes

nrow(dge_list) # 35901
# Remove genes where temperature effect varies across variety and there is no main effect of temperature.
dge_list <- dge_list[!rownames(dge_list) %in% to_remove,]
nrow(dge_list) # 35726

# Build a new fit for the additive design
additive_design <- model.matrix(~0 + variety + temperature, sample_details$s2c)
colnames(additive_design) <- make.names(c(varieties, 'Temperature28'))
additive_voom_object <- limma::voom(dge_list, additive_design)
additive_fit <- limma::lmFit(additive_voom_object, additive_design)
additive_fit <- limma::eBayes(additive_fit)
limma::decideTests(additive_fit) |> summary()

# Further consider evidence for temperature responses varying
#   - across heterozygosity class or family level.
# First consider heterozygosity class by adding coefficients for heterozygosity:temperature
nested_design <- cbind(
  additive_design,
  "Pure.28" = sample_details$s2c$heterozygosity == "Pure" & sample_details$s2c$temperature == "28°C",
  "Wild.28" = sample_details$s2c$heterozygosity == "Wild" & sample_details$s2c$temperature == "28°C"
)
# These effects will then be relative to the effect of 28c for hybrids
nested_voom_object <- limma::voom(dge_list, nested_design)
nested_fit <- limma::lmFit(nested_voom_object, nested_design)
nested_fit <- limma::eBayes(nested_fit)
nested_contrasts <- limma::makeContrasts(
  "Pure.28","Wild.28","Pure.28 - Wild.28",
  levels=colnames(nested_design)
)
nested_contrast_fit <- limma::contrasts.fit(nested_fit, nested_contrasts)
nested_contrast_fit <- limma::eBayes(nested_contrast_fit)
limma::decideTests(nested_contrast_fit) |> summary()
# Not able to detect any genes with heterozygosity specific temperature responses.
# A single gene

# Test the same for family
nested_design <- cbind(
  additive_design,
  "B.28" = sample_details$s2c$family == "B" & sample_details$s2c$temperature == "28°C",
  "C.28" = sample_details$s2c$family == "C" & sample_details$s2c$temperature == "28°C"
)
# this is then relative to 28 effect in family A
nested_voom_object <- limma::voom(dge_list, nested_design)
nested_fit <- limma::lmFit(nested_voom_object, nested_design)
nested_fit <- limma::eBayes(nested_fit)
nested_contrasts <- limma::makeContrasts(
  "B.28", "C.28", "B.28 - C.28",
  levels=colnames(nested_design)
)
nested_contrast_fit <- limma::contrasts.fit(nested_fit, nested_contrasts)
nested_contrast_fit <- limma::eBayes(nested_contrast_fit)
limma::decideTests(nested_contrast_fit) |> summary()
# A single gene showes evidence of responding differently,
#  - being lower in response to higher temperature in family B, relative to family A.
B_Temp_interaction <- limma::topTable(nested_contrast_fit, p.value=alpha, coef="B.28")
# LOC113734401  ER tubulae formation factor (RHD3/RL) (original description: PREDICTED: Coffea arabica protein ROOT HAIR DEFECTIVE 3-like
# Drop this gene
dge_list <- dge_list[!rownames(dge_list) %in% rownames(B_Temp_interaction),]

nrow(dge_list)
# Total 35735 genes to consider with the additive model to estimate temperature, variety
# (and then heterozygosity or family) effects.

voom_object <- limma::voom(dge_list, additive_design)
additive_fit <- limma::lmFit(voom_object, additive_design)
additive_fit <- limma::treat(additive_fit, lfc=lfc)
limma::decideTests(additive_fit) |> summary()

# report the temperature effect
temperature_result <- limma::topTreat(additive_fit, number=Inf, coef="Temperature28") |>
	tibble::rownames_to_column("GeneID")
write.table(temperature_result, file = file.path(pathing$base_path, 'temperature', 'additive.tsv'), sep="\t", row.names = F)

# Now consider differences between heterozygosity classes,
family_member <- function(heterozygosity_class) {
  sample_details$s2c |> dplyr::filter(heterozygosity == heterozygosity_class) |>
	dplyr::pull(variety) |>
	unique() |>
	make.names()
}
heterozygosity_contrast_string <- function(pair) {
  paste0(
	"(",
	paste0(paste0("(", family_member(pair[1]), " - ",  family_member(pair[2]), ")"), collapse= ' + '),
	')/',
	length(families)
  )
}

# Just consider pure vs wild outside of family, this is relevant to domestication impacts.
# The hybrid class is expected to be mostly defined by its parents so should be assessed within family.
het_contrast_levels <- list(c("Pure", "Wild"))
het_contrast_strings <- lapply(het_contrast_levels, heterozygosity_contrast_string)
names(het_contrast_strings) <- lapply(het_contrast_levels,paste0, collapse=" - ")
het_contrasts <- do.call(makeContrasts, c(het_contrast_strings, list(levels=colnames(additive_design))))
heterozygosity_fit <- limma::treat(limma::contrasts.fit(additive_fit, het_contrasts), lfc=lfc)
limma::decideTests(heterozygosity_fit) |> summary()

dir.create(file.path(pathing$base_path, 'heterozygosity'), showWarnings = F)
heterozygosity_result <- function(het_levels) {
  result <- limma::topTreat(heterozygosity_fit, number=Inf, coef=paste0(het_levels, collapse = ' - ')) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(pathing$base_path, 'heterozygosity', paste0(paste0(het_levels, collapse=' - '), '.tsv')), sep="\t", row.names = F)
}
lapply(het_contrast_levels, heterozygosity_result)

# Hybrids should also be considered within family in the context of heterosis.
variety_from_fam_het <- function(family_name, heterozygosity_class) {
  p <- sample_details$s2c |>
	dplyr::filter(family == family_name, heterozygosity == heterozygosity_class) |>
	dplyr::pull(variety) |>
	unique() |>
	make.names()
}
contrast_heterozygosity_family_string <- function(family_name, het1, het2) {
  var1 <- variety_from_fam_het(family_name, het1)
  var2 <- variety_from_fam_het(family_name, het2)
  paste0(var1, ' - ', var2)
}

# Contrasts for heterosis
contrast_heterosis_strings <- list(
  "Family A: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("A", "Hybrid", "Wild"), collapse=' + '),
  "Family B: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("B", "Hybrid", "Wild"), collapse=' + '),
  "Family C: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("C", "Hybrid", "Wild"), collapse=' + '),
  "Family A: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("A", "Hybrid", "Pure"), collapse=' + '),
  "Family B: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("B", "Hybrid", "Pure"), collapse=' + '),
  "Family C: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("C", "Hybrid", "Pure"), collapse=' + ')
)

contrast_heterosis <- do.call(makeContrasts, c(contrast_heterosis_strings, list(levels=make.names(colnames(additive_design)))))
heterosis_fit <- limma::treat(limma::contrasts.fit(additive_fit, contrast_heterosis), lfc=lfc)

dir.create(file.path(pathing$base_path, 'heterosis'), showWarnings = F)
heterosis_result <- function(family_name) {
  contrasts <- names(contrast_heterosis_strings[grepl(paste0("Family ", family_name), names(contrast_heterosis_strings))])
  result <- limma::decideTests(heterosis_fit[,contrasts], method='global', p.value=alpha) |>
	as.data.frame()
  heterotic <- result |>
	dplyr::mutate(
	  heterosis = ifelse(rowSums(result) == 2, "over", ifelse(rowSums(result) == -2, "under", NA)),
	  family=family_name
	) |>
	tibble::rownames_to_column('GeneID') |>
	dplyr::filter(!is.na(heterosis)) |>
	dplyr::select(GeneID, family, heterosis)
}
heterotic_genes <- dplyr::bind_rows(lapply(families, heterosis_result))
across_families_heterotic <- names(table(heterotic_genes$GeneID)[table(heterotic_genes$GeneID) >1])
dplyr::filter(heterotic_genes, GeneID %in% across_families_heterotic) |>
  dplyr::arrange(GeneID)

# two genes found in families A and B
# LOC113697265 is underdominant, uncharacterized annotation.
# LOC113708107 is overdominant, uncharacterized annotation.
write.table(heterotic_genes, file = file.path(pathing$base_path, 'heterosis', 'heterotic_genes.tsv'), sep="\t", row.names = F)

sink(NULL, type="message")
sink(NULL, type="output")
