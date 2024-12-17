# Title     : Analysis of TempHet data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/1/2024
source("helpers.R")

base_path <- file.path('output', "gene_expression_23_28")
qc_path <- file.path(base_path, 'qc')
outputfile <- file(file.path(base_path, 'output.txt'))
msgfile <- file(file.path(base_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

alpha <- 0.05
#lfc <- log2(1.1) # https://doi.org/10.1093/bioinformatics/btp053
lfc <- log2(1.2)  # default
#lfc <- log2(1)  # non-zero
makeContrasts <- limma::makeContrasts

outliers <- scan(file.path(qc_path, 'outliers.txt'), what=character())

s2c <- read.table(
  file.path('samples/bio_samples_23_28.csv'),
  header=T,
  sep=','
) |>
  dplyr::mutate(
	group = paste(make.names(variety), substr(temperature, 0, 2), sep='.'),
	family = factor(family, levels=c("A", "B", "C")),
	heterozygosity = factor(heterozygosity, levels=c("Pure", "Hybrid", "Wild"))
  ) |>
  dplyr::arrange(family, heterozygosity) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety))
  )
table(s2c$family, s2c$heterozygosity, s2c$temperature)

# Remove libraries that had low diversity.
s2c <- s2c |>
  dplyr::filter(!sample %in% outliers)

reps <- s2c |>
  dplyr::select(variety, temperature, sample) |>
  dplyr::count(variety, temperature) |>
  tidyr::pivot_wider(names_from=temperature, values_from=n)

write.table(
  reps,
  file=file.path(base_path, 'bio_reps_included.tsv'),
  row.names=F,
  sep='\t'
)

varieties <- levels(s2c$variety)
families <- levels(s2c$family)
heterozygosity_classes <- levels(s2c$heterozygosity)

t2g <- read.table(file.path('ref', 't2g.csv'), sep=',', header=T)

files <- file.path('data/23_28_kallisto_100', s2c$sample, "abundance.h5")
txi_kallisto <- tximport::tximport(
  files,
  type = 'kallisto',
  tx2gene = t2g,
  countsFromAbundance = "lengthScaledTPM"
)
write.table(
	data.frame(txi_kallisto$counts) |> tibble::rownames_to_column(var='GeneID'),
	file = file.path(base_path, 'count.tsv'),
	col.names = c('GeneID', as.vector(s2c$sample)),
	row.names = F,
	sep='\t',
	quote = F
)
dge_list <- edgeR::DGEList(
  counts = txi_kallisto$counts,
  genes = data.frame(rowMeans(txi_kallisto$length)),
  samples = s2c,
  group = s2c$group
)
dge_list <- dge_list[edgeR::filterByExpr(dge_list), ] |>
  edgeR::calcNormFactors()

cpm <- as.data.frame(edgeR::cpm(dge_list$counts)) |>
  dplyr::rename_with(function(x) stringr::str_sub(x, start=7, end=8)) |>
  setNames(dge_list$samples$sample) |>
  tibble::rownames_to_column("GeneID")

write.table(
  cpm,
  file=file.path(base_path, paste0("cpm.tsv")),
  sep="\t",
  row.names = F
)

# Function to plot expression of a single gene
plot_gene <- function(gene_id, directory) {
  dir.create(directory, showWarnings = F)
  filepath <- file.path(directory, paste0(gene_id, '.png'))
  d <- cbind(s2c, log2cpm = log2(edgeR::cpm(dge_list$counts)[gene_id,] + 1) )|>
	dplyr::mutate(
	  heterozygosity = factor(heterozygosity, levels = c("Pure", "Hybrid", "Wild")),
	  family = factor(family, levels = c("A", "B", "C"))
	) |>
	dplyr::arrange(family, heterozygosity) |>
	dplyr::mutate(variety = factor(variety, levels = unique(variety)))
  p <- ggplot2::ggplot(d, ggplot2::aes(x=variety, y=log2cpm, colour=temperature)) +
	ggplot2::facet_wrap(~family, scales = "free_x") +
	ggplot2::scale_color_manual(
		values = colours_23_28
  	) +
	ggplot2::geom_boxplot() +
	ggplot2::ylab("log2(cpm + 1)") +
	ggplot2::ggtitle(gene_id) +
	ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust=1))
  ggplot2::ggsave(p, filename=filepath, height=4, width=6)
}


model <- ~ 0 + group
design <- model.matrix(model, s2c)
colnames(design) <- substr(colnames(design), start=6, stop=nchar(colnames(design)))
fit <- edgeR::voomLmFit(dge_list, design)
fit <- limma::eBayes(fit)

# Set up the desired contrasts
# First consider the temperature effect on each variety
contrast_variety_temperature_string <- function(var_name) {
  groups <- s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(variety == var_name) |>
	dplyr::pull(group) |>
	unique()
  paste0(groups[2], ' - ', groups[1])
}
contrast_variety_temperature_strings <- sapply(varieties, contrast_variety_temperature_string)
contrast_variety_temperature <- do.call(makeContrasts, c(contrast_variety_temperature_strings, list(levels=make.names(colnames(design)))))

# And the main effect of temperature across all varieties
contrast_all_temperature_string <- function() {
   groups_23 <- s2c |>
	 dplyr::filter(temperature == '23°C') |>
	 dplyr::pull(group) |>
	 unique()
  groups_28 <- s2c |>
	dplyr::filter(temperature == '28°C') |>
	dplyr::pull(group) |>
	unique()
  paste0(
	'(',
	paste0(groups_28, collapse= ' + '),
	')/',
	length(groups_28),
	' - (',
	paste0(groups_23, collapse = ' + '),
	')/',
	length(groups_23))
}

contrast_all_temperature <- makeContrasts(contrast_all_temperature_string(), levels=make.names(colnames(design)))
colnames(contrast_all_temperature) <- "Temperature"

# Then where the effect of temperature for a given variety varies from this main effect.
contrast_variety_temperature_interactions_string <- function(var_name) {
  paste0('(',contrast_variety_temperature_string(var_name), ') - (', contrast_all_temperature_string(), ')')
}
contrast_variety_temperature_interaction_strings <- sapply(varieties, contrast_variety_temperature_interactions_string)
contrast_variety_temperature_interaction <- do.call(makeContrasts, c(contrast_variety_temperature_interaction_strings, list(levels=make.names(colnames(design)))))
colnames(contrast_variety_temperature_interaction) <- paste0(varieties, ":Temperature")

# Then similar contrasts, but for considering the main temperature effect within a heterozygosity class
contrast_heterozygosity_temperature_string <- function(het_class) {
   groups_23 <- s2c |>
	 dplyr::filter(temperature == '23°C', heterozygosity == het_class) |>
	 dplyr::pull(group) |>
	 unique()
  groups_28 <- s2c |>
	dplyr::filter(temperature == '28°C', heterozygosity == het_class) |>
	dplyr::pull(group) |>
	unique()
  paste0(
	'((',
	paste0(groups_28, collapse= ' + '),
	')/',
	length(groups_28),
	' - (',
	paste0(groups_23, collapse = ' + '),
	')/',
	length(groups_23),
  	')'
  )
}
contrast_heterozygosity_temperature_strings <- sapply(heterozygosity_classes, contrast_heterozygosity_temperature_string)
contrast_heterozygosity_temperature <- do.call(makeContrasts, c(contrast_heterozygosity_temperature_strings, list(levels=make.names(colnames(design)))))
colnames(contrast_heterozygosity_temperature) <- heterozygosity_classes

het_class_from_var <- function(var_name) {
  s2c |>
	dplyr::filter(variety == var_name) |>
	dplyr::pull(heterozygosity) |>
	unique()
}

# And where the effect of temperature on a variety varies relative to the average temperature effect within this heterozygosity class
contrast_variety_temperature_interaction_within_heterozygosity_string <- function(var_name) {
  paste0('(',contrast_variety_temperature_string(var_name), ') - (', contrast_heterozygosity_temperature_string(het_class_from_var(var_name)), ')')
}
contrast_variety_temperature_interaction_within_heterozygosity_strings <- sapply(varieties, contrast_variety_temperature_interaction_within_heterozygosity_string)
contrast_variety_temperature_interaction_within_heterozygosity <- do.call(makeContrasts, c(contrast_variety_temperature_interaction_within_heterozygosity_strings, list(levels=make.names(colnames(design)))))
colnames(contrast_variety_temperature_interaction_within_heterozygosity) <- paste0(varieties, ":Temperature.Het")

# also contrast temperature responses across heterozygosity classes to see where these vary
contrast_heterozygosity_relative_temperature_response_strings <- list(
  'Pure - Wild' = paste0('(', contrast_heterozygosity_temperature_string("Pure"), ') - (', contrast_heterozygosity_temperature_string("Wild"), ')'),
  'Hybrid - Pure' = paste0('(', contrast_heterozygosity_temperature_string("Hybrid"), ') - (', contrast_heterozygosity_temperature_string("Pure"), ')'),
  'Hybrid - Wild' = paste0('(', contrast_heterozygosity_temperature_string("Hybrid"), ') - (', contrast_heterozygosity_temperature_string("Wild"), ')')
)
contrast_heterozygosity_relative_temperature_response <- do.call(makeContrasts, c(contrast_heterozygosity_relative_temperature_response_strings, list(levels=make.names(colnames(design)))))

all_temperature_contrasts <- cbind(
  contrast_variety_temperature,
  contrast_all_temperature,
  contrast_variety_temperature_interaction,
  contrast_heterozygosity_temperature,
  contrast_variety_temperature_interaction_within_heterozygosity,
  contrast_heterozygosity_relative_temperature_response
)

# Calculate coefficients and t-statistics for these contrasts.
all_temperature_fit <- limma::contrasts.fit(fit, all_temperature_contrasts)
all_temperature_ebayes <- limma::eBayes(all_temperature_fit)
all_temperature_treat <- limma::treat(all_temperature_fit, lfc=lfc)

# Write out the results for the temperature effect on each variety
dir.create(file.path(base_path, 'temperature'))
variety_temperature_response <- function(var_name) {
    variety_temperature_table <- limma::topTreat(all_temperature_treat, coef=var_name, number=Inf) |>
	  tibble::rownames_to_column('GeneID')
	write.table(
	  variety_temperature_table,
	  file = file.path(base_path, 'temperature', paste0(var_name,'_28-23.tsv')),
	  sep="\t", row.names = F
	)
  	print("DEGs for temperature response")
    print(limma::decideTests(all_temperature_treat)[,var_name] |> summary())
}
lapply(varieties, variety_temperature_response)

# Consider the main effect of temperature, i.e. the average effect of temperature across all varieties.
# Do not include genes where there is evidence that the effect for any variety differs from
# the main effect.
# Such genes are identified by P.Value of an F.test (prior to FDR correction to be conservative)
# on the coefficients from the "contrast_variety_temperature_interaction" contrasts described above
interaction_coefs <- colnames(contrast_variety_temperature_interaction)[1:8]
to_exclude <- limma::topTable(all_temperature_ebayes, coef=interaction_coefs, number=Inf) |>
  as.data.frame() |>
  tibble::rownames_to_column('GeneID') |>
  dplyr::filter(P.Value <= alpha) |>
  dplyr::pull(GeneID)
length(to_exclude)
to_consider <- !(row.names(all_temperature_fit) %in% to_exclude)
limma::decideTests(all_temperature_treat[to_consider,]) |> summary() |> as.data.frame() |> dplyr::filter(Var2=="Temperature")
print("DEGs for main effect of temperature across all varieties:")
temperature_main_table <- limma::topTreat(all_temperature_treat[to_consider,], coef="Temperature", number=Inf) |>
	  tibble::rownames_to_column('GeneID')
write.table(temperature_main_table, file = file.path(base_path, 'temperature', 'main_effect_All_28-23.tsv'), sep="\t", row.names = F)

# alternatively, we could have fit a model of ~ temperature * variety with sum contrasts then extract the temperature coefficient,
s2c_sum <- s2c
contrasts(s2c_sum$variety) <- contr.sum(length(varieties))
temp_var_full <- ~ variety * temperature
temp_var_full_design <- model.matrix(temp_var_full, s2c_sum)
colnames(temp_var_full_design)
# We a full model with interactions to identify genes that vary in their response to temperature
# then exclude those that vary from consideration of significant main effects
temp_var_fit <- edgeR::voomLmFit(dge_list, temp_var_full_design)
temp_var_ebayes <- limma::eBayes(temp_var_fit)
temp_var_treat <- limma::treat(temp_var_fit, lfc=lfc)
# This gives practically identical test results
sum(limma::decideTests(all_temperature_treat[,'Temperature']) != limma::decideTests(temp_var_treat[, 'temperature28°C'])) == 0
sum(round(limma::topTreat(temp_var_treat, coef='temperature28°C', number=Inf), 5) != round(limma::topTreat(all_temperature_treat, coef='Temperature', number=Inf), 5)) == 0

# What doees differ is our ability our selection of those to exclude,
# as in this case it would depends on the variety chosen for the intercept
to_exclude_temp_var <- limma::topTable(temp_var_ebayes, coef=11:18, number=Inf) |>
  as.data.frame() |>
  tibble::rownames_to_column('GeneID') |>
  dplyr::filter(P.Value <= alpha) |>
  dplyr::pull(GeneID)
length(to_exclude_temp_var)
# this is the same as if we only perform the F-test on the first 8 coefficients in the all_temperature_treat fit.

# For the heterozygosity specific temperature effects (Pure, Hybrid and Wild),
# we can do the same thing.
het_class_varieties <- function(het_classes) {
  s2c |>
	dplyr::filter(heterozygosity %in% het_classes) |>
	dplyr::pull(variety) |>
	unique()
}
var_temp_interaction_within_het <- function(het_class) {
  limma::topTable(all_temperature_ebayes, coef=paste0(het_class_varieties(het_class), ":Temperature.Het"), number=Inf) |>
	as.data.frame() |>
	tibble::rownames_to_column('GeneID') |>
	dplyr::filter(P.Value <= alpha) |>
	dplyr::pull(GeneID)
}

# remove genes from consideration where the effect of temperature for varieties within that class
# varies significantly from the average effect among varieties of the that class,
# i.e. filter by F.test across relevant coefficients for the var:Temperature.Het effect
to_exclude_het <- lapply(heterozygosity_classes, var_temp_interaction_within_het)
names(to_exclude_het) <- heterozygosity_classes
het_class_main_temperature_effect <- function(het_class) {
  print(paste0(
	"Genes to exclude from assessment of main effect of temperature within ", het_class, ": ",
	length(to_exclude_het[[het_class]])
  ))
  to_consider_het <- !(row.names(all_temperature_fit) %in% to_exclude_het[[het_class]])
  temperature_het_main_table <- limma::topTreat(all_temperature_treat[to_consider_het,], coef=as.character(het_class), number=Inf, lfc=lfc) |>
  	  tibble::rownames_to_column('GeneID')
  write.table(
	temperature_het_main_table,
	file = file.path(base_path, 'temperature', paste0('main_effect_',het_class,'_28-23.tsv')),
	sep="\t", row.names = F
  )
  print(paste0("DEGs for main effect of temperature within ", het_class))
  print(
	limma::decideTests(all_temperature_treat[to_consider_het,]) |>
	  summary() |>
	  as.data.frame() |>
	  dplyr::filter(Var2==as.character(het_class)) |>
	  dplyr::select(Var1, Freq)
  )
  return(NULL)
}
lapply(heterozygosity_classes, het_class_main_temperature_effect)
# We don't have anywhere near the same number of DEGs
# as we did when assessing the main effect of temperature.
# This is probably due to the limited power within each heterozygosity class.


# alternatively, we could fit a model of ~ heterozygosity + heterozygosity:temperature
# this estimates a heterozygosity specific temperature response.
# We block on variety to account for correlated gene expression within a variety.
temp_het_full <- ~ heterozygosity + heterozygosity:temperature
temp_het_full_design <- model.matrix(temp_het_full, s2c)
colnames(temp_het_full_design)
temp_het_fit <- edgeR::voomLmFit(dge_list, temp_het_full_design, block=s2c_sum$variety)
temp_het_ebayes <- limma::eBayes(temp_het_fit)
temp_het_treat <- limma::treat(temp_het_fit, lfc=lfc)

# Many of the same DEGs, though some variation.
# We identify more DEGs for pure and wild, less for hybrids.
limma::decideTests(temp_het_treat[,'heterozygosityPure:temperature28°C']) |> summary()
pure_degs <- row.names(limma::topTreat(all_temperature_treat, coef='Pure', number=Inf, p.value=alpha, lfc=lfc))
pure_degs_considered <- pure_degs[!pure_degs %in% to_exclude_het[["Pure"]]]
length(pure_degs_considered)
length(intersect(
  pure_degs_considered,
  row.names(limma::topTreat(temp_het_treat, coef='heterozygosityPure:temperature28°C', number=Inf, p.value=alpha, lfc=lfc))
))

limma::decideTests(temp_het_treat[,'heterozygosityWild:temperature28°C']) |> summary()
wild_degs <- row.names(limma::topTreat(all_temperature_treat, coef='Wild', number=Inf, p.value=alpha, lfc=lfc))
wild_degs_considered <- wild_degs[!wild_degs %in% to_exclude_het[["Wild"]]]
length(wild_degs_considered)
length(intersect(
  wild_degs_considered,
  row.names(limma::topTreat(temp_het_treat, coef='heterozygosityWild:temperature28°C', number=Inf, p.value=alpha, lfc=lfc))
))

limma::decideTests(temp_het_treat[,'heterozygosityHybrid:temperature28°C']) |> summary()
hybrid_degs <- row.names(limma::topTreat(all_temperature_treat, coef='Hybrid', number=Inf, p.value=alpha, lfc=lfc))
hybrid_degs_considered <- hybrid_degs[!hybrid_degs %in% to_exclude_het[["Hybrid"]]]
length(hybrid_degs_considered)
length(intersect(
  hybrid_degs_considered,
  row.names(limma::topTreat(temp_het_treat, coef='heterozygosityHybrid:temperature28°C', number=Inf, p.value=alpha, lfc=lfc))
))


#
het_class_differential_temperature_response <- function(het_class1, het_class2) {
  to_consider_het <- !(row.names(all_temperature_fit) %in% unique(unlist(to_exclude_het[c(het_class1, het_class2)])))
  temperature_diff_main_table <- limma::topTreat(all_temperature_treat[to_consider_het,], coef=paste0(het_class1, ' - ', het_class2), number=Inf) |>
	  tibble::rownames_to_column('GeneID')
  write.table(
	temperature_diff_main_table,
	file = file.path(base_path, 'temperature', paste0('differential_effect_',het_class1,' - ',het_class2,'_28-23.tsv')),
	sep="\t", row.names = F
  )
  print(paste0("DEGs for differential temperature response between ", het_class1, " and ", het_class2, ":"))
  print(
	limma::decideTests(all_temperature_fit[to_consider_het,]) |>
	  summary() |>
	  as.data.frame() |>
	  dplyr::filter(Var2==paste0(het_class1, ' - ', het_class2)) |>
	  dplyr::select(Var1, Freq)
  )
}
het_class_differential_temperature_response("Pure", "Wild") # None
het_class_differential_temperature_response("Hybrid", "Pure")
# 1 gene has a reduced response in hybrids than pure lines
# "LOC113702219  Coffea arabica putative late blight resistance protein homolog R1A-3
plot_gene("LOC113702219", directory=file.path(base_path, "temperature", "hybrid-pure"))
het_class_differential_temperature_response("Hybrid", "Wild") # None

# Consider the impacts of domestication.
# Assess Pure - Wild for each condition and also averaged across both conditions.
pure_vars <- dplyr::filter(s2c, heterozygosity == "Pure") |> dplyr::pull(variety) |> make.names() |> unique()
wild_vars <- dplyr::filter(s2c, heterozygosity == "Wild") |> dplyr::pull(variety) |> make.names() |> unique()

domestication_contrast_string <- paste0(
  "((", paste0(pure_vars, '.23', collapse = " + "), ")/", length(pure_vars),
  " + (", paste0(pure_vars, '.28', collapse = " + "), ")/", length(pure_vars),
  ")/2 - ((",
   paste0(wild_vars, '.23', collapse = " + "), ")/", length(wild_vars),
  " + (", paste0(wild_vars, '.28', collapse = " + "), ")/", length(wild_vars), ")/2"
)
domestication_contrast_string_23 <- paste0(
  "(", paste0(pure_vars, '.23', collapse = " + "), ")/", length(pure_vars),
  " - (",
  paste0(wild_vars, '.23', collapse = " + "), ")/", length(wild_vars)
)
domestication_contrast_string_28 <- paste0(
  "(", paste0(pure_vars, '.28', collapse = " + "), ")/", length(pure_vars),
  " - (",
  paste0(wild_vars, '.28', collapse = " + "), ")/", length(wild_vars)
)

domestication_contrasts <- limma::makeContrasts(domestication_contrast_string, domestication_contrast_string_23, domestication_contrast_string_28, levels=colnames(design))
colnames(domestication_contrasts) <- c("Pure - Wild", "Pure_23 - Wild_23", "Pure_28 - Wild_28")
domestication_fit <- limma::contrasts.fit(fit, domestication_contrasts)
domestication_treat <- limma::treat(domestication_fit, lfc=lfc)
print("DEGs for domestication")
print(limma::decideTests(domestication_treat) |> summary())

dir.create(file.path(base_path, "domestication"))
domestication_result <- limma::topTreat(domestication_treat, number=Inf, coef="Pure - Wild") |>
	tibble::rownames_to_column("GeneID")
write.table(domestication_result, file = file.path(base_path, 'domestication', paste0('Pure - Wild.tsv')), sep="\t", row.names = F)

domestication_result_23 <- limma::topTreat(domestication_treat, number=Inf, coef="Pure_23 - Wild_23") |>
	tibble::rownames_to_column("GeneID")
write.table(domestication_result_23, file = file.path(base_path, 'domestication', paste0('Pure_23 - Wild_23.tsv')), sep="\t", row.names = F)

domestication_result_28 <- limma::topTreat(domestication_treat, number=Inf, coef="Pure_28 - Wild_28") |>
	tibble::rownames_to_column("GeneID")
write.table(domestication_result_28, file = file.path(base_path, 'domestication', paste0('Pure_28 - Wild_28.tsv')), sep="\t", row.names = F)

# Consider hybrids within family for evidence of heterosis, as above, look averaged across and within each treatment.
variety_from_fam_het <- function(family_name, heterozygosity_class) {
  p <- s2c |>
	dplyr::filter(family == family_name, heterozygosity == heterozygosity_class) |>
	dplyr::pull(variety) |>
	unique() |>
	make.names()
}
contrast_heterozygosity_family_string <- function(family_name, het1, het2) {
  var1 <- variety_from_fam_het(family_name, het1)
  var2 <- variety_from_fam_het(family_name, het2)
  paste0("((",var1,'.23 + ',var1, '.28)/2 - (', var2,".23 + ", var2,".28)/2)")
}
contrast_heterozygosity_family_string_23 <- function(family_name, het1, het2) {
  var1 <- variety_from_fam_het(family_name, het1)
  var2 <- variety_from_fam_het(family_name, het2)
  paste0("(",var1,'.23 - ', var2,".23)")
}
contrast_heterozygosity_family_string_28 <- function(family_name, het1, het2) {
  var1 <- variety_from_fam_het(family_name, het1)
  var2 <- variety_from_fam_het(family_name, het2)
  paste0("(",var1,'.28 - ', var2,".28)")
}
# Contrasts for heterosis
contrast_heterosis_strings <- list(
  "Family A: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("A", "Hybrid", "Wild"), collapse=' + '),
  "Family A: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("A", "Hybrid", "Pure"), collapse=' + '),
  "Family B: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("B", "Hybrid", "Wild"), collapse=' + '),
  "Family B: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("B", "Hybrid", "Pure"), collapse=' + '),
  "Family C: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("C", "Hybrid", "Wild"), collapse=' + '),
  "Family C: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("C", "Hybrid", "Pure"), collapse=' + '),
  "Family A: Hybrid - Wild 23°C" = paste(contrast_heterozygosity_family_string_23("A", "Hybrid", "Wild"), collapse=' + '),
  "Family A: Hybrid - Pure 23°C" = paste(contrast_heterozygosity_family_string_23("A", "Hybrid", "Pure"), collapse=' + '),
  "Family B: Hybrid - Wild 23°C" = paste(contrast_heterozygosity_family_string_23("B", "Hybrid", "Wild"), collapse=' + '),
  "Family B: Hybrid - Pure 23°C" = paste(contrast_heterozygosity_family_string_23("B", "Hybrid", "Pure"), collapse=' + '),
  "Family C: Hybrid - Wild 23°C" = paste(contrast_heterozygosity_family_string_23("C", "Hybrid", "Wild"), collapse=' + '),
  "Family C: Hybrid - Pure 23°C" = paste(contrast_heterozygosity_family_string_23("C", "Hybrid", "Pure"), collapse=' + '),
  "Family A: Hybrid - Wild 28°C" = paste(contrast_heterozygosity_family_string_28("A", "Hybrid", "Wild"), collapse=' + '),
  "Family A: Hybrid - Pure 28°C" = paste(contrast_heterozygosity_family_string_28("A", "Hybrid", "Pure"), collapse=' + '),
  "Family B: Hybrid - Wild 28°C" = paste(contrast_heterozygosity_family_string_28("B", "Hybrid", "Wild"), collapse=' + '),
  "Family B: Hybrid - Pure 28°C" = paste(contrast_heterozygosity_family_string_28("B", "Hybrid", "Pure"), collapse=' + '),
  "Family C: Hybrid - Wild 28°C" = paste(contrast_heterozygosity_family_string_28("C", "Hybrid", "Wild"), collapse=' + '),
  "Family C: Hybrid - Pure 28°C" = paste(contrast_heterozygosity_family_string_28("C", "Hybrid", "Pure"), collapse=' + ')
)
contrast_heterosis <- do.call(makeContrasts, c(contrast_heterosis_strings, list(levels=make.names(colnames(design)))))
heterosis_fit <- limma::contrasts.fit(fit, contrast_heterosis)
heterosis_treat <- limma::treat(heterosis_fit, lfc=lfc)
print("DEGs for heterosis contrasts")
print(limma::decideTests(heterosis_treat) |> summary())

dir.create(file.path(base_path, 'heterosis'), showWarnings = F)
heterosis_result <- function(coef) {
  result <- limma::topTreat(heterosis_treat, number=Inf, coef=coef) |>
	tibble::rownames_to_column("GeneID")
  filename <- fs::path_sanitize(paste0(coef, '.tsv'))
  write.table(result, file = file.path(base_path, 'heterosis', filename), sep="\t", row.names = F)
}
lapply(names(contrast_heterosis_strings), heterosis_result)

heterosis_coef_groups <- list(
  "average" = names(contrast_heterosis_strings)[1:6],
  "23°C" = names(contrast_heterosis_strings)[7:12],
  "28°C" = names(contrast_heterosis_strings)[13:18]
)
get_heterosis_candidates <- function(coef_group) {
  print(coef_group)
  heterosis_coefs <- heterosis_coef_groups[[coef_group]]
  print(heterosis_coefs)
  diff_parents <- heterosis_treat$p.value[, heterosis_coefs] |>
	as.data.frame() |>
	dplyr::filter_all(dplyr::all_vars(. <=alpha)) |>
	row.names()
  same_direction <- heterosis_treat$coefficients[, heterosis_coefs] |>
	as.data.frame() |>
	dplyr::filter(dplyr::if_all(dplyr::everything(), ~ . > 0)|dplyr::if_all(dplyr::everything(), ~ . < 0)) |>
	row.names()
  heterosis_candidates <- intersect(diff_parents, same_direction)
  print(paste0("Heterosis candidates for ", coef_group, " condition:", length(heterosis_candidates)))
  return(heterosis_candidates)
}
heterosis_candidates <- sapply(names(heterosis_coef_groups), get_heterosis_candidates)

heterosis_average_qval <- heterosis_treat$p.value[heterosis_candidates$average, ][, heterosis_coef_groups$average] |>
  apply( 2, p.adjust) |>
  as.data.frame() |>
  dplyr::filter_all(dplyr::all_vars(. <= alpha))
lapply(row.names(heterosis_average_qval), plot_gene, directory=file.path(base_path, 'heterosis'))
# A single gene, LOC113703638: GST-T1-like

heterosis_23_qval <- heterosis_treat$p.value[heterosis_candidates$`23°C`, ][, heterosis_coef_groups$`23°C`] |>
  apply( 2, p.adjust) |>
  as.data.frame() |>
  dplyr::filter_all(dplyr::all_vars(. <= alpha))
lapply(row.names(heterosis_23_qval), plot_gene, directory=file.path(base_path, 'heterosis'))
# None

heterosis_28_qval <- heterosis_treat$p.value[heterosis_candidates$`28°C`, ][, heterosis_coef_groups$`28°C`] |>
  apply( 2, p.adjust) |>
  as.data.frame() |>
  dplyr::filter_all(dplyr::all_vars(. <= alpha))
lapply(row.names(heterosis_28_qval), plot_gene, directory=file.path(base_path, 'heterosis'))
# A single gene LOC113723671 (uncharacterised)



sink(NULL, type="message")
sink(NULL, type="output")
