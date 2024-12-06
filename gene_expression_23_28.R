# Title     : Analysis of TempHet data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/1/2024
base_path <- file.path('output', "gene_expression_23_28")
qc_path <- file.path(base_path, 'qc')
outputfile <- file(file.path(base_path, 'output.txt'))
msgfile <- file(file.path(base_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

alpha <- 0.05
lfc <- log2(1.1) # https://doi.org/10.1093/bioinformatics/btp053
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

table(s2c$family, s2c$heterozygosity, s2c$temperature)
table(s2c$variety, s2c$temperature)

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
  tibble::rownames_to_column("GeneID")

write.table(
  cpm,
  file=file.path(base_path, paste0("cpm.txt")),
  sep="\t",
  row.names = F
)

model <- ~ 0 + group
design <- model.matrix(model, s2c)
colnames(design) <- substr(colnames(design), start=6, stop=nchar(colnames(design)))
voom_object <- limma::voom(dge_list, design)
fit <- limma::lmFit(voom_object, design)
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
	'(',
	paste0(groups_28, collapse= ' + '),
	')/',
	length(groups_28),
	' - (',
	paste0(groups_23, collapse = ' + '),
	')/',
	length(groups_23))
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

# And interactions within heterozygosity class
contrast_variety_temperature_interaction_within_heterozygosity_string <- function(var_name) {
  paste0('(',contrast_variety_temperature_string(var_name), ') - (', contrast_heterozygosity_temperature_string(het_class_from_var(var_name)), ')')
}
contrast_variety_temperature_interaction_within_heterozygosity_strings <- sapply(varieties, contrast_variety_temperature_interaction_within_heterozygosity_string)
contrast_variety_temperature_interaction_within_heterozygosity <- do.call(makeContrasts, c(contrast_variety_temperature_interaction_within_heterozygosity_strings, list(levels=make.names(colnames(design)))))
colnames(contrast_variety_temperature_interaction_within_heterozygosity) <- paste0(varieties, ":Temperature.Het")

# also consider significant differences in temperature response across heterozygosity classes.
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

# Now fit these contrasts and perform tests
all_temperature_fit <- limma::contrasts.fit(fit, all_temperature_contrasts)
all_temperature_fit <- limma::treat(all_temperature_fit, lfc=lfc)
limma::decideTests(all_temperature_fit) |> summary()

# Write out the results per variety temperature contrast
dir.create(file.path(base_path, 'temperature'))
variety_temperature_response <- function(var_name) {
    variety_temperature_table <- limma::topTreat(all_temperature_fit, coef=var_name, number=Inf) |>
	  tibble::rownames_to_column('GeneID')
	write.table(
	  variety_temperature_table,
	  file = file.path(base_path, 'temperature', paste0(var_name,'_28-23.tsv')),
	  sep="\t", row.names = F
	)
}
lapply(varieties, variety_temperature_response)

# For consideration of main temperature effects we need to filter out genes
# where there is evidence of variation among varieties for this main effect.
# For the all varieties temperature effect this means filtering by P.Value of F.test
# across all variety:Temperature coefficients

to_exclude <- limma::topTreat(all_temperature_fit, coef=paste0(varieties, ":Temperature"), number=Inf) |>
  as.data.frame() |>
  tibble::rownames_to_column('GeneID') |>
  dplyr::filter(P.Value <= alpha) |>
  dplyr::pull(GeneID)
length(to_exclude)
# 3974 genes with evidence of a variety effect that differs from the estimated main effect.
to_consider <- !(row.names(all_temperature_fit) %in% to_exclude)
limma::decideTests(all_temperature_fit[to_consider,]) |> summary() |> as.data.frame() |> dplyr::filter(Var2=="Temperature")
# 553 down and 589 up
temperature_main_table <- limma::topTreat(all_temperature_fit[to_consider,], coef="Temperature", number=Inf) |>
	  tibble::rownames_to_column('GeneID')
write.table(temperature_main_table, file = file.path(base_path, 'temperature', 'main_effect_All_28-23.tsv'), sep="\t", row.names = F)

# For the heterozygosity temperature effects (Pure, Hybrid and Wild),
# this means filtering by F.test across respective varieties for the var:Temperature.Het effect
het_class_varieties <- function(het_classes) {
  s2c |>
	dplyr::filter(heterozygosity %in% het_classes) |>
	dplyr::pull(variety) |>
	unique()
}

het_class_main_temperature_effect <- function(het_class) {
  to_exclude_het <- limma::topTreat(all_temperature_fit, coef=paste0(het_class_varieties(het_class), ":Temperature"), number=Inf) |>
	as.data.frame() |>
	tibble::rownames_to_column('GeneID') |>
	dplyr::filter(P.Value <= alpha) |>
	dplyr::pull(GeneID)
  print(length(to_exclude_het))
  to_consider_het <- !(row.names(all_temperature_fit) %in% to_exclude_het)
  print(limma::decideTests(all_temperature_fit[to_consider_het,]) |> summary() |> as.data.frame() |> dplyr::filter(Var2==as.character(het_class)))
  temperature_het_main_table <- limma::topTreat(all_temperature_fit[to_consider_het,], coef=het_class, number=Inf) |>
	  tibble::rownames_to_column('GeneID')
  write.table(
	temperature_het_main_table,
	file = file.path(base_path, 'temperature', paste0('main_effect_',het_class,'_28-23.tsv')),
	sep="\t", row.names = F
  )
}
lapply(heterozygosity_classes, het_class_main_temperature_effect)

# Also compare temperature responses across heterozygosity classes
# really just pure and wild to consider domestication impacts on temperature response
# For hybrids we would need to do this within family...
heterozygosity_relative_temperature_effect <- function(het_classes) {
  print(het_classes)
  to_exclude_het <- limma::topTreat(all_temperature_fit, coef=paste0(het_class_varieties(het_classes), ":Temperature"), number=Inf) |>
	as.data.frame() |>
	tibble::rownames_to_column('GeneID') |>
	dplyr::filter(P.Value <= alpha) |>
	dplyr::pull(GeneID)
  print(length(to_exclude_het))
  to_consider_het <- !(row.names(all_temperature_fit) %in% to_exclude_het)
  return(limma::decideTests(all_temperature_fit[to_consider_het,]) |> summary() |> as.data.frame() |> dplyr::filter(Var2==paste0(het_classes, collapse= ' - ')))
}
het_class_pairs <- list(c("Pure", "Wild"),  c("Hybrid", "Pure") , c("Hybrid", "Wild"))
lapply(het_class_pairs, heterozygosity_relative_temperature_effect)
# Nothing detected.


# Now consider domestication and heterosis, averaging the effects across temperature conditions for each variety.
# First some helper functions to generate appropriate contrasts below.
family_member <- function(heterozygosity_class) {
  s2c |> dplyr::filter(heterozygosity == heterozygosity_class) |>
	dplyr::pull(variety) |>
	unique() |>
	make.names()
}
heterozygosity_contrast_string <- function(pair) {
  paste0(
	"(",
	paste0(paste0(
	  "((",
	  family_member(pair[1]), ".28 + ",
	  family_member(pair[1]), ".23)/2 - (",
	  family_member(pair[2]), ".28 + ",
	  family_member(pair[2]), ".23)/2)"
	), collapse= ' + '),
	')/',
	length(families)
  )
}

# Consider domestication (pure vs wild).
het_contrast_levels <- list(c("Pure", "Wild"))
het_contrast_strings <- lapply(het_contrast_levels, heterozygosity_contrast_string)
names(het_contrast_strings) <- lapply(het_contrast_levels,paste0, collapse=" - ")
het_contrasts <- do.call(makeContrasts, c(het_contrast_strings, list(levels=colnames(design))))

heterozygosity_fit <- limma::treat(limma::contrasts.fit(fit, het_contrasts), lfc=lfc)
limma::decideTests(heterozygosity_fit) |> summary()

dir.create(file.path(base_path, 'domestication'), showWarnings = F)
heterozygosity_result <- function(het_levels) {
  result <- limma::topTreat(heterozygosity_fit, number=Inf, coef=paste0(het_levels, collapse = ' - ')) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(base_path, 'domestication', paste0(paste0(het_levels, collapse=' - '), '.tsv')), sep="\t", row.names = F)
}
lapply(het_contrast_levels, heterozygosity_result)

# Considered hybrids within family for evidence of heterosis.
# More helper functions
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
  paste0("(",var1,".28 + ", var1, '.23)/2 - (', var2,".28 + ", var2, ".23)/2")
}

# Contrasts for heterosis
contrast_heterosis_strings <- list(
  "Family A: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("A", "Hybrid", "Wild"), collapse=' + '),
  "Family A: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("A", "Hybrid", "Pure"), collapse=' + '),
  "Family B: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("B", "Hybrid", "Wild"), collapse=' + '),
  "Family B: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("B", "Hybrid", "Pure"), collapse=' + '),
  "Family C: Hybrid - Wild" = paste(contrast_heterozygosity_family_string("C", "Hybrid", "Wild"), collapse=' + '),
  "Family C: Hybrid - Pure" = paste(contrast_heterozygosity_family_string("C", "Hybrid", "Pure"), collapse=' + ')
)
contrast_heterosis <- do.call(makeContrasts, c(contrast_heterosis_strings, list(levels=make.names(colnames(design)))))
heterosis_fit <- limma::treat(limma::contrasts.fit(fit, contrast_heterosis), lfc=lfc)

dir.create(file.path(base_path, 'heterosis'), showWarnings = F)
heterosis_result <- function(coef) {
  result <- limma::topTreat(heterosis_fit, number=Inf, coef=coef) |>
	tibble::rownames_to_column("GeneID")
  filename <- fs::path_sanitize(paste0(coef, '.tsv'))
  write.table(result, file = file.path(base_path, 'heterosis', filename), sep="\t", row.names = F)
}
lapply(names(contrast_heterosis_strings), heterosis_result)

# Our interest is in genes that are likely to be heterotic across all families
# For this we filter for all p.values across all families being below alpha and fc being in the same direction
# and apply these filters before FDR correction
diff_parents <- heterosis_fit$p.value |>
  as.data.frame() |>
  dplyr::filter_all(dplyr::all_vars(. <=alpha)) |>
  row.names()
same_direction <- heterosis_fit$coefficients |>
  as.data.frame() |>
  dplyr::filter(dplyr::if_all(dplyr::everything(), ~ . > 0)|dplyr::if_all(dplyr::everything(), ~ . < 0)) |>
  row.names()
heterosis_candidates <- intersect(diff_parents, same_direction)
heterosis_qval <- heterosis_fit$p.value[heterosis_candidates, ] |>
  apply( 2, p.adjust) |>
  as.data.frame() |>
  dplyr::filter_all(dplyr::all_vars(. <= alpha))

heterosis_summary <- data.frame(
  GeneID = row.names(heterosis_qval),
  q.val = apply(heterosis_qval, 1, function(x) max(x)),
  logFC = apply(heterosis_fit$coefficients[row.names(heterosis_qval),], 1, function(x) mean(x))
) |>
  dplyr::arrange(q.val)
write.table(heterosis_summary, file = file.path(base_path, 'heterosis', 'heterotic_genes.tsv'), sep="\t", row.names = F)

# prepare plots of the expression for the top candidates for heterosis:
gene_plot_path <- file.path(base_path, 'heterosis')
dir.create(gene_plot_path, showWarnings = F)
plot_gene <- function(gene_id) {
  d <- cbind(s2c, log2cpm = log2(edgeR::cpm(dge_list$counts)[gene_id,] + 1) )|>
	dplyr::mutate(
	  heterozygosity = factor(heterozygosity, levels = c("Pure", "Hybrid", "Wild")),
	  family = factor(family, levels = c("A", "B", "C"))
	) |>
	dplyr::arrange(family, heterozygosity) |>
	dplyr::mutate(variety = factor(variety, levels = unique(variety)))
  p <- ggplot2::ggplot(d, ggplot2::aes(x=variety, y=log2cpm, colour=heterozygosity)) +
	ggplot2::facet_wrap(~family, scales = "free_x") +
	ggplot2::geom_boxplot() +
	ggplot2::ylab("log2(cpm + 1)") +
	ggplot2::ggtitle(gene_id) +
	ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust=1))
  ggplot2::ggsave(p, filename=file.path(gene_plot_path, paste0(gene_id, '.png')), height=4, width=6)
}
lapply(heterosis_summary$GeneID, plot_gene)

sink(NULL, type="message")
sink(NULL, type="output")
