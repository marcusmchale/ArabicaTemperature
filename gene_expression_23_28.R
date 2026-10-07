# Title     : Analysis of TempHet data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/1/2024
source("configuration.R")

base_path <- file.path('output', "gene_expression_23_28")
qc_path <- file.path(base_path, 'qc')
outputfile <- file(file.path(base_path, 'output.txt'))
msgfile <- file(file.path(base_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

makeContrasts <- limma::makeContrasts

outliers <- scan(file.path(qc_path, 'outliers.txt'), what=character())
exclude_plants <- read.table('data/plants_to_exclude_23_28.txt', header=T, sep=',')$Plant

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

# Remove plants to be excluded and libraries that had low diversity.
s2c <- s2c |>
	dplyr::filter(!sample %in% outliers) |>
	dplyr::filter(!plant %in% exclude_plants)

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
nrow(dge_list)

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
	ggplot2::xlab(ggplot2::element_blank()) +
	ggplot2::ylab("log2(cpm + 1)") +
	ggplot2::ggtitle(gene_id) +
	ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust=1))
  ggplot2::ggsave(p, filename=filepath, height=4, width=6)
}

plot_gene("LOC113716658", directory=file.path(base_path, 'temperature'))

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

all_temperature_contrasts <- cbind(
  contrast_variety_temperature,
  contrast_all_temperature,
  contrast_variety_temperature_interaction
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
to_exclude <- limma::topTable(all_temperature_ebayes, coef=colnames(contrast_variety_temperature_interaction), number=Inf) |>
  as.data.frame() |>
  tibble::rownames_to_column('GeneID') |>
  dplyr::filter(P.Value <= alpha) |>
  dplyr::pull(GeneID)
length(to_exclude)
to_consider <- !(row.names(all_temperature_fit) %in% to_exclude)
sum(to_consider)


limma::decideTests(all_temperature_treat[to_consider,]) |> summary() |> as.data.frame() |> dplyr::filter(Var2=="Temperature")
print("DEGs for main effect of temperature across all varieties:")
temperature_main_table <- limma::topTreat(all_temperature_treat[to_consider,], coef="Temperature", number=Inf) |>
	  tibble::rownames_to_column('GeneID')
write.table(temperature_main_table, file = file.path(base_path, 'temperature', 'main_effect_All_28-23.tsv'), sep="\t", row.names = F)

pif4 <- c("LOC113698616","LOC113701631")
pif4 %in% to_exclude

## Consider the impacts of domestication.
## Assess Pure - Wild averaged across both conditions.
pure_vars <- dplyr::filter(s2c, heterozygosity == "Pure") |> dplyr::pull(variety) |> make.names() |> unique()
wild_vars <- dplyr::filter(s2c, heterozygosity == "Wild") |> dplyr::pull(variety) |> make.names() |> unique()

domestication_contrast_string <- paste0(
  "((", paste0(pure_vars, '.23', collapse = " + "), ")/", length(pure_vars),
  " + (", paste0(pure_vars, '.28', collapse = " + "), ")/", length(pure_vars),
  ")/2 - ((",
   paste0(wild_vars, '.23', collapse = " + "), ")/", length(wild_vars),
  " + (", paste0(wild_vars, '.28', collapse = " + "), ")/", length(wild_vars), ")/2"
)

domestication_contrasts <- limma::makeContrasts(domestication_contrast_string, levels=colnames(design))
colnames(domestication_contrasts) <- c("Pure - Wild")
domestication_fit <- limma::contrasts.fit(fit, domestication_contrasts)
domestication_treat <- limma::treat(domestication_fit, lfc=lfc)
print("DEGs for domestication")
print(limma::decideTests(domestication_treat) |> summary())

dir.create(file.path(base_path, "domestication"))
domestication_result <- limma::topTreat(domestication_treat, number=Inf, coef="Pure - Wild") |>
	tibble::rownames_to_column("GeneID")
write.table(domestication_result, file = file.path(base_path, 'domestication', paste0('Pure - Wild.tsv')), sep="\t", row.names = F)

# Plot for the SAUR genes
# saur 36-like
plot_gene("LOC113703355", directory=file.path(base_path, 'domestication'))
# SAUR78-like LOC113695689
plot_gene("LOC113695689", directory=file.path(base_path, 'domestication'))
# SAUR50-like LOC113689999),
plot_gene("LOC113689999", directory=file.path(base_path, 'domestication'))




# Consider heterosis, as above, look averaged across treatments.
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
heterosis_fit <- limma::contrasts.fit(fit, contrast_heterosis)
heterosis_treat <- limma::treat(heterosis_fit, lfc=lfc)

#lfc_heterosis <- log2(2)
lfc_heterosis <- lfc

print("DEGs for heterosis contrasts")
print(limma::decideTests(heterosis_treat) |> summary())

dir.create(file.path(base_path, 'heterosis'), showWarnings = F)
heterosis_result <- function(coef) {
  result <- limma::topTreat(heterosis_treat, number=Inf, coef=coef) |>
	tibble::rownames_to_column("GeneID")
  filename <- fs::path_sanitize(paste0(coef, '.tsv'))
  write.table(result, file = file.path(base_path, 'heterosis', filename), sep="\t", row.names = F)
  result |>
	  dplyr::mutate(contrast = coef)
}
each_heterosis_result <- lapply(names(contrast_heterosis_strings), heterosis_result)

## To be able to apply FDR correction fo heterosis candidates
# we need to perform an analysis using the conjunction of all hybrid-parent tests.
# this requires replicating what limma does but one-sided,
#
# then put it back together into a two tailed test.
beta <- heterosis_fit$coefficients
se <- heterosis_fit$stdev.unscaled * sqrt(heterosis_fit$s2.post)
df <- heterosis_fit$df.total

# Positive direction: beta > +LFC
t_pos <- (beta - lfc_heterosis) / se
p_pos <- pt(t_pos, df = df, lower.tail = FALSE)

# Negative direction: beta < -LFC
t_neg <- (-beta - lfc_heterosis) / se
p_neg <- pt(t_neg, df = df, lower.tail = FALSE)

# Six-way conjunction within each direction
p_conj_pos <- apply(p_pos, 1, max)
p_conj_neg <- apply(p_neg, 1, max)

# Either all-positive OR all-negative
p_conj <- pmin(p_conj_pos, p_conj_neg)

# Two-sided conjunction P-value
p_conj_2sided <- pmin(1, 2 * p_conj)

q_conj <- p.adjust(p_conj_2sided, method = "BH")


# summarise this along with evidence for global mid-parent heterosis since we don't get any candidates passing FDR
contrast_global_heterosis_string <- paste0(
  "(",
  paste(contrast_heterosis_strings, collapse = " + "),
  ")/6"
)

contrast_global_heterosis <- limma::makeContrasts(
  contrasts = contrast_global_heterosis_string,
  levels = make.names(colnames(design))
)

heterosis_global_fit <- limma::contrasts.fit(fit, contrast_global_heterosis)
heterosis_global_treat <- limma::treat(heterosis_global_fit, lfc=lfc_heterosis)

#merged_heterosis_q_values <- purrr::reduce(each_heterosis_result, dplyr::full_join) |>
#	dplyr::select(GeneID, adj.P.Val, contrast) |>
#	tidyr::pivot_wider(id_cols=GeneID, names_from=contrast, values_from=adj.P.Val)


# The conjunction test is a bit strict across families, so consider conjunction within family,
# then stouffer to combine evidence across families

family_bph_pos <- cbind(
  "Family A" = apply(
    p_pos[, c("Family A: Hybrid - Wild",
              "Family A: Hybrid - Pure")],
    1, max
  ),
  "Family B" = apply(
    p_pos[, c("Family B: Hybrid - Wild",
              "Family B: Hybrid - Pure")],
    1, max
  ),
  "Family C" = apply(
    p_pos[, c("Family C: Hybrid - Wild",
              "Family C: Hybrid - Pure")],
    1, max
  )
)

family_bph_neg <- cbind(
  "Family A" = apply(
    p_neg[, c("Family A: Hybrid - Wild",
              "Family A: Hybrid - Pure")],
    1, max
  ),
  "Family B" = apply(
    p_neg[, c("Family B: Hybrid - Wild",
              "Family B: Hybrid - Pure")],
    1, max
  ),
  "Family C" = apply(
    p_neg[, c("Family C: Hybrid - Wild",
              "Family C: Hybrid - Pure")],
    1, max
  )
)

family_bph_2sided <- pmin(
  2 * pmin(family_bph_pos, family_bph_neg), 1
)

family_bph_q <- apply(
  family_bph_2sided,
  2,
  p.adjust,
  method = "BH"
) |>
	as.data.frame() |>
	tibble::rownames_to_column(var='GeneID') |>
	dplyr::rename(
		"BPH Family A" = "Family A",
		"BPH Family B" = "Family B",
		"BPH Family C" = "Family C"
	)


# Stouffer's method combines the family-level p-values.
# Equal weighting means each family contributes equally.

z_pos <- qnorm(1 - family_bph_pos)
z_neg <- qnorm(1 - family_bph_neg)

z_combined_pos <- rowSums(z_pos) / sqrt(3)
z_combined_neg <- rowSums(z_neg) / sqrt(3)

p_combined_pos <- pnorm(
  z_combined_pos,
  lower.tail = FALSE
)

p_combined_neg <- pnorm(
  z_combined_neg,
  lower.tail = FALSE
)

p_combined_bph <- pmin(
  p_combined_pos,
  p_combined_neg
)

p_combined_bph_2sided <- pmin(
  2 * p_combined_bph,
  1
)

q_combined_bph <- p.adjust(
  p_combined_bph_2sided,
  method = "BH"
)


heterosis_table <- limma::topTreat(heterosis_global_treat, number=Inf, sort.by="none") |>
 	tibble::rownames_to_column('GeneID') |>
	#dplyr::left_join(family_bph_q, by='GeneID') |>
	dplyr::mutate(
		p_BPH=p_conj,
		q_BPH=q_conj,
		p_BPH_Combined=p_combined_bph_2sided,
		q_BPH_Combined=q_combined_bph,
	) |>
	dplyr::select(-rowMeans.txi_kallisto.length., -AveExpr, -t) |>
	dplyr::arrange(q_BPH_Combined, q_BPH, adj.P.Val)

write.table(heterosis_table, file = file.path(base_path, 'heterosis', paste0('heterosis_with_conjunction.tsv')), sep="\t", row.names = F)

heterosis_candidates <- heterosis_table |>
	dplyr::filter(adj.P.Val <= alpha) |>
	dplyr::pull(GeneID)

length(heterosis_candidates)
# 204 genes displaying evidence of MPH, though without the more formal conjunction testing.
# One of these emerges as the best candidate for the more stringent test of BPH, but still fails FDR.
# LOC113703638: GST-T1-like.
# Two genes emerge when we form the conjunction within family and aggregate across families using stouffer method.
# These are the same GST-T1-like and LOC113718888,
# a predicted Cell cycle organisation.organelle division.mitochondrion and peroxisome division.DRP3-recruiting factor (FIS1)
# like gene, FIS1 is associated with peroxisome formation.
# https://pmc.ncbi.nlm.nih.gov/articles/PMC6722239/
# So potentially increased peroxisome division as sites to manage redox stress?'


sink(NULL, type="message")
sink(NULL, type="output")
