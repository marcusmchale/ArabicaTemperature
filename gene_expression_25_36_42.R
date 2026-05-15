# Title     : Analysis of heat wave data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/11/2024
source("configuration.R")

alt_base_path <- file.path('output', "gene_expression_25_36_42")
base_path <- file.path('output', "gene_expression_25_36_42")
dir.create(file.path(base_path), showWarnings = F)
qc_path <- file.path(alt_base_path, 'qc')
outputfile <- file(file.path(base_path, 'output.txt'))
msgfile <- file(file.path(base_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

makeContrasts <- limma::makeContrasts

outliers <- scan(file.path(qc_path, 'outliers.txt'), what=character())

s2c <- read.table(file.path('samples/bio_samples_25_36_42_with_plant.csv'), sep=',', header=T, stringsAsFactors = F) |>
  dplyr::mutate(
    plant = factor(plant, levels=unique(plant)),
	sample = factor(sample, levels = unique(sample)),
	temperature = factor(temperature, levels=c("25°C", "36°C", "42°C")),
	day.hour = paste(day, hour, sep="."),
	group = paste(day, hour, gsub("°C", "", temperature), sep='.')
  ) |>
  dplyr::arrange(temperature, day, hour) |>
  dplyr::mutate(
	day.hour = factor(day.hour, levels=unique(day.hour)),
	group = factor(group, levels=unique(group))
  )
table(s2c$temperature, s2c$day.hour)

# Remove library that had low diversity (day 7 at 36°C).
s2c <- s2c |>
  dplyr::filter(!sample %in% outliers)
table(s2c$temperature, s2c$day.hour)

reps <- s2c |>
  dplyr::select(temperature, day.hour) |>
  dplyr::count(temperature, day.hour) |>
  tidyr::pivot_wider(names_from=temperature, values_from=n, values_fill=0)

write.table(
  reps,
  file=file.path(base_path, 'bio_reps_included.tsv'),
  row.names=F,
  sep='\t'
)

t2g <- read.table(file.path('ref', 't2g.csv'), sep=',', header=F)

files <- file.path('data/25_36_42_kallisto_100', s2c$sample, "abundance.h5")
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

nrow(dge_list) # 33588

cpm <- as.data.frame(edgeR::cpm(dge_list$counts)) |>
  setNames(dge_list$samples$sample) |>
  tibble::rownames_to_column("GeneID")

write.table(
  cpm,
  file=file.path(base_path, paste0("cpm.tsv")),
  sep="\t",
  row.names = F
)

# prepare contrasts to assess

model <- ~ 0 + group
design <- model.matrix(model, s2c)
#account for repeated measurements from the same plant
v <- limma::voom(dge_list, design)
corfit <- limma::duplicateCorrelation(v, design, block = s2c$plant)
# correlation is weak but not nothing, 0.17
# account for this in fitting the model
fit <- limma::lmFit(v, design, block=s2c$plant, correlation=corfit$consensus)
fit <- limma::eBayes(fit)

# Set up the desired contrasts
group_contrast_string <- function(group) {
  paste0("group",group, ' - ', "group0.3.25")
}
groups <- levels(s2c$group)
treatment_groups <- groups[groups != "0.3.25"]
contrast_each_group <- paste0(unname(sapply(treatment_groups, group_contrast_string)))

contrast_each_group <- do.call(makeContrasts, c(contrast_each_group, list(levels=colnames(design))))
colnames(contrast_each_group) <- treatment_groups
contrast_group_fit <- limma::treat(limma::contrasts.fit(fit, contrast_each_group), lfc=lfc)
limma::decideTests(contrast_group_fit) |> summary()

dir.create(file.path(base_path, 'treat-control'), showWarnings = FALSE)
group_result <- function(group) {
  result <- limma::topTreat(contrast_group_fit, number=Inf, coef=group) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(base_path, 'treat-control', paste0(group,'.tsv')), sep="\t", row.names = F)
}
lapply(treatment_groups, group_result)

# derive the set of genes that are differentially expressed across all contrasts in the same direction
# calculate the mean logFC for writing to annotations file used to interpret heatmap
get_dir <- function(coef, direction) {
  if (direction == 'up') {
  	limma::topTreat(contrast_group_fit, number=Inf, coef=coef, p.value=alpha) |>
  		dplyr::filter(logFC > 0)
  } else if (direction == 'down') {
	limma::topTreat(contrast_group_fit, number=Inf, coef=coef, p.value=alpha) |>
  		dplyr::filter(logFC < 0)
  }
}
merge_by_gene <- function(df1, df2) {
  if (!('GeneID' %in% colnames(df1))) {
	df1 <- df1 |> tibble::rownames_to_column('GeneID') |>
	  dplyr::select('GeneID', 'logFC')
  }
  df2 <- df2 |> tibble::rownames_to_column('GeneID') |>
	  dplyr::select('GeneID', 'logFC')
  df1 |>
	  dplyr::inner_join(df2, by='GeneID')
}

up_all_treatment_groups <- Reduce(merge_by_gene, lapply(treatment_groups, get_dir, direction='up')) |>
  dplyr::mutate(logFC = rowMeans(dplyr::across(dplyr::matches('logFC')))) |>
  dplyr::select(GeneID, logFC)
down_all_treatment_groups <- Reduce(merge_by_gene, lapply(treatment_groups, get_dir, direction='down')) |>
  dplyr::mutate(logFC = rowMeans(dplyr::across(dplyr::matches('logFC')))) |>
  dplyr::select(GeneID, logFC)
deg_all_treatment_groups <- rbind(up_all_treatment_groups, down_all_treatment_groups)
write.table(deg_all_treatment_groups, file = file.path(base_path, 'treat-control', paste0('all_same_direction','.tsv')), sep="\t", row.names = F)

writeLines(up_all_treatment_groups$GeneID, file.path(base_path, 'treat-control', paste0('all_up','.txt')))
writeLines(down_all_treatment_groups$GeneID, file.path(base_path, 'treat-control', paste0('all_down','.txt')))
writeLines(row.names(contrast_group_fit), file.path(base_path, 'treat-control', paste0('background','.txt')))

# conversely find those genes that differ in their direction at any timepoint
up_any_treatment_group <- lapply(treatment_groups, get_dir, direction='up') |>
  lapply(tibble::rownames_to_column, var='GeneID') |>
  setNames(treatment_groups) |>
  dplyr::bind_rows(.id='group') |>
  dplyr::select(group, GeneID, logFC)
down_any_treatment_group <- lapply(treatment_groups, get_dir, direction='down') |>
  lapply(tibble::rownames_to_column, var='GeneID') |>
  setNames(treatment_groups) |>
  dplyr::bind_rows(.id='group') |>
  dplyr::select(group, GeneID, logFC)
diff_any_treatment_group <- dplyr::bind_rows(up_any_treatment_group, down_any_treatment_group) |>
  dplyr::mutate(
	time = stringr::str_extract(group, '[0-9]{1,2}\\.[0-9]'),
	temperature = paste0('T', substr(group, nchar(group)-1, nchar(group)))
  ) |>
  dplyr::select(-group) |>
  tidyr::pivot_wider(values_from=logFC, names_from=temperature) |>
  dplyr::filter(!is.na(T36) & !is.na(T42)) |>
  dplyr::filter(sign(T36) != sign(T42))

writeLines(diff_any_treatment_group$GeneID, file.path(base_path, 'treat-control', paste0('diff_rel_control','.txt')))

groups_36 <- treatment_groups[grepl('36', treatment_groups)]
up_all_36_groups <- Reduce(merge_by_gene, lapply(groups_36, get_dir, direction='up')) |>
  dplyr::mutate(logFC = rowMeans(dplyr::across(dplyr::matches('logFC')))) |>
  dplyr::select(GeneID, logFC)
down_all_36_groups <- Reduce(merge_by_gene, lapply(groups_36, get_dir, direction='down')) |>
  dplyr::mutate(logFC = rowMeans(dplyr::across(dplyr::matches('logFC')))) |>
  dplyr::select(GeneID, logFC)
deg_all_36_groups <- rbind(up_all_36_groups, down_all_36_groups)
write.table(deg_all_36_groups, file = file.path(base_path, 'treat-control', paste0('all_same_direction_36','.tsv')), sep="\t", row.names = F)

writeLines(up_all_36_groups$GeneID, file.path(base_path, 'treat-control', paste0('all_up_36','.txt')))
writeLines(down_all_36_groups$GeneID, file.path(base_path, 'treat-control', paste0('all_down_36','.txt')))

groups_42 <- treatment_groups[grepl('42', treatment_groups)]
up_all_42_groups <- Reduce(merge_by_gene, lapply(groups_42, get_dir, direction='up')) |>
  dplyr::mutate(logFC = rowMeans(dplyr::across(dplyr::matches('logFC')))) |>
  dplyr::select(GeneID, logFC)
down_all_42_groups <- Reduce(merge_by_gene, lapply(groups_42, get_dir, direction='down')) |>
  dplyr::mutate(logFC = rowMeans(dplyr::across(dplyr::matches('logFC')))) |>
  dplyr::select(GeneID, logFC)
deg_all_42_groups <- rbind(up_all_42_groups, down_all_42_groups)
write.table(deg_all_42_groups, file = file.path(base_path, 'treat-control', paste0('all_same_direction_42','.tsv')), sep="\t", row.names = F)

writeLines(up_all_42_groups$GeneID, file.path(base_path, 'treat-control', paste0('all_up_42','.txt')))
writeLines(down_all_42_groups$GeneID, file.path(base_path, 'treat-control', paste0('all_down_42','.txt')))

# write fold changes for clustering analysis
# Note this was initially performed then removed due to the strong influence of H6 on clustering,
# also expect that many of these DEGs are tied to the circadian clock.
#deg <- limma::decideTests(contrast_group_fit) |>
#  as.data.frame() |>
#  dplyr::filter_all(dplyr::any_vars(. != 0)) |>
#  rownames()
#length(deg)
#
#logFC <- contrast_group_fit$coefficients[deg,] |>
#  as.data.frame() |>
#  tibble::rownames_to_column("GeneID")
#
#logFC_36 <- logFC |>
#  as.data.frame() |>
#  dplyr::select(c("GeneID", dplyr::matches("36")))
#colnames(logFC_36) <- c("GeneID", "1.3", "1.6", "2.3", "3.3", "7.3", "10.3")
#
#logFC_42 <- logFC |>
#  as.data.frame() |>
#  dplyr::select(c("GeneID", dplyr::matches("42")))
#colnames(logFC_42) <- c("GeneID", "1.3", "1.6", "2.3", "3.3", "7.3", "10.3")
#
#write.table(logFC_36, file = file.path(base_path, 'treat-control', "LFC_36°C.tsv"), sep="\t", row.names=F)
#write.table(logFC_42, file = file.path(base_path, 'treat-control', "LFC_42°C.tsv"), sep="\t", row.names=F)

# write out degs at H3 only for clustering


deg_H3 <- limma::decideTests(contrast_group_fit[, -2]) |>
  as.data.frame() |>
  dplyr::filter_all(dplyr::any_vars(. != 0)) |>
  rownames()
length(deg_H3)

logFC_H3 <- contrast_group_fit$coefficients[deg_H3, -c(2, 8)] |>
  as.data.frame() |>
  tibble::rownames_to_column("GeneID")

logFC_H3_36 <- logFC_H3 |>
  as.data.frame() |>
  dplyr::select(c("GeneID", dplyr::matches("36")))
colnames(logFC_H3_36) <- c("GeneID", "1", "2", "3", "7", "10")

logFC_H3_42 <- logFC_H3 |>
  as.data.frame() |>
  dplyr::select(c("GeneID", dplyr::matches("42")))
colnames(logFC_H3_42) <- c("GeneID", "1", "2", "3", "7", "10")

write.table(logFC_H3_36, file = file.path(base_path, 'treat-control', "LFC_H3_36°C.tsv"), sep="\t", row.names=F)
write.table(logFC_H3_42, file = file.path(base_path, 'treat-control', "LFC_H3_42°C.tsv"), sep="\t", row.names=F)


# Compare within each time the differences between treatments
temperature_contrast_string <- function(day_hour) {
  groups <- s2c |>
	dplyr::arrange(temperature) |>
	dplyr::filter(day.hour == day_hour) |>
	dplyr::pull(group) |>
	unique()
  paste0("group",groups[2], ' - ', "group",groups[1])
}
times <- levels(s2c$day.hour)
# remove unpaired time (t0)
paired_times <- times[times != '0.3']
contrast_temperature_each_time <- paste0(unname(sapply(paired_times, temperature_contrast_string)))
names(contrast_temperature_each_time) <- paired_times
contrast_temperature_each_time <- do.call(makeContrasts, c(contrast_temperature_each_time, list(levels=colnames(design))))
temperature_each_time_fit <- limma::treat(limma::contrasts.fit(fit, contrast_temperature_each_time), lfc=lfc)
limma::decideTests(temperature_each_time_fit) |> summary()
# note many more differences at day.hour 1.6 than other timepoints
# caution in the interpretation due to interaction between circadian clock genes and temperature

dir.create(file.path(base_path, '42-36'), showWarnings = FALSE)
temperature_each_time_result <- function(day_hour) {
  result <- limma::topTreat(temperature_each_time_fit, number=Inf, coef=day_hour) |>
	tibble::rownames_to_column("GeneID")
  write.table(result, file = file.path(base_path, '42-36', paste0(day_hour,'.tsv')), sep="\t", row.names = F)
}
lapply(paired_times, temperature_each_time_result)

sink(NULL, type="message")
sink(NULL, type="output")
