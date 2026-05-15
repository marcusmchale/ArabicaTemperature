# Title     : Annotate genes
# Objective : Create tables of annotated genes, e.g. for heterotic genes
# Created by: marcus
# Created on: 19/1/2024
source("configuration.R")

mercator <- read.table(
	file.path('~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt'),
	header=T,
	sep='\t',
	quote="\"",
	stringsAsFactors = F,
) |>
  dplyr::rename(GeneID="IDENTIFIER") |>
  dplyr::mutate(GeneID=toupper(GeneID)) |>
  dplyr::select(-TYPE) |>
  dplyr::mutate(dplyr::across(dplyr::everything(), \(x) gsub(x, pattern="^'", replacement=""))) |>
  dplyr::mutate(dplyr::across(dplyr::everything(), \(x) gsub(x, pattern="'$", replacement=""))) |>
  dplyr::group_by_at(1:3) |>
  dplyr::summarise(DESCRIPTION=paste0(DESCRIPTION, collapse=" , "))

top_level_bins <- as.character(unique(as.integer(mercator$BINCODE)))
top_level_bins <- top_level_bins[!is.na(top_level_bins)]

read_degs <- function(filepath, sig_only=T) {
  degs <- read.table(filepath, header=T, stringsAsFactors=F, sep='\t')
  if (sig_only == T) {
	if ('adj.P.Val' %in% colnames(degs)) {
	  degs <- degs |> dplyr::filter(adj.P.Val <= alpha)
	}
  }
  return(degs)
}

read_bins <- function(filepath) {
  read.table(filepath, header=T, stringsAsFactors=F, sep='\t') |>
	dplyr::filter(as.logical(enriched)) |>
	dplyr::pull(bin_code)
}

bin_genes <- function(bin_code) {
  if (startsWith(bin_code, "LOC")) {
	#if loc code then just return the loc
	bin_code
  } else {
	#if bin code then return list from mercator
	dplyr::filter(mercator, grepl(paste0('^', bin_code, '\\..*|^', bin_code, '$'), BINCODE)) |>
	  dplyr::pull(GeneID) |>
		unique()
  }
}

gene_details <- function(genes, bin_codes=NULL, custom_names="") {
  merc <- mercator
  if (!is.null(bin_codes)) {
	gene_ids <- bin_codes[grepl("^LOC.*", bin_codes)]
	bin_codes <- bin_codes[!grepl("^LOC.*", bin_codes)]
	merc <- dplyr::filter(merc, grepl(
	  paste0(
		paste0("^", bin_codes, "\\..*", collapse="|"),
		"|",
		paste0("^", bin_codes, "$", collapse="|")
	  ), BINCODE) | GeneID %in% gene_ids)
  }
  merc <- dplyr::filter(merc, GeneID %in% genes)
  if (nrow(merc) > 0) {
	max_len <- max(stringr::str_width(mercator$BINCODE))
	merc |>
	  dplyr::arrange(match(GeneID, genes)) |>
	  dplyr::group_by(GeneID) |>
	  dplyr::mutate(
		short_name = ifelse(GeneID %in% names(custom_names), custom_names[GeneID], sub('.*\\.', '', NAME)),
		details = paste(GeneID, paste0(stringr::str_pad(BINCODE, max_len + 1, side="right"), short_name, collapse=" & "))
	  ) |>
	  dplyr::pull(details) |>
	  unique()
  }
}

scale_expression <- function(cpm, samples) {
  # this a z-score when all samples are marked as controls,
  # However when control samples are a subset of the population,
  # we calculate the difference relative to this reference group
  # but we still scale by the population level variance
  	reference_samples <- as.character(row.names(samples[samples$control,]))
  	log2cpm <- log2(cpm + 1)
  	ref_mean <- log2cpm[, reference_samples] |>
	  rowMeans()
	#all_scale <- log2cpm |>
	#  dplyr::rowwise() |>
	#  dplyr::mutate(
	#	#scale=IQR(dplyr::c_across(cols = dplyr::everything())),
	#	#scale=sd(dplyr::c_across(cols = dplyr::everything()))
	#	scale=max(dplyr::c_across(cols = dplyr::everything()))-min(dplyr::c_across(cols = dplyr::everything())),
	#  ) |>
	#  dplyr::pull(scale)
  	scaled_expression <- (log2cpm - ref_mean)  #/all_scale
}

get_scale_breaks <- function(scaled_expression) {
  seq(round(min(scaled_expression), 1),  round(max(scaled_expression), 1) + 0.1, 0.1)
}

get_scale_colors <- function(scale_breaks) {
    colors_down <- colorRampPalette(c("blue", "white"))(length(scale_breaks[scale_breaks <= 0]) -1)
    colors_up <- colorRampPalette(c("white", "red"))(length(scale_breaks[scale_breaks >= 0])-1)
    scale_colors <- c(colors_down, colors_up)
}

write_annotations <- function(genes, filename, logFC=NULL, sort=F) {
  if (is.null(logFC)) {
    annotations <- dplyr::filter(mercator, GeneID %in% genes) |>
	  dplyr::arrange(match(GeneID, genes)) |>
	  dplyr::select(GeneID, BINCODE, NAME, DESCRIPTION)
  } else {
	annotations <- logFC |>
	  dplyr::mutate(GeneID=genes) |>
	  dplyr::left_join(mercator, by='GeneID') |>
	  dplyr::select(GeneID, dplyr::contains("CPM"), dplyr::contains("LogFC"), BINCODE, NAME, DESCRIPTION)
  }
  if (sort){
	annotations <- annotations |>
	  dplyr::arrange(numeric_version(BINCODE))
  }
  write.table(annotations, file=filename, sep='\t', row.names=F)
}

plot_heatmap <- function(
  expression,
  breaks,
  colors,
  samples,
  filepath,
  ann_col=NULL,
  max_genes=300,
  display_numbers=NULL
) {
	if (nrow(expression) <= 1) {
	  return(NA)
	}
  	samples <- samples |>
	  dplyr::select(-control)
	p <- pheatmap::pheatmap(
	  expression,
	  annotation_col = samples,
	  cluster_rows = T,
	  cluster_cols = F,
	  kmeans_k = ifelse(nrow(expression) >=max_genes, 30, NA),
	  #scale="row",
	  scale="none",
	  annotation_colors = ann_col,
	  color = colors,
	  breaks= breaks,
	  cellheight=10,
	  cellwidth=15,
	  fontsize_row=10,
	  fontsize_col=5,
	  fontfamily = "Courier",  # monospace
	  #display_numbers = if (is.null(display_numbers)) FALSE else display_numbers
	  display_numbers = if (nrow(expression) >=max_genes | is.null(display_numbers)) FALSE else display_numbers,
	  number_color = "black",
	  fontsize_number = 5
	)
	try(ggplot2::ggsave(
	  filepath,
	  p,
	  height=max(
		ifelse(nrow(expression) >=max_genes, 10, dim(expression)[1]/4 + 0.65),
		8
	  ),
	  width=(
		dim(expression)[2]/3 +  # number of columns
		max(nchar(rownames(expression)))/10 +  # width of the labels
		max(sapply(samples_23_28, stringr::str_width))/10 # width of legend
	  ),
	  limitsize = F
	))
  return(p$tree_row$order)
}

# Adaptation experiment
base_path_23_28 <- file.path('output', "gene_expression_23_28")
qc_path_23_28 <- file.path(base_path_23_28, 'qc')
outliers_23_28 <- scan(file.path(qc_path_23_28, 'outliers.txt'), what=character())
samples_23_28 <- read.table(file.path("samples", "bio_samples_23_28.csv"), sep=',', header=T) |>
  dplyr::mutate(
	heterozygosity = factor(heterozygosity, levels=c("Pure","Hybrid","Wild")),
	pedigree = factor(pedigree, levels=c("Maternal","F1","Paternal")),
	temperature = factor(temperature, levels=c("23°C", "28°C")),
	family = factor(family, levels=c("A", "B", "C"))
  ) |>
  dplyr::arrange(family, heterozygosity) |>
  dplyr::mutate(
	cultivar = factor(variety, levels=unique(variety))
  )|>
  dplyr::arrange(variety, temperature) |>
  #also removing sample 56 as not analysed due to record that it was found at the wrong temperature.
  dplyr::filter(!sample %in% c('56', outliers_23_28))
row.names(samples_23_28) <- samples_23_28$sample
cpm_23_28 <- read.table(
  file.path(base_path_23_28, 'cpm.tsv'),
  header=T,
  sep='\t',
  stringsAsFactors = F,
  row.names=1,
  check.names = F
)
dir.create(file.path(base_path_23_28, 'heatmaps'))
samples_temperature <- samples_23_28 |>
	  dplyr::select(sample, temperature, heterozygosity, family,  cultivar) |>
      #dplyr::mutate(control = temperature == "23°C") |>
      dplyr::mutate(control = TRUE) |>
	  dplyr::arrange(temperature, cultivar) |>
	  tibble::column_to_rownames('sample')
samples_domestication <- samples_23_28 |>
	dplyr::select(sample, heterozygosity, family, temperature, cultivar) |>
    #dplyr::mutate(control = heterozygosity == "Hybrid") |>
    #dplyr::mutate(control = heterozygosity == "Wild") |>
    dplyr::mutate(control = TRUE) |>
	dplyr::arrange(heterozygosity, family, temperature) |>
	tibble::column_to_rownames('sample')

# each var
degs_each_var <- lapply(levels(samples_23_28$cultivar), function(x) read_degs(file.path(base_path_23_28, "temperature", paste0(x, '_28-23.tsv')))) |>
  setNames(levels(samples_23_28$cultivar)) |>
  dplyr::bind_rows(.id='group') |>
  dplyr::select(GeneID, logFC, group) |>
  dplyr::mutate(group = paste0("LogFC ", group)) |>
  tidyr::pivot_wider(names_from=group, values_from=logFC)

# Heat wave experiment
base_path_25_36_42 <- file.path('output', "gene_expression_25_36_42")
qc_path_25_36_42 <- file.path(base_path_25_36_42, 'qc')
outliers_25_36_42 <- scan(file.path(qc_path_25_36_42, 'outliers.txt'), what=character())
samples_25_36_42 <- read.table(file.path("samples", "bio_samples_25_36_42.csv"), sep=',', header=T) |>
  dplyr::mutate(
	day = factor(day, levels=c(0,1,2,3,7,10)),
	hour = factor(hour, levels=c(3,6)),
	temperature = factor(temperature, levels=c("25°C", "36°C", "42°C"))
  ) |>
  dplyr::arrange(temperature, day, hour) |>
  dplyr::filter(!sample %in% outliers_25_36_42) |>
  dplyr::mutate(control = day == 0)
row.names(samples_25_36_42) <- samples_25_36_42$sample
cpm_25_36_42 <- read.table(
  file.path(base_path_25_36_42, 'cpm.tsv'),
  header=T,
  sep='\t',
  stringsAsFactors = F,
  row.names=1,
  check.names = F
)
dir.create(file.path(base_path_25_36_42, 'heatmaps'))
samples_heat_wave <- samples_25_36_42 |>
  dplyr::select(sample, temperature, day, hour, control) |>
  dplyr::arrange(temperature, day, hour) |>
  tibble::column_to_rownames('sample')


adaptation_colours <- list(
	  cultivar = setNames(RColorBrewer::brewer.pal(9, "Set1"), levels(samples_domestication$cultivar)),
	  temperature = setNames(colours_23_28, levels(samples_domestication$temperature)),
	  family = setNames(RColorBrewer::brewer.pal(3, "Set2"), levels(samples_domestication$family)),
	  heterozygosity = setNames(RColorBrewer::brewer.pal(n = 3, name = "RdBu"), levels(samples_domestication$heterozygosity))
	)

heat_wave_colours <- list(
	  day = setNames(RColorBrewer::brewer.pal(6, "Reds"), c(0,1,2,3,7,10)),
	  hour = c('3'="white", '6'="black"),
	  temperature = setNames(colours_25_36_42, levels(samples_heat_wave$temperature))
	)


# get the list of genes that are different from the control in the same direction
# - at all timepoints?
# - at some minimum number of timepoints?

# Take the list of DEGs at D10_36 and filter by the DEGs from d1 42-36
#deg_d10_36 <- read_degs(file.path(base_path_25_36_42, "treat-control", "10.3.36.tsv"))
#nrow(deg_d10_36)  #256

# check if any of these genes show a difference in the direction relative to control at any timepoint
#deg_10_36_up <- deg_d10_36 |> dplyr::filter(logFC >0)
#deg_10_36_down <- deg_d10_36 |> dplyr::filter(logFC <0)


groups <- unique(samples_25_36_42$group)
treatment_groups <- groups[groups != "0.3.25"]
treatment_groups_ZT3 <- treatment_groups[!treatment_groups %in% c("1.6.36", "1.6.42")]
get_dir <- function(group, direction) {
  if (direction == "up") {
   read_degs(file.path(base_path_25_36_42, "treat-control", paste0(group, '.tsv'))) |>
	 dplyr::filter(logFC >0)
  } else {
	read_degs(file.path(base_path_25_36_42, "treat-control", paste0(group, '.tsv'))) |>
	 dplyr::filter(logFC <0)
  }
}
#up_each_group <- lapply(treatment_groups_ZT3, function(x) get_dir(x, 'up')$GeneID)
#down_each_group <- lapply(treatment_groups_ZT3, function(x) get_dir(x, 'down')$GeneID)
#lapply(up_each_group, function(x) intersect(deg_10_36_down$GeneID, x))  # "LOC113714760" in 1.6.42
#lapply(down_each_group, function(x) intersect(deg_10_36_up$GeneID, x))  #

# Prepare DEG file with logFC for these genes at all treatment*time
degs_heatwave <- lapply(treatment_groups, function(x) read_degs(file.path(base_path_25_36_42, "treat-control", paste0(x, '.tsv')))) |>
  setNames(treatment_groups) |>
  dplyr::bind_rows(.id='group') |>
  dplyr::select(GeneID, logFC, group) |>
  dplyr::mutate(group = paste0("LogFC ", group)) |>
  tidyr::pivot_wider(names_from=group, values_from=logFC)

degs_heatwave_by_sample <- degs_heatwave |>
  tidyr::pivot_longer(-GeneID, names_to = 'group', values_to='LFC') |>
  dplyr::mutate(group = substr(group, 7, length(group))) |>
  tidyr::separate_wider_delim(group, '.', names=c("day", "hour", "temperature")) |>
  dplyr::mutate(temperature = paste0(temperature, "°C")) |>
  dplyr::full_join(tibble::rownames_to_column(samples_heat_wave, "sample"), by=c("temperature", "day", "hour"), relationship =
  "many-to-many") |>
  dplyr::select(-day, -hour, -temperature, -control) |>
  tidyr::pivot_wider(values_from=LFC, names_from=sample) |>
  dplyr::filter(!is.na(GeneID)) |>
  tibble::column_to_rownames("GeneID")

degs_heatwave_ZT3 <- lapply(treatment_groups_ZT3, function(x) read_degs(file.path(base_path_25_36_42, "treat-control", paste0(x, '.tsv')))) |>
  setNames(treatment_groups_ZT3) |>
  dplyr::bind_rows(.id='group') |>
  dplyr::select(GeneID, logFC, group) |>
  dplyr::mutate(group = paste0("LogFC ", group)) |>
  tidyr::pivot_wider(names_from=group, values_from=logFC)

#
#d10_36_degs_logFC <- degs_heatwave |>
#  dplyr::filter(GeneID %in% deg_d10_36$GeneID)
#
#diff_rel_control <- readLines(file.path(base_path_25_36_42, "treat-control", 'diff_rel_control.txt'))
#degs_diff_rel_control <- degs_heatwave |>
#  dplyr::filter(GeneID %in% diff_rel_control)
#
timepoints <- c("1.3", "1.6", "2.3", "3.3", "7.3", "10.3")
#treatment_degs <- lapply(timepoints, function(x) read_degs(file.path(base_path_25_36_42, "42-36", paste0(x, '.tsv')))$GeneID)
#n_core <- lapply(treatment_degs, function(x) length(intersect(deg_d10_36$GeneID, x)))
#names(n_core) <- timepoints
#n_core
#
#treatment_degs <- Reduce(union, treatment_degs)
#
#
#core_variable_genes <- intersect(deg_d10_36$GeneID, treatment_degs)
#length(core_variable_genes)  # 109 genes
#
#treatment_degs_logFC <- lapply(timepoints, function(x) read_degs(file.path(base_path_25_36_42, "42-36", paste0(x, '.tsv')))) |>
#  setNames(timepoints) |>
#  dplyr::bind_rows(.id='timepoint') |>
#  dplyr::select(GeneID, logFC, timepoint) |>
#  dplyr::mutate(timepoint = paste0("LogFC ", timepoint)) |>
#  tidyr::pivot_wider(names_from=timepoint, values_from=logFC)
#
#core_treatment_degs_logFC <- treatment_degs_logFC |>
#  dplyr::filter(GeneID %in% core_variable_genes)
#
#samples_heat_wave_core_variable <- samples_heat_wave
#  #dplyr::mutate(control = ifelse(day==1 & temperature == '36°C' & hour == 3, T, F))
#  #dplyr::mutate(control = ifelse(temperature == '25°C', T, F))
#
#annotated_genes <- unique(dplyr::filter(mercator, !startsWith(BINCODE, '35'))$GeneID)
#annotated_23_28 <- read_degs(file.path(base_path_23_28, "temperature", "main_effect_All_28-23.tsv")) |>
#  dplyr::filter(GeneID %in% annotated_genes)
#
degs_compare_heatwave <- lapply(timepoints, function(x) read_degs(file.path(base_path_25_36_42, "42-36", paste0(x, '.tsv')))) |>
  setNames(timepoints) |>
  dplyr::bind_rows(.id='group') |>
  dplyr::select(GeneID, logFC, group) |>
  dplyr::mutate(group = paste0("LogFC ", group)) |>
  tidyr::pivot_wider(names_from=group, values_from=logFC)

result_groups <- list(
#  temperature_each_var_23_28 = list(
#	samples = samples_temperature,
#	cpm = cpm_23_28,
#	degs = degs_each_var,
#	bins = top_level_bins,
#	out = file.path(base_path_23_28, 'heatmaps', 'temperature_23_28_each_var'),
#	annotation_colours = adaptation_colours
#  ),
  temperature_23_28 = list(
	samples = samples_temperature,
	cpm = cpm_23_28,
	degs = read_degs(file.path(base_path_23_28, "temperature", "main_effect_All_28-23.tsv")),
	degs_by_sample = NULL,
	bins = read_bins(file.path(base_path_23_28, "temperature", "main_effect_All_28-23_bins.tsv")),
	out = file.path(base_path_23_28, 'heatmaps', 'temperature_23_28'),
	annotation_colours = adaptation_colours
  ),
# domestication = list(
#	samples = samples_domestication,
#	cpm = cpm_23_28,
#	degs = read_degs(file.path(base_path_23_28, "domestication", "Pure - Wild.tsv")),
#	degs_by_sample = degs_domestication_by_sample,
#	# Including copper transporters manually as close to the threshold for significance and relevant to domestication
#	bins = c(read_bins(file.path(base_path_23_28, "domestication", "Pure - Wild_bins.tsv")), "25.5.2.2", "10.3.2.6"),
#	out = file.path(base_path_23_28, 'heatmaps', 'domestication'),
#	annotation_colours = adaptation_colours
# ),
  heat_wave = list(
	samples = samples_heat_wave,
	cpm = cpm_25_36_42,
	degs =  degs_heatwave_ZT3,
	degs_by_sample = degs_heatwave_by_sample,
	bins = top_level_bins,
	out = file.path(base_path_25_36_42, 'heatmaps', 'heat_wave'),
	annotation_colours = heat_wave_colours
  )
#  heat_wave_36_d10 = list(
#	samples = samples_heat_wave,
#	cpm = cpm_25_36_42,
#	degs =  d10_36_degs_logFC,
#	bins = read_bins(file.path(base_path_25_36_42, "treat-control", "10.3.36_bins.tsv")),
#	out = file.path(base_path_25_36_42, 'heatmaps', '36_d10'),
#	annotation_colours = heat_wave_colours
#  ),
#  core_variable = list(
#	samples = samples_heat_wave_core_variable,
#	cpm = cpm_25_36_42,
#	degs = core_treatment_degs_logFC,
#	bins = top_level_bins,
#	out = file.path(base_path_25_36_42, 'heatmaps', 'core_variable'),
#	annotation_colours = heat_wave_colours
#  ),
#  compare_heatwaves = list(
#	samples = samples_heat_wave,
#	cpm = cpm_25_36_42,
#	degs = degs_compare_heatwave,
#	bins = top_level_bins,
#	out = file.path(base_path_25_36_42, 'heatmaps', 'compare_heatwaves'),
#	annotation_colours = heat_wave_colours
#  ),
#  diff_rel_control = list(
#	samples = samples_heat_wave,
#	cpm = cpm_25_36_42,
#	degs = degs_diff_rel_control,
#	bins = top_level_bins,
#	out = file.path(base_path_25_36_42, 'heatmaps', 'dif_rel_control'),
#	annotation_colours = heat_wave_colours
#  )
)

all_temperature_degs <- unique(
  c(
	read_degs(file.path(base_path_23_28, "temperature", "main_effect_All_28-23.tsv"))$GeneID,
	degs_heatwave_ZT3$GeneID,
	degs_compare_heatwave$GeneID
  )
)

logFC_all_sig <-  read_degs(file.path(base_path_23_28, "temperature", "main_effect_All_28-23.tsv")) |>
  dplyr::select(GeneID, logFC) |>
  dplyr::rename(
	"LogFC 28" = logFC
  ) |>
  dplyr::full_join(degs_heatwave_ZT3, by='GeneID') |>
  dplyr::full_join(degs_compare_heatwave, by='GeneID')
# get average expression at 23 and at 25 for reference
sample_id_23 <- samples_23_28 |>
  dplyr::filter(temperature == "23°C") |>
  dplyr::pull(sample) |>
  unique()
cpm_23 <- cpm_23_28 |>
  dplyr::select(dplyr::any_of(sample_id_23)) |>
  rowMeans(na.rm=T)
sample_id_25 <- samples_25_36_42 |>
  dplyr::filter(temperature == "25°C") |>
  dplyr::pull(sample) |>
  unique()
cpm_25 <- cpm_25_36_42 |>
  dplyr::select(dplyr::any_of(sample_id_25)) |>
  rowMeans(na.rm=T)
logFC_all_sig <- logFC_all_sig |>
  dplyr::left_join(data.frame(cpm_23, "GeneID"=names(cpm_23)), by="GeneID") |>
  dplyr::left_join(data.frame(cpm_25, "GeneID"=names(cpm_25)), by="GeneID") |>
  dplyr::rename("CPM 23" = "cpm_23", "CPM 25" = "cpm_25")
logFC_all_sig <- logFC_all_sig |>
  dplyr::select(c(1, ncol(logFC_all_sig)-1, 2, ncol(logFC_all_sig), 3: ncol(logFC_all_sig) -2))

# write a single file with all DEGs
write_annotations(
	  all_temperature_degs,
	  filename=file.path('output', 'all_deg_annotation.tsv'),
	  logFC = logFC_all_sig,
	  sort=T
	)

for (i in seq_along(result_groups)) {
  group_name <- names(result_groups)[i]
  bins <- result_groups[[i]]$bins
  dir <- result_groups[[i]]$out
  dir.create(dir, showWarnings = F)
  # So we can share legend across bins within a dataset,
  # we compute the breaks and colors across all DEGs for that dataset
  cpm <- result_groups[[i]]$cpm
  scaled_expression <- scale_expression(result_groups[[i]]$cpm[result_groups[[i]]$degs$GeneID,], result_groups[[i]]$samples)
  scale_breaks <- get_scale_breaks(scaled_expression)
  scale_colors <- get_scale_colors(scale_breaks)
  # arrange columns
  scaled_expression <- scaled_expression[,row.names(result_groups[[i]]$samples)]
  all_order <- plot_heatmap(
	scaled_expression,
	scale_breaks,
	scale_colors,
	result_groups[[i]]$samples,
	file.path(dir, 'all_deg.png'),
	ann_col = result_groups[[i]]$annotation_colours
  )
  logFC <- dplyr::filter(result_groups[[i]]$degs, GeneID %in% row.names(scaled_expression)) |>
	dplyr::arrange(match(GeneID, row.names(scaled_expression))) |>
	dplyr::select(dplyr::contains("logFC"))
  if (length(all_order < nrow(scaled_expression))) {
	# this means the heatmap is clustered, so don't try to order in the same way
	write_annotations(
	  row.names(scaled_expression),
	  filename=file.path(dir, 'all_deg_annotation.tsv'),
	  logFC = logFC,
	  sort=T
	)
  } else {
	write_annotations(
	  row.names(scaled_expression)[all_order],
	  filename=file.path(dir, 'all_deg_annotation.tsv'),
	  logFC = logFC[all_order,, drop=F],
	  sort=F
	)
  }
  # add all top-level bins to DEGs
  #bins <- c(bins, top_level_bins)

#  for (bin in bins) {
#	bin_expression <- scaled_expression[intersect(bin_genes(bin), row.names(scaled_expression)), ]
#	if (nrow(bin_expression) > 0) {
#	  bin_scale_breaks <- get_scale_breaks(bin_expression)
#	  bin_scale_colors <- get_scale_colors(bin_scale_breaks)
#	  select_cpm <- result_groups[[i]]$cpm[row.names(bin_expression), colnames(bin_expression)]
#	  row.names(bin_expression) <- gene_details(row.names(bin_expression), bin_codes = bin)
#	  order <- plot_heatmap(
#		bin_expression,
#		bin_scale_breaks,
#		bin_scale_colors,
#		result_groups[[i]]$samples,
#		file.path(dir, paste0(bin, '.png')),
#		ann_col = result_groups[[i]]$annotation_colours,
#		display_numbers = round(select_cpm, digits=0)
#	  )
#	}
#  }
  custom_gene_lists <- list(
	glycolysis = "2.1",
	calvin_cycle = "1.2",
	rubisco_assembly = "1.2.1.2",
	carbohydrate_metabolism = "3",
	cytochrome_c = "2.4.4",
	antioxidant_enzymes = c(
	  "10.2.2",  # SOD
	  "10.2.1",  # CAT
	  "10.4.1.1", # APX
	  "10.4.2", # GPX
	  "LOC113702662", # CCS1
	  "LOC113696324", # Catalase from EC 1.11
	  "LOC113696329" #  Catalase from EC 1.11
	),
	upr = c("18.4.13", "19.1.1.2"),
	pcd = c(
	  "27.2",
	  "19.1.5.5",
	  "LOC113730179",
	  "LOC113725152",
	  "LOC113733258",
	  "LOC113728149",
	  "LOC113736880",
	  "LOC113735047",
	  "LOC113735049"
	)

  )
  custom_names <- c(
	"LOC113702662" = "CCS1",
	"LOC113696324" = "CAT-like",
	"LOC113696329" = "CAT-like",
	"LOC113708595" = "APX",
	"LOC113728228" = "APX2",
	"LOC113726253" = "APX3-like",
	"LOC113731144" = "APX3-like",
	"LOC113695676" = "APX",
	"LOC113715210" = "TL29",
	"LOC113712193" = "TL29",
	"LOC113712779" = "APX6",
	"LOC113706316" = "APX6",
	"LOC113705214" = "GPX8",
	"LOC113705212" = "GPX",
	"LOC113703554" = "GPX",
	"LOC113742660" = "GPX2",
	#"LOC113696297" = "GPX (HUA2-like 3-like)",
	"LOC113696297" = "GPX",
	"LOC113740160" = "GPX2",
	"LOC113733853" = "GPX5",
	"LOC113703607" = "GPX8",
	"LOC113711755" = "FSD3",
	"LOC113725233" = "FSD",
	"LOC113732717" = "CSD2-like",
	"LOC113727514" = "CSD2-like",
	"LOC113692557" = "CSD2-like",
	"LOC113698290" = "CAT1",
	"LOC113701308" = "CAT1-like",
	"LOC113711792" = "CAT3-like",
	"LOC113699091" = "IRE1a-like",
	"LOC113701877" = "IRE1a-like",
	"LOC113701858" = "IRE1a-like",
	"LOC113712440" = "IRE1b-like",
	"LOC113714326" = "BAG2-like",
	"LOC113703784" = "BAG1-like",
	"LOC113711424" = "BAG4-like",
	"LOC113712245" = "BAG3-like",
	"LOC113710407" = "BAG2-like",
	"LOC113710048" = "BAG3-like",
	"LOC113707789" = "BAG3-like",
	"LOC113697322" = "BAG4",
	"LOC113730179" = "BAG7-like",
	"LOC113725152" = "BAG7-like",
	"LOC113733258" = "BAG6-like",
	"LOC113728149" = "BAG6-like",
	"LOC113736880" = "BAGP1-like",
	"LOC113735047" = "BAGP1-like",
	"LOC113735049" = "BAGP1-like"
  )
  for (j in seq_along(custom_gene_lists)) {
	name <- names(custom_gene_lists)[[j]]
	genes <- unlist(sapply(custom_gene_lists[[j]], bin_genes))
	bin_expression <- scaled_expression[intersect(genes, row.names(scaled_expression)), ]
	if (nrow(bin_expression) ==0) {next}
	bin_scale_breaks <- get_scale_breaks(bin_expression)
  	bin_scale_colors <- get_scale_colors(bin_scale_breaks)
	select_cpm <- result_groups[[i]]$cpm[row.names(bin_expression),colnames(bin_expression)]
	display_numbers <- custom_round(select_cpm) |>
	  dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
	if (!is.null(result_groups[[i]]$degs_by_sample)) {
		display_bool <- !is.na(result_groups[[i]]$degs_by_sample[row.names(display_numbers), colnames(display_numbers)])
		control_samples <- row.names(result_groups[[i]]$samples[result_groups[[i]]$samples$control,])
		display_bool[,control_samples] <- T
		display_numbers[!display_bool] <- ""
	}
	row.names(bin_expression) <- gene_details(row.names(bin_expression), bin_codes=custom_gene_lists[[j]], custom_names)
	order <- plot_heatmap(
	  bin_expression,
	  bin_scale_breaks,
	  bin_scale_colors,
	  result_groups[[i]]$samples,
	  file.path(dir, paste0(name, '.png')),
	  ann_col = result_groups[[i]]$annotation_colours,
	  display_numbers = display_numbers
	)
  }
}
