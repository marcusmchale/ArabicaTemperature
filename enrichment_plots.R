# Title     : Analysis of heat wave data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 27/11/2024

library(Transcriptomics)

# Load the data
pathing <- Pathing$
  new('output', extra_path="")

read_bins <- function(path) {
  read.table(
  	path,
  	sep="\t",
  	header=T,
  	stringsAsFactors = F
  )
}

enrichment_results <- list(
  "Domestication" = read_bins(file.path(pathing$base_path, "gene_expression_23_28", "heterozygosity", "Pure - Wild_bins.tsv")),
  "28°C" = read_bins(file.path(pathing$base_path, "gene_expression_23_28", "temperature", "additive_bins.tsv")),
  "36°C Day 1" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "1.3.36_bins.tsv")),
  "36°C Day 2" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "2.3.36_bins.tsv")),
  "36°C Day 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "3.3.36_bins.tsv")),
  "36°C Day 7" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "7.3.36_bins.tsv")),
  "36°C Day 10" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "10.3.36_bins.tsv")),
  "42°C Day 1" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "1.3.42_bins.tsv")),
  "42°C Day 2" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "2.3.42_bins.tsv")),
  "42°C Day 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "3.3.42_bins.tsv")),
  "42°C Day 7" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "7.3.42_bins.tsv")),
  "42°C Day 10" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "group", "10.3.42_bins.tsv")),
  "42°C - 36°C Day 1 ZT 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "temperature_each_time", "1.3_bins.tsv")),
  "42°C - 36°C Day 1 ZT 6" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "temperature_each_time", "1.6_bins.tsv")),
  "42°C - 36°C Day 2 ZT 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "temperature_each_time", "2.3_bins.tsv")),
  "42°C - 36°C Day 3 ZT 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "temperature_each_time", "3.3_bins.tsv")),
  "42°C - 36°C Day 7 ZT 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "temperature_each_time", "7.3_bins.tsv")),
  "42°C - 36°C Day 10 ZT 3" = read_bins(file.path(pathing$base_path, "gene_expression_25_36_42", "temperature_each_time", "10.3_bins.tsv"))
) |>
  dplyr::bind_rows(.id = "effect")

enrichment_results <- enrichment_results |>
  dplyr::mutate(
	Temperature = stringr::str_extract(effect,"^[0-9]{1,2}"),
	Day = stringr::str_extract(effect,"(?<=Day\ )[0-9]{1,2}"),
	Day = ifelse(is.na(Day), "", Day)
  )

plot_groups <- list(
  "Domestication" = "Domestication",
  "High Temperature" = c(
	"28°C",
	"36°C Day 1", "36°C Day 2", "36°C Day 3", "36°C Day 7", "36°C Day 10",
	"42°C Day 1", "42°C Day 2", "42°C Day 3", "42°C Day 7", "42°C Day 10"
  ),
  "28°C" = "28°C",
  "36°C" = c("36°C Day 1", "36°C Day 2", "36°C Day 3", "36°C Day 7", "36°C Day 10"),
  "42°C" = c("42°C Day 1", "42°C Day 2", "42°C Day 3", "42°C Day 7", "42°C Day 10"),
  "42°C - 36°C" = c(
	"42°C - 36°C Day 1 ZT 3",
	"42°C - 36°C Day 1 ZT 6",
	"42°C - 36°C Day 2 ZT 3",
	"42°C - 36°C Day 3 ZT 3",
	"42°C - 36°C Day 7 ZT 3",
	"42°C - 36°C Day 10 ZT 3"
  )
)

for (n in seq_along(plot_groups)) {
  effect_names <- plot_groups[[n]]
  group_name <- names(plot_groups)[n]
  enrichment <- enrichment_results |>
	dplyr::filter(effect %in% effect_names) |>
	tidyr::pivot_longer(c(up, down), names_to = "direction", values_to = "count") |>
	dplyr::mutate(
	  proportion = count/detected,
	  proportion = dplyr::if_else(direction == "up", proportion, proportion * -1),
	  bias_direction = factor(bias_direction, levels= c("Up", "None", "Down")),
	  enriched = as.logical(enriched),
	  effect = factor(effect, levels=effect_names),
	  effect_fill = factor(ifelse(enriched, levels(effect)[effect], NA), levels = levels(effect)),
	  bin_code = factor(bin_code, levels=unique(bin_code[order(numeric_version(bin_code))]))
	) |>
	dplyr::arrange(bin_code) |>
	dplyr::group_by(bin_code) |>
  	dplyr::ungroup()

  bins_of_interest <- enrichment |>
	dplyr::filter(enriched)  |>
	dplyr::pull(bin_code) |>
	unique()

  enrichment <- enrichment |>
	dplyr::filter(bin_code %in% bins_of_interest)

  labels <- enrichment |>
	dplyr::select(c(bin_code, bin_name, detected)) |>
	dplyr::distinct() |>
	tidyr::separate(bin_name, sep="\\.",into= c("primary_bin","secondary_bin","tertiary_bin"), remove=F) |>
	dplyr::arrange(detected) |>
	dplyr::group_by(bin_code) |>
	dplyr::reframe(
	  label = paste0(sub("^.+\\.","",bin_name), " (n=", paste0(detected, collapse= '-'), ") ", as.character(bin_code)),
	  primary_bin,secondary_bin, tertiary_bin
	) |>
	unique() |>
	dplyr::arrange(numeric_version(bin_code))

  enrichment <- dplyr::left_join(enrichment, labels, by="bin_code") |>
	dplyr::mutate(label = factor(label, levels=unique(label)))

  plot_bins <- function(d, directory, filename) {
	if (nrow(d) == 0) {
	  return(NULL)
	}
	directory <- fs::path_sanitize(directory)
	filename <- fs::path_sanitize(filename)

	#https://colorbrewer2.org/#type=qualitative&scheme=Paired&n=12
	#custom_colours <- c('#a6cee3','#1f78b4','#b2df8a','#33a02c','#fb9a99','#e31a1c','#fdbf6f','#ff7f00','#cab2d6','#6a3d9a','#ffff99','#b15928')
	#custom_colours <- c("#1f78b4","#fdbf6f","#ff7f00", "#e31a1c","#fb9a99","#6a3d9a" ,"#cab2d6","#74add1","#abd9e9")
	low_temp<-colorRampPalette(c("blue","white"))
	high_temp<-colorRampPalette(c("red","white"))
	custom_colours <- low_temp(6)
	if (group_name == "High Temperature") {
	  custom_colours <- c("green", low_temp(6)[1:5], high_temp(6)[1:5])
	  p <- ggplot2::ggplot(d, ggplot2::aes(
		y = forcats::fct_rev(label),
		x = proportion,
		colour = effect,
		fill = effect_fill,
		shape = Temperature,
		label = paste0(
		  ifelse(
			bias_direction == "Down" & direction == "down",
			paste0(intToUtf8(9664)),
			""
		  ),
		  Day,
		  ifelse(
			bias_direction == "Up" & direction == "up",
			paste0(intToUtf8(9654)),
			""
		  )
		),
		group = interaction(effect, direction, bin_code)
	)) +
		ggplot2:: geom_point(
		  stat='identity',
		  size = 3,
		  position=ggstance::position_dodgev(height=-0.5)
		) +
		ggplot2::geom_text(
		size=2,
		color='black'
	  )
	} else {
	  p <- ggplot2::ggplot(d, ggplot2::aes(
		  y = forcats::fct_rev(label),
		  x = proportion,
		  colour = effect,
		  fill = effect_fill,
		  #shape = bias_direction,
		  group = interaction(effect, direction, bin_code)
	  )) +
		ggplot2:: geom_point(
		  stat='identity',
		  size = 3,
		  position=ggstance::position_dodgev(height=-0.5)
		)
	}
	p <- p +
	  ggplot2::geom_vline(xintercept=0, colour="blue", alpha = 0.5, linetype="dashed") +
	  ggplot2::scale_shape_manual(values = c(21,22,23), drop=F) +
	  ggplot2::scale_fill_manual(
		  na.value = "transparent",
		  guide = "none",
		  values = custom_colours,
		  drop=F
		) +
	  ggplot2::scale_color_manual(
		  values = custom_colours,
		  labels = sapply(levels(d$effect), function(x) {
			paste0(
			  x,
			  " (+",
			  dplyr::filter(enrichment_results, bin_code == "0" & effect == x)$up,
			  ", -",
			  dplyr::filter(enrichment_results, bin_code == "0" & effect == x)$down,
			  ")")
		  }),
		  drop=F
		) +
		ggplot2::scale_x_continuous(
			name="DEG frequency",
			position="top",
			breaks=round(seq(max(round(min(d$proportion), digits=1)-0.1,-1),min(round(max(d$proportion), digits=1)+0.1,1), by=0.1), digits=1),
			labels=round(seq(max(round(min(d$proportion), digits=1)-0.1,-1),min(round(max(d$proportion), digits=1)+0.1,1), by=0.1), digits=1)
		) +
		ggplot2::ylab(ggplot2::element_blank()) +
		ggplot2::theme(
			text = ggplot2::element_text(size=15),
			axis.title.x = ggplot2::element_text(hjust=0.5),
			axis.text.x = ggplot2::element_text(angle=90, vjust=1),
			plot.subtitle = ggplot2::element_text(hjust=6, vjust=-52),
			plot.title = ggplot2::element_text(hjust=0.5),
			axis.title.y = ggplot2::element_text(margin = ggplot2::margin(t = 30, r = 30, b = 30, l = 30)),
			legend.position = "top",
			legend.direction= "vertical",
			legend.justification = "left"
		)

	p_build <- ggplot2::ggplot_build(p)  # build to get dodge positions
	mapped_positions <- p_build$data[[2]] |>
	  dplyr::left_join(p_build$data[[1]][, c('PANEL','group', 'x', 'y')], by=c("PANEL", "group"))
	p_build$data[[2]]$y <- mapped_positions$y.y
	height <- ((dim(d)[1]/length(effect_names))*0.15)+length(unique(d$effect)) * 0.3 + 2
	dir.create(file.path(pathing$base_path,"enrichment_plots", directory), showWarnings = FALSE, recursive = T)
	ggplot2::ggsave(
		file=file.path(
		  pathing$base_path,
		  "enrichment_plots",
		  directory,
		  paste0(filename,".png")
		),
		plot=ggplot2::ggplot_gtable(p_build),
		width=10 + max(nchar(as.vector(d$label))) * 0.025,
		height = height,
		limitsize=F
	  )
  }

  # just enriched top-level bins
  top_level_enriched <- dplyr::filter(enrichment, !grepl(".",bin_code, fixed=T)) %>%
	droplevels(except=c("bias_direction", "effect_fill"))
  plot_bins(top_level_enriched, group_name, "_top_level_bins")

  second_level_enriched <- dplyr::filter(enrichment, !lengths(regmatches(bin_code, gregexpr("\\.", bin_code))) > 1) %>%
  	droplevels(except=c("bias_direction", "effect_fill"))
   plot_bins(second_level_enriched, group_name, "_second_level_bins")


#  primary_bins_to_plot_enrichment <- c("Photosynthesis", "Lipid metabolism")
#  for (b in primary_bins_to_plot_enrichment) {
#	print(b)
#	d <- droplevels(enrichment[enrichment$primary_bin==b,], except=c("bias", "contrast_fill")) %>%
#		dplyr::mutate(contrast_fill = factor(contrast_fill, levels= levels(contrast))) %>%
#	  dplyr::filter(!is.na(contrast))
#	plot_bins(d, group_name, b)
#  }
  secondary_bins_to_plot_enrichment <- c("sorbitol metabolism")
  for (b in secondary_bins_to_plot_enrichment) {
	print(b)
	d <- droplevels(enrichment[enrichment$secondary_bin==b,], except=c("bias", "contrast_fill")) %>%
		dplyr::mutate(contrast_fill = factor(contrast_fill, levels= levels(contrast))) %>%
	  dplyr::filter(!is.na(contrast))

	plot_bins(d, group_name, b)

  }
#  other_bin_codes <- c("COPT" = "25.5.2.2")
#
#  for (b in names(other_bin_codes)) {
#	  print(b)
#	  d <- droplevels(enrichment[enrichment$bin_code==other_bin_codes[b],], except=c("bias", "contrast_fill")) %>%
#		  dplyr::mutate(contrast_fill = factor(contrast_fill, levels= levels(contrast))) %>%
#		dplyr::filter(!is.na(contrast))
#
#	  plot_bins(d, group_name, b)
#  }

  d_all <- enrichment %>%
		dplyr::mutate(contrast_fill = factor(contrast_fill, levels= levels(contrast))) %>%
		dplyr::filter(!is.na(contrast))
  plot_bins(d_all, group_name, "_all")

}