# Title     : Analysis of heat wave data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 27/11/2024
source("configuration.R")
base_path <- file.path("output")

read_bins <- function(path) {
  read.table(
  	path,
  	sep="\t",
  	header=T,
  	stringsAsFactors = F
  )
}

enrichment_results <- list(
  "Pure - Wild" = read_bins(file.path(base_path, "gene_expression_23_28", "domestication", "Pure - Wild_bins.tsv")),
  "Pure - Wild 23°C" = read_bins(file.path(base_path, "gene_expression_23_28", "domestication", "Pure_23 - Wild_23_bins.tsv")),
  "Pure - Wild 28°C" = read_bins(file.path(base_path, "gene_expression_23_28", "domestication", "Pure_28 - Wild_28_bins.tsv")),
  "28°C - 23°C" = read_bins(file.path(base_path, "gene_expression_23_28", "temperature", "main_effect_All_28-23_bins.tsv")),
  #"Pure 28°C - 23°C" = read_bins(file.path(base_path, "gene_expression_23_28", "temperature", "main_effect_Pure_28-23_bins.tsv")),
  #"Hybrid 28°C - 23°C" = read_bins(file.path(base_path, "gene_expression_23_28", "temperature", "main_effect_Hybrid_28-23_bins.tsv")),
  #"Wild 28°C - 23°C" = read_bins(file.path(base_path, "gene_expression_23_28", "temperature", "main_effect_Wild_28-23_bins.tsv")),
  "36°C - 25°C, Day 1" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "1.3.36_bins.tsv")),
  "36°C - 25°C, Day 2" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "2.3.36_bins.tsv")),
  "36°C - 25°C, Day 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "3.3.36_bins.tsv")),
  "36°C - 25°C, Day 7" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "7.3.36_bins.tsv")),
  "36°C - 25°C, Day 10" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "10.3.36_bins.tsv")),
  "42°C - 25°C, Day 1" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "1.3.42_bins.tsv")),
  "42°C - 25°C, Day 2" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "2.3.42_bins.tsv")),
  "42°C - 25°C, Day 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "3.3.42_bins.tsv")),
  "42°C - 25°C, Day 7" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "7.3.42_bins.tsv")),
  "42°C - 25°C, Day 10" = read_bins(file.path(base_path, "gene_expression_25_36_42", "treat-control", "10.3.42_bins.tsv")),
  "42°C - 36°C, Day 1 ZT 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "42-36", "1.3_bins.tsv")),
  "42°C - 36°C, Day 1 ZT 6" = read_bins(file.path(base_path, "gene_expression_25_36_42", "42-36", "1.6_bins.tsv")),
  "42°C - 36°C, Day 2 ZT 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "42-36", "2.3_bins.tsv")),
  "42°C - 36°C, Day 3 ZT 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "42-36", "3.3_bins.tsv")),
  "42°C - 36°C, Day 7 ZT 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "42-36", "7.3_bins.tsv")),
  "42°C - 36°C, Day 10 ZT 3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "42-36", "10.3_bins.tsv"))
  #"36°C Cluster C0" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "36°C", "c0_bins.tsv")),
  #"36°C Cluster C1" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "36°C", "c1_bins.tsv")),
  #"36°C Cluster C2" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "36°C", "c2_bins.tsv")),
  #"36°C Cluster C3" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "36°C", "c3_bins.tsv")),
  #"36°C Cluster C4" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "36°C", "c4_bins.tsv")),
  #"42°C Cluster C0" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "42°C", "c0_bins.tsv")),
  #"42°C Cluster C1" = read_bins(file.path(base_path, "gene_expression_25_36_42", "clust_output_H3", "42°C", "c1_bins.tsv"))
) |>
  dplyr::bind_rows(.id = "contrast")

enrichment_results <- enrichment_results |>
  dplyr::mutate(
	Temperature = paste0(stringr::str_extract(contrast,"^[0-9]{1,2}"), "°C"),
	Temperature = factor(Temperature, levels= c("28°C", "36°C", "42°C")),
	Day = stringr::str_extract(contrast,"(?<=Day\ )[0-9]{1,2}"),
	Day = ifelse(is.na(Day), "", Day),
	Hour = stringr::str_extract(contrast,"(?<=ZT\ )[0-9]"),
	Cluster = stringr::str_extract(contrast,"(?<=Cluster\ C)[0-9]$"),
  )

plot_groups <- list(
  #"Domestication" = c("Pure - Wild", "Pure - Wild 23°C", "Pure - Wild 28°C"),
  "Domestication" = "Pure - Wild",
  "High Temperature" = c(
	"28°C - 23°C",
	"36°C - 25°C, Day 1", "36°C - 25°C, Day 2", "36°C - 25°C, Day 3", "36°C - 25°C, Day 7", "36°C - 25°C, Day 10",
	"42°C - 25°C, Day 1", "42°C - 25°C, Day 2", "42°C - 25°C, Day 3", "42°C - 25°C, Day 7", "42°C - 25°C, Day 10"
  ),
#  "Temperature_Heterozygosity" = c(
#	"28°C - 23°C",
#	"Pure 28°C - 23°C",
#	"Hybrid 28°C - 23°C",
#	"Wild 28°C - 23°C"
#  ),
  "Heat Stress" = c(
	"42°C - 36°C, Day 1 ZT 3",
	"42°C - 36°C, Day 1 ZT 6",
	"42°C - 36°C, Day 2 ZT 3",
	"42°C - 36°C, Day 3 ZT 3",
	"42°C - 36°C, Day 7 ZT 3",
	"42°C - 36°C, Day 10 ZT 3"
  )
#  "Clusters" = c(
#	"36°C Cluster C0",
#	"36°C Cluster C1",
#	"36°C Cluster C2",
#	"36°C Cluster C3",
#	"36°C Cluster C4",
#	"42°C Cluster C0",
#	"42°C Cluster C1"
#  )
)

for (n in seq_along(plot_groups)) {
  contrast_names <- plot_groups[[n]]
  group_name <- names(plot_groups)[n]
  enrichment <- enrichment_results |>
	dplyr::filter(contrast %in% contrast_names) |>
	tidyr::pivot_longer(c(up, down, diff), names_to = "direction", values_to = "count") |>
	dplyr::mutate(
	  proportion = count/detected,
	  proportion = dplyr::if_else(direction == "down", proportion * -1,  proportion),
	  trend_direction = factor(trend_direction, levels= c("Up", "None", "Down")),
	  enriched = as.logical(enriched),
	  contrast = factor(contrast, levels=contrast_names),
	  contrast_fill = factor(ifelse(enriched, levels(contrast)[contrast], NA), levels = levels(contrast)),
	  bin_code = factor(bin_code, levels=unique(bin_code[order(numeric_version(bin_code))]))
	) |>
	dplyr::arrange(bin_code) |>
	dplyr::group_by(bin_code) |>
  	dplyr::ungroup() |>
	dplyr::filter(detected > 0)

  if (group_name %in% c("Clusters", "Clusters H3", "Clusters H3 each temperature")) {
	# not directional enrichment, keep only diff
	enrichment <- dplyr::filter(enrichment, direction == "diff")
  } else {
	# directional enrichment keep only up and down
	enrichment <- dplyr::filter(enrichment, direction %in% c("up", "down"))
  }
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
	  label = paste0(sub("^.+\\.","",bin_name), " (n=", paste0(unique(c(detected[1], detected[length(detected)])), collapse= '-'), ") ", as.character(bin_code)),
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
	gradient_36<-colorRampPalette(c(colours_25_36_42[2], "white"))
	gradient_42<-colorRampPalette(c(colours_25_36_42[3], "white"))
	custom_colours <- RColorBrewer::brewer.pal(8, "Dark2")
	if (group_name %in% c("High Temperature", "Heat Stress", "Temperature_Heterozygosity")) {
	  if (group_name == "High Temperature") {
	  	custom_colours <- c(colours_25_36_42[1], gradient_36(7)[1:5], gradient_42(7)[1:5])
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = forcats::fct_rev(label),
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = Day,
			group = interaction(contrast, direction, bin_code)
		  )
	  	)
	  } else if (group_name == "Heat Stress") {
		custom_colours <- gradient_42(8)[1:6]
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = forcats::fct_rev(label),
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Hour,
			label = Day,
			group = interaction(contrast, direction, bin_code)
		  )
	  	)
	  } else if (group_name == "Temperature_Heterozygosity") {
		#custom_colours <- c("black", colours_heterozygosity)
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = forcats::fct_rev(label),
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = contrast,
			label = Day,
			group = interaction(contrast, direction, bin_code)
		  )
	  	)
	  }
	  p <- p +
		  ggplot2:: geom_point(
			stat='identity',
			size = 3,
			position=ggstance::position_dodgev(height=-0.5)
		  ) +
		  ggplot2::geom_text(
		  size=2,
		  color='black'
		) +
		ggplot2::geom_text(
		  ggplot2::aes(
			label = paste0(
			  ifelse(
				  trend_direction == "Down" & direction == "down",
				  paste0(intToUtf8(9664)),
				  ""
				),
				ifelse(
				  trend_direction == "Up" & direction == "up",
				  paste0(intToUtf8(9654)),
				  ""
				)
			  ),
			),
			color="black",
			size=2
		  )
	} else if (group_name %in% c("Clusters", "Clusters H3", "Clusters H3 each temperature")) {
	    #https://colorbrewer2.org/#type=qualitative&scheme=Dark2&n=3
		custom_colours <- colours_clusters
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = forcats::fct_rev(label),
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = Cluster,
			group = interaction(contrast, Cluster, bin_code)
		  )
	  	) +
	  ggplot2:: geom_point(
		stat='identity',
		size = 3,
		position=ggstance::position_dodgev(height=-0.5)
	  )	+
	  ggplot2::geom_text(
		size=2,
		color='black'
	  ) +
	  ggplot2::labs(colour="Cluster")
	} else {
	  p <- ggplot2::ggplot(d, ggplot2::aes(
		  y = forcats::fct_rev(label),
		  x = proportion,
		  colour = contrast,
		  fill = contrast_fill,
		  group = interaction(contrast, direction, bin_code)
	  )) +
		ggplot2:: geom_point(
		  stat='identity',
		  size = 3,
		  position=ggstance::position_dodgev(height=-0.5)
		)
	}
	p <- p +
	  ggplot2::geom_vline(xintercept=0, colour="blue", alpha = 0.5, linetype="dashed") +
	  ggplot2::scale_shape_manual(values = c(21,22,23,24,25), drop=F) +
	  ggplot2::scale_fill_manual(
		  na.value = "transparent",
		  guide = "none",
		  values = custom_colours,
		  drop=F
		) +
	  ggplot2::scale_color_manual(
		  values = custom_colours,
		  labels = sapply(levels(d$contrast), function(x) {
			if (group_name %in% c("Clusters", "Clusters H3", "Clusters H3 each temperature")) {
			  paste0(
				x,
				" (n=",
				dplyr::filter(enrichment_results, bin_code == "0" & contrast == x)$diff,
				")")
			} else {
			  paste0(
				x,
				" (+",
				dplyr::filter(enrichment_results, bin_code == "0" & contrast == x)$up,
				", -",
				dplyr::filter(enrichment_results, bin_code == "0" & contrast == x)$down,
				")")
			}
		  }),
		  drop=F
		) +
		ggplot2::scale_x_continuous(
			name="DEG frequency",
			position="top",
			breaks=round(seq(max(round(min(d$proportion), digits=1)-0.1,-1),min(round(max(d$proportion), digits=1)+0.1,1), by=0.1), digits=1),
			labels=round(seq(max(round(min(d$proportion), digits=1)-0.1,-1),min(round(max(d$proportion), digits=1)+0.1,1), by=0.1), digits=1),
		) +
	  	ggplot2::expand_limits(x = c(-0.1, 0.1)) +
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
	p <- p + ggplot2::guides(
	  shape = ggplot2::guide_legend(order=1),
	  color = ggplot2::guide_legend(order=2)
	)
	p_build <- ggplot2::ggplot_build(p)  # build to get dodge positions
	if (group_name %in% c("High Temperature", "Heat Stress")) {
	  mapped_positions_day <- p_build$data[[2]] |>
		dplyr::left_join(p_build$data[[1]][, c('PANEL','group', 'x', 'y')], by=c("PANEL", "group"))
	  p_build$data[[2]]$y <- mapped_positions_day$y.y
	  mapped_positions_trend <- p_build$data[[3]] |>
		dplyr::left_join(p_build$data[[1]][, c('PANEL','group', 'x', 'y')], by=c("PANEL", "group"))
	  p_build$data[[3]]$y <- mapped_positions_trend$y.y + 0.3
	} else if (group_name %in% c("Clusters")) {
	  mapped_positions_cluster <- p_build$data[[2]] |>
		dplyr::left_join(p_build$data[[1]][, c('PANEL','group', 'x', 'y')], by=c("PANEL", "group"))
	  p_build$data[[2]]$y <- mapped_positions_cluster$y.y
	}
	height <- ((dim(d)[1]/length(contrast_names))*0.15)+length(unique(d$contrast)) * 0.3 + 2
	dir.create(file.path(base_path,"enrichment_plots", directory), showWarnings = FALSE, recursive = T)
	ggplot2::ggsave(
		file=file.path(
		  base_path,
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
  top_level_enriched <- dplyr::filter(enrichment, !grepl(".",bin_code, fixed=T)) |>
	droplevels(except=c("trend_direction", "contrast_fill"))
  plot_bins(top_level_enriched, group_name, "_top_level_bins")

  second_level_enriched <- dplyr::filter(enrichment, !lengths(regmatches(bin_code, gregexpr("\\.", bin_code))) > 1) |>
  	droplevels(except=c("trend_direction", "contrast_fill"))
   plot_bins(second_level_enriched, group_name, "_second_level_bins")

  d_all <- enrichment |>
		droplevels(except=c("trend_direction", "contrast_fill")) |>
		dplyr::filter(!is.na(contrast))
  plot_bins(d_all, group_name, "_all")

  #primary_bins_to_plot_enrichment <- unique(enrichment$primary_bin)
  #for (b in primary_bins_to_plot_enrichment) {
#	d <- droplevels(enrichment[enrichment$primary_bin==b,], except=c("trend_direction", "contrast_fill")) |>
#	  dplyr::filter(!is.na(contrast))
#	plot_bins(d, group_name, b)
  #}
}