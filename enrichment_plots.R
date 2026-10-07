# Title     : Analysis of heat wave data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 27/11/2024
source("configuration.R")
base_path <- file.path("output")

rename_bins <- c(
  "ribulose-1,5-bisphosphat carboxylase/oxygenase (RuBisCo) activity" = "RuBisCo activity"
)

read_bins <- function(path) {
  df <- read.table(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      bin_name = stringr::str_replace_all(
        bin_name,
        stringr::fixed(rename_bins)
      ),
      # the top-level "root" bin (code 0) represents all detected genes
      bin_name = dplyr::if_else(
        as.character(bin_code) == "0",
        "All Detected Genes",
        bin_name
      )
    )
}

# Build box-drawing tree labels for the bins that are actually present in `d`
build_tree <- function(d) {
  bins <- d |>
    dplyr::distinct(bin_code, bin_name) |>
    dplyr::arrange(numeric_version(bin_code))

  codes <- bins$bin_code
  parts <- strsplit(codes, ".", fixed = TRUE)

  # if the root bin ("0") is present, it becomes the parent of all top-level bins
  has_root <- "0" %in% codes
  is_root <- codes == "0"
  depth <- lengths(parts) - 1L + as.integer(has_root & !is_root)
  parent <- vapply(
    seq_along(codes),
    function(i) {
      x <- parts[[i]]
      if (length(x) > 1) {
        paste(x[-length(x)], collapse = ".")
      } else if (has_root && !is_root[i]) {
        "0"
      } else {
        ""
      }
    },
    character(1)
  )

  # last displayed sibling = no later row shares the same parent
  is_last <- vapply(
    seq_along(codes),
    function(i) !(parent[i] %in% parent[-seq_len(i)]),
    logical(1)
  )

  # without a root the top level has no connector, so ancestors start at level 2
  anc_offset <- if (has_root) 0L else 1L

  prefix <- vapply(seq_along(codes), function(i) {
    if (depth[i] == 0) {
      return("")
    }
    # one column per ancestor between the top level and this row
    cont <- vapply(seq_len(depth[i] - 1), function(a) {
      anc <- paste(parts[[i]][seq_len(a + anc_offset)], collapse = ".")
      idx <- match(anc, codes)
      if (is.na(idx) || is_last[idx]) "    " else "│   "
    }, character(1))
    paste0(
      paste(cont, collapse = ""),
      if (is_last[i]) "└── " else "├── "
    )
  }, character(1))

  bins |>
    dplyr::mutate(
      tree_prefix = prefix,
      tree_name = vapply(strsplit(bin_name, ".", fixed = TRUE), function(x) x[length(x)], character(1)),
      tree_text = paste0(tree_prefix, tree_name),
      top_level = vapply(parts, function(x) x[1], character(1))
    )
}

df <- read_bins(file.path(base_path, "gene_expression_23_28", "temperature", "main_effect_All_28-23_bins.tsv")) |>
	dplyr::filter(stringr::str_detect(bin_name, "RuBisCo"))
build_tree(df)

enrichment_results <- list(
  "Pure - Wild" = read_bins(file.path(base_path, "gene_expression_23_28", "domestication", "Pure - Wild_bins.tsv")),
  "28°C - 23°C" = read_bins(file.path(base_path, "gene_expression_23_28", "temperature", "main_effect_All_28-23_bins.tsv")),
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
  "High Temperature" = c(
	"28°C - 23°C",
	"36°C - 25°C, Day 1", "36°C - 25°C, Day 2", "36°C - 25°C, Day 3", "36°C - 25°C, Day 7", "36°C - 25°C, Day 10",
	"42°C - 25°C, Day 1", "42°C - 25°C, Day 2", "42°C - 25°C, Day 3", "42°C - 25°C, Day 7", "42°C - 25°C, Day 10"
  ),
  "Warm Adaptation" = "28°C - 23°C",
  "Moderate heat wave" = c(
	"36°C - 25°C, Day 1", "36°C - 25°C, Day 2", "36°C - 25°C, Day 3", "36°C - 25°C, Day 7", "36°C - 25°C, Day 10"
  ),
  "Severe heat wave" = c(
	"42°C - 25°C, Day 1", "42°C - 25°C, Day 2", "42°C - 25°C, Day 3", "42°C - 25°C, Day 7", "42°C - 25°C, Day 10"
  ),
  "Heat Wave" = c(
    "36°C - 25°C, Day 1", "36°C - 25°C, Day 2", "36°C - 25°C, Day 3", "36°C - 25°C, Day 7", "36°C - 25°C, Day 10",
	"42°C - 25°C, Day 1", "42°C - 25°C, Day 2", "42°C - 25°C, Day 3", "42°C - 25°C, Day 7", "42°C - 25°C, Day 10"
  ),
  "Heat Stress" = c(
	"42°C - 36°C, Day 1 ZT 3",
	"42°C - 36°C, Day 1 ZT 6",
	"42°C - 36°C, Day 2 ZT 3",
	"42°C - 36°C, Day 3 ZT 3",
	"42°C - 36°C, Day 7 ZT 3",
	"42°C - 36°C, Day 10 ZT 3"
  ),
  "Domestication" = "Pure - Wild"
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
	  # the Background bin has no trend (empty string or NA) -> treat as "None"
	  trend_direction = as.character(trend_direction),
	  trend_direction = dplyr::if_else(
	    is.na(trend_direction) | trend_direction == "",
	    "None",
	    trend_direction
	  ),
	  trend_direction = factor(trend_direction, levels= c("Up", "None", "Down")),
	  enriched = dplyr::coalesce(as.logical(enriched), FALSE),
	  contrast = factor(contrast, levels=contrast_names),
	  contrast_fill = factor(ifelse(enriched, levels(contrast)[contrast], NA), levels = levels(contrast)),
	  bin_code = factor(bin_code, levels=unique(bin_code[order(numeric_version(bin_code))]))
	) |>
	dplyr::arrange(bin_code) |>
	dplyr::group_by(bin_code) |>
  	dplyr::ungroup() |>
	dplyr::filter(detected > 0)

  if (group_name == "Clusters") {
	# not directional enrichment, keep only diff
	enrichment <- dplyr::filter(enrichment, direction == "diff")
  } else {
	# directional enrichment keep only up and down
	enrichment <- dplyr::filter(enrichment, direction %in% c("up", "down"))
  }
  # Start with enriched bins
  bins_of_interest <- enrichment |>
    dplyr::filter(enriched) |>
    dplyr::pull(bin_code) |>
    as.character() |>
    unique()

  root_bin <- if (length(bins_of_interest) > 0) "0" else character(0)

  plot_bins <- function(d, directory, filename) {
	if (nrow(d) == 0) {
	  return(NULL)
	}
	d <- d |>
          dplyr::mutate(
            bin_code = as.character(bin_code),
            bin_name = as.character(bin_name)
          )

        tree <- build_tree(d)

        # escape markdown/HTML special characters in bin names
        esc <- function(x) {
          x <- gsub("&", "&amp;", x, fixed = TRUE)
          x <- gsub("<", "&lt;", x, fixed = TRUE)
          x <- gsub(">", "&gt;", x, fixed = TRUE)
          gsub("([*_`\\\\])", "\\\\\\1", x)
        }

	    mono <- "DejaVu Sans Mono"
        bg <- "white"
        prefix_to_markup <- function(prefix) {
          vapply(strsplit(prefix, ""), function(chars) {
            paste0(
              vapply(chars, function(ch) {
                if (ch == " ") {
                  sprintf("<span style='font-family:%s;color:%s'>│</span>", mono, bg)
                } else {
                  sprintf("<span style='font-family:%s'>%s</span>", mono, ch)
                }
              }, character(1)),
              collapse = ""
            )
          }, character(1))
        }

        tree_labels <- setNames(
          paste0(
            prefix_to_markup(tree$tree_prefix),
            esc(tree$tree_name)
          ),
          tree$bin_code
        )

        d <- d |>
          dplyr::mutate(
            tree_label = factor(bin_code, levels = rev(tree$bin_code))
          )

        # alternating bands per top-level bin (row 1 is at the top of the plot)
        bands <- tree |>
          dplyr::mutate(y = dplyr::n() - dplyr::row_number() + 1) |>
		  dplyr::filter(bin_code != "0") |>   # root is not part of the banding
          dplyr::group_by(top_level) |>
          dplyr::summarise(ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop") |>
          dplyr::arrange(as.numeric(top_level)) |>
          dplyr::filter(dplyr::row_number() %% 2 == 0)

	directory <- fs::path_sanitize(directory)
	filename <- fs::path_sanitize(filename)
	gradient_36<-colorRampPalette(c(colours_25_36_42[2], "white"))
	gradient_42<-colorRampPalette(c(colours_25_36_42[3], "white"))
	custom_colours <- RColorBrewer::brewer.pal(8, "Dark2")
	if (group_name %in% c("High Temperature", "Heat Stress", "Heat Wave", "Warm Adaptation", "Moderate heat wave", "Severe heat wave", "Domestication")) {
	  if (group_name == "High Temperature") {
	  	custom_colours <- c(colours_25_36_42[1], gradient_36(7)[1:5], gradient_42(7)[1:5])
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = Day,
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
		  )
	  	)
	  } else if (group_name == "Heat Wave") {
	  	custom_colours <- c(gradient_36(7)[1:5], gradient_42(7)[1:5])
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = Day,
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
		  )
	  	)
	  } else if (group_name == "Heat Stress") {
		custom_colours <- gradient_42(8)[1:6]
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Hour,
			label = Day,
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
		  )
	  	)
	  } else if (group_name =="Warm Adaptation") {
		custom_colours <- colours_23_28
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = "",
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
		  )
	  	)
	  }  else if (group_name =="Moderate heat wave") {
		custom_colours <- gradient_36(7)[1:5]
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = Day,
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
		  )
	  	)
	  } else if (group_name =="Severe heat wave") {
		custom_colours <- gradient_42(7)[1:5]
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = Temperature,
			label = Day,
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
		  )
	  	)
	  } else if (group_name == "Domestication") {
		custom_colours <- colours_heterozygosity
		p <- ggplot2::ggplot(
		  d,
		  ggplot2::aes(
			y = tree_label,
			x = proportion,
			colour = contrast,
			fill = contrast_fill,
			shape = contrast,
			label = "",
			group = interaction(contrast, bin_code),
			key = interaction(contrast, direction, bin_code)  # unique per row, used for joining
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
				  trend_direction %in% "Down" & direction == "down",
				  paste0(intToUtf8(9664)),
				  ""
				),
				ifelse(
				  trend_direction %in% "Up" & direction == "up",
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
			y = tree_label,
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
		  y = tree_label,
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
		  labels = levels(d$contrast),
		  drop=F
		) +
		ggplot2::scale_x_continuous(
			name="DEG frequency",
			position="top",
			breaks=round(seq(max(round(min(d$proportion), digits=1)-0.1,-1),min(round(max(d$proportion), digits=1)+0.1,1), by=0.1), digits=1),
			labels=round(seq(max(round(min(d$proportion), digits=1)-0.1,-1),min(round(max(d$proportion), digits=1)+0.1,1), by=0.1), digits=1),
		) +
		ggplot2::scale_y_discrete(labels = tree_labels) +
		ggplot2::geom_rect(
			data = bands,
			ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
			inherit.aes = FALSE,
			fill = "grey50",
			alpha = 0.12
		  ) +
	  	ggplot2::expand_limits(x = c(-0.1, 0.1)) +
		ggplot2::ylab("") +
		ggplot2::theme(
			text = ggplot2::element_text(size=15),
			axis.title.x = ggplot2::element_text(hjust=0.5),
			axis.text.x = ggplot2::element_text(angle=90, vjust=1),
			axis.text.y = ggtext::element_markdown(
 				hjust = 0
			),
			plot.subtitle = ggplot2::element_text(hjust=6, vjust=-52),
			plot.title = ggplot2::element_text(hjust=0.5),
			axis.title.y = ggplot2::element_text(margin = ggplot2::margin(t = 30, r = 30, b = 30, l = 30)),
			legend.position = "top",
			legend.direction= "vertical",
			legend.justification = "left",
			panel.grid.major.y = ggplot2::element_line(
			  colour = "grey60",
			  linetype = "dotted",
			  linewidth = 0.3
			)
		)
	p <- p + ggplot2::guides(
	  shape = ggplot2::guide_legend(order=1),
	  color = ggplot2::guide_legend(order=2)
	)

  	p_build <- ggplot2::ggplot_build(p)  # build to get dodge positions

	# dodged y of the points (layer 1), looked up per row via the unique key
	dodged_y <- p_build$data[[1]][, c("PANEL", "key", "y")] |>
	  dplyr::rename(dodged_y = y)

	get_dodged_y <- function(layer_data) {
	  dplyr::left_join(layer_data[, c("PANEL", "key")], dodged_y, by = c("PANEL", "key"))$dodged_y
	}

	if (group_name %in% c("High Temperature", "Heat Stress", "Moderate heat wave", "Severe heat wave", "Heat Wave")) {
	  p_build$data[[2]]$y <- get_dodged_y(p_build$data[[2]])         # day labels
	  p_build$data[[3]]$y <- get_dodged_y(p_build$data[[3]]) + 0.3   # trend arrows
	} else if (group_name == "Warm Adaptation") {
	  p_build$data[[2]]$y <- get_dodged_y(p_build$data[[2]])         # (empty) labels
	  p_build$data[[3]]$y <- get_dodged_y(p_build$data[[3]]) + 0.3   # trend arrows
	} else if (group_name %in% c("Clusters")) {
	  # unchanged, Clusters doesn't use the key aesthetic
	  mapped_positions_cluster <- p_build$data[[2]] |>
		dplyr::left_join(p_build$data[[1]][, c('PANEL','group', 'x', 'y')], by=c("PANEL", "group"))
	  p_build$data[[2]]$y <- mapped_positions_cluster$y.y
	}
	height <- ((dim(d)[1]/length(contrast_names))*0.15)+length(unique(d$contrast)) * 0.3 + 2
	dir.create(file.path(base_path,"enrichment_plots", directory), showWarnings = FALSE, recursive = T)


	out_file <- file.path(
	  base_path,
	  "enrichment_plots",
	  directory,
	  paste0(filename, ".png")
	)

	# open the cairo device first so gridtext measures text on the device that draws it
	grDevices::png(
	  out_file,
	  width = 10 + max(nchar(as.vector(tree$tree_text))) * 0.1,
	  height = height,
	  units = "in",
	  res = 300,
	  type = "cairo"
	)
	on.exit(grDevices::dev.off(), add = TRUE)
	grid::grid.draw(ggplot2::ggplot_gtable(p_build))

  }

  # Get every parent/ancestor of a set of bins
  get_parent_bins <- function(bins) {
    bins <- as.character(bins)
    unique(unlist(lapply(strsplit(bins, ".", fixed = TRUE), function(parts) {
      if (length(parts) <= 1) {
        return(character(0))
      }
      vapply(
        seq_len(length(parts) - 1),
        function(i) paste(parts[seq_len(i)], collapse = "."),
        character(1)
      )
    })))
  }

  # just enriched top-level bins
  top_level_enriched <- dplyr::filter(enrichment, !grepl(".",bin_code, fixed=T)) |>
	  dplyr::filter(bin_code %in% c(root_bin, bins_of_interest)) |>
	  droplevels(except=c("trend_direction", "contrast_fill"))
  plot_bins(top_level_enriched, group_name, "_top_level_bins")

  # enriched bins plus all of their ancestors
  bins_to_plot <- unique(c(root_bin, bins_of_interest, get_parent_bins(bins_of_interest)))
  d_all <- enrichment |>
		dplyr::filter(as.character(bin_code) %in% bins_to_plot) |>
		droplevels(except=c("trend_direction", "contrast_fill")) |>
		dplyr::filter(!is.na(contrast))
  plot_bins(d_all, group_name, "_all")


}