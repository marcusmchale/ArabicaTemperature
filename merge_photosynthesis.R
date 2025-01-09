source("configuration.R")
source("helper_functions.R")

base_path <- "output/photosynthesis_merged"
dir.create(file.path(base_path), showWarnings = F)

samples_23_28 <- read.table("samples/samples_23_28.csv", header=T, sep=",", stringsAsFactors = F) |>
  dplyr::select(variety, family, heterozygosity, maternal, paternal, pedigree) |>
  dplyr::distinct() |>
  dplyr::mutate(
	heterozygosity = factor(heterozygosity, levels=c("Pure", "Hybrid", "Wild")),
	family = factor(family, levels=c("A","B","C")),
	pedigree = factor(pedigree, levels=c("Maternal", "F1", "Paternal"))
  ) |>
  dplyr::arrange(heterozygosity, family) |>
  dplyr::mutate(
	variety = factor(variety, levels = unique(variety))
  )

photosynthesis_23_28 <- read.table("data/photosynthesis_23_28.csv", sep="\t", header=T)  |>
  dplyr::left_join(samples_23_28, by="variety") |>
  dplyr::arrange(heterozygosity, family) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety)),
	temperature = factor(temperature, levels=c("23°C", "28°C")),
	experiment = "adaptive"
  ) |>
  dplyr::filter(variety == "Marsellesa") |>
  dplyr::select('experiment', 'temperature', 'A',  'ETR', 'Ci')

photosynthesis_25_36_42 <- read.table("data/photosynthesis_25_36_42.csv", sep="\t", header=T)  |>
  dplyr::mutate(
	temperature = factor(temperature, levels=c("25°C", "36°C", "42°C")),
	experiment = "wave"
  ) |>
  dplyr::select('experiment', 'temperature', 'A',  'ETR', 'Ci')

photosynthesis_merged <- rbind(photosynthesis_23_28, photosynthesis_25_36_42) |>
  dplyr::mutate(
	temperature = factor(temperature, levels=c("23°C", "25°C", "28°C", "36°C", "42°C"), ordered=T),
	temp = as.numeric(substr(temperature, 0,2)),
	experiment = factor(experiment, levels=c("adaptive", "wave"))
  )

colours_all <- c(colours_23_28[[1]], colours_25_36_42[[1]], colours_23_28[[2]], colours_25_36_42[2:3])

traits <- c("A", "Ci", "ETR")

anovas <- lapply(traits, plot_trait_boxplot, observations=photosynthesis_merged, directory=base_path, colours=colours_all)
write.table(bind_anovas(anovas), file=file.path(base_path, "pvals.tsv"), sep='\t', row.names=F)

plot_trait_continuous <- function (trait, observations, directory, colours) {
  m2 <- lm(as.formula(paste(trait, "~", "poly(temp, 2, raw=T)")), observations)
  adj.r.squared <- round(summary(m2)$adj.r.squared,2)
  a <- coef(m2)[3]
  b <- coef(m2)[2]
  max_trait <- as.numeric(-b/(2*a), 0)

  p <- ggplot2::ggplot(observations, ggplot2::aes(x=temp, y=.data[[trait]], colour=temperature, group=temperature)) +
	ggplot2::geom_point() +
	ggplot2::scale_color_manual(
	  values = colours
	) +
	ggplot2::ylab(parse(text=trait_units[[trait]])) +
	ggplot2::ggtitle(trait_title[[trait]]) +
	ggplot2::xlab(bquote("Temperature ("*degree*"C)")) +
	ggplot2::scale_x_continuous(
	  minor_breaks=seq(23,42, by=1),
	  breaks=c(23,25,28,round(max_trait, 0),36,42)
	) +
	ggplot2::theme(legend.position = 'none') +
	ggplot2::geom_smooth(method=lm, formula=y ~ poly(x, 2, raw=T), se=F, ggplot2::aes(group=1), level=0.95) +
	ggplot2::geom_text(
	  ggplot2::aes(42, max(.data[[trait]], na.rm=T), label = paste0("adjusted R² = ",adj.r.squared)),
	  hjust=1
	)
  ggplot2::ggsave(file.path(directory, paste0(trait,"_continuous.png")), width=4, height=6, p)

}

lapply(traits, plot_trait_continuous, observations=photosynthesis_merged, directory=base_path, colours=colours_all)


