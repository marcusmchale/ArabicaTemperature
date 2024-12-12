# install.packages("car")
# install.packages("emmeans")
# install.packages("tidyverse")
source("helpers.R")
base_path <- "output/photosynthesis_25_36_42"
dir.create(file.path(base_path), showWarnings = F)

alpha <- 0.05

photosynthesis_25_36_42 <- read.table("data/photosynthesis_25_36_42.csv", sep="\t", header=T)  |>
  dplyr::mutate(
	temperature= factor(temperature, levels=c("25°C", "36°C", "42°C"))
  )

traits <- c("A", "Ci", "ETR")
trait_title <- list("A" = "Anet", "Ci" = "Ci", "ETR" = "ETR")
trait_units <- list(
	"A" = bquote("mu*mol*.m^2*.s^-1"),
	"Ci" = bquote("mu*mol*.mol^-1"),
	"ETR" = bquote("mu*mol*.m^2*.s^-1")
)

plot_trait_boxplot <- function(trait) {
  temperature_model <- lm(as.formula(paste0(trait, " ~ ", "temperature")), photosynthesis_25_36_42)
  png(file.path(base_path, paste0(trait, '_temperature_residuals.png')))
  plot(temperature_model, which=1)
  dev.off()
  marginal_temperature <- emmeans::emmeans(temperature_model, ~ temperature)
  max_value <- max(photosynthesis_25_36_42[[trait]], na.rm=T)
  min_value <- min(photosynthesis_25_36_42[[trait]], na.rm=T)
  span <- max_value - min_value
  temperature_bracket_data <- pairs(marginal_temperature, adjust="tukey") |>
  	as.data.frame() |>
  	tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
  	dplyr::select(group1, group2, p.value) |>
  	dplyr::filter(p.value <= 0.05) |>
	dplyr::mutate(
		y.position=max_value + span * 0.1 * dplyr::row_number(),
		label=to_signif(p.value)
  	)
  p <- ggplot2::ggplot(photosynthesis_25_36_42, ggplot2::aes(x=temperature, y=.data[[trait]], colour=temperature)) +
	ggplot2::geom_boxplot() +
	ggplot2::scale_color_manual(values = colours_25_36_42) +
	ggplot2::ylab(parse(text=trait_units[[trait]])) +
	ggplot2::ggtitle(trait_title[[trait]]) +
	ggplot2::xlab(ggplot2::element_blank()) +
	ggplot2::theme(legend.position="none") +
	ggpubr::stat_pvalue_manual(temperature_bracket_data, label='label', inherit.aes = F)
  ggplot2::ggsave(file.path(base_path, paste0(trait,"_boxplot.png")), width=2.5, height=6, p)
}

lapply(traits, plot_trait_boxplot)

#plot_temperature_trait <- function(trait) {
#  temperature_model <- lm(as.formula(paste0(trait, " ~ ", "temperature")), photosynthesis_25_36_42)
#  png(file.path(base_path, paste0(trait, '_temperature_residuals.png')))
#  plot(temperature_model, which=1)
#  dev.off()
#  marginal_temperature <- emmeans::emmeans(temperature_model, ~ temperature)
#  max_value <- marginal_temperature |>
#	as.data.frame() |>
#	dplyr::pull(upper.CL) |>
#	max()
#  min_value <- marginal_temperature |>
#	as.data.frame() |>
#	dplyr::pull(upper.CL) |>
#	min()
#  span <- max_value - min_value
#  temperature_bracket_data <- pairs(marginal_temperature, adjust="tukey") |>
#  	as.data.frame() |>
#  	tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
#  	dplyr::select(group1, group2, p.value) |>
#  	dplyr::filter(p.value <= 0.05) |>
#	dplyr::mutate(
#		y.position=max_value + span * 0.2 * dplyr::row_number(),
#		label=to_signif(p.value)
#  	)
#  marginal_temperature <- marginal_temperature |>
#  	as.data.frame()
#  p <- ggplot2::ggplot(
#  	marginal_temperature,
#  	ggplot2::aes(x=temperature, y=emmean, ymin=lower.CL, ymax=upper.CL, colour=temperature)
#  ) +
#  	ggplot2::geom_errorbar() +
#  	ggplot2::ylab(parse(text=trait_units[[trait]])) +
#	ggplot2::ggtitle(trait_title[[trait]]) +
#  	ggplot2::theme(legend.position='none') +
#  	ggplot2::xlab(ggplot2::element_blank()) +
#  	ggplot2::scale_color_manual(
#		values = colours_25_36_42
#  	) +
#  	ggpubr::stat_pvalue_manual(temperature_bracket_data, label='label', inherit.aes = F)
#	ggplot2::ggsave(file.path(base_path, paste0(trait, "_temperature.png")), width=2.5, height=6, p)
#}
#
#lapply(traits, plot_temperature_trait)
#