# install.packages("car")
# install.packages("emmeans")
# install.packages("tidyverse")
source("helpers.R")
base_path <- "output/photosynthesis_23_28"
dir.create(file.path(base_path), showWarnings = F)

alpha <- 0.05

samples_23_28 <- read.table("samples/samples_23_28.csv", header=T, sep=",", stringsAsFactors = F) |>
  dplyr::select(variety, family, heterozygosity, maternal, paternal, pedigree) |>
  dplyr::distinct() |>
  dplyr::mutate(
	heterozygosity = factor(heterozygosity, levels=c("Inbred", "Hybrid", "Wild")),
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
	temperature= factor(temperature, levels=c("23°C", "28°C"))
  )

traits <- c("A", "Ci", "ETR")
trait_title <- list("A" = "Anet", "Ci" = "Ci", "ETR" = "ETR")
trait_units <- list(
	"A" = bquote("mu*mol*.m^2*.s^-1"),
	"Ci" = bquote("mu*mol*.mol^-1"),
	"ETR" = bquote("mu*mol*.m^2*.s^-1")
)

plot_trait_boxplot <- function (trait) {
  # plot boxplot of trait across varieties
  p <- ggplot2::ggplot(photosynthesis_23_28, ggplot2::aes(x=temperature, y=.data[[trait]], colour=temperature)) +
	ggplot2::geom_boxplot() +
	ggplot2::scale_color_manual(
	  values = rev(rainbow(2))
	) +
	ggplot2::ylab(parse(text=trait_units[[trait]])) +
	ggplot2::ggtitle(trait_title[[trait]]) +
	ggplot2::facet_wrap(~variety) +
	ggplot2::xlab("") +
	ggplot2::theme(legend.position = 'none')
	#ggplot2::scale_x_discrete(breaks = NULL)
  ggplot2::ggsave(file.path(base_path, paste0(trait,"_boxplot.png")), width=4, height=6, p)
}
lapply(traits, plot_trait_boxplot)

#Temperature effects per variety
assess_models_trait <- function(trait) {
  full_temperature_variety <- lm(as.formula(paste(trait, "~", "temperature * variety")), photosynthesis_23_28)
  print(car::Anova(full_temperature_variety, type=2))
  additive_temperature_variety <- lm(as.formula(paste(trait, "~", "temperature + variety")), photosynthesis_23_28)
  print(car::Anova(additive_temperature_variety, type=2))
  temperature_heterozygosity_family <- lme4::lmer(as.formula(paste(trait, "~", "temperature + heterozygosity + family + (1|variety) + (1|variety:temperature)")), photosynthesis_23_28)
  print(car::Anova(temperature_heterozygosity_family, type=2))
  marginal_temperature <- emmeans::emmeans(additive_temperature_variety, ~ temperature)
  print(pairs(marginal_temperature, adjust="tukey"))
  marginal_heterozygosity <- emmeans::emmeans(temperature_heterozygosity_family, ~ heterozygosity)
  print(pairs(marginal_heterozygosity, adjust="tukey"))
  marginal_family <- emmeans::emmeans(temperature_heterozygosity_family, ~ family)
  print(pairs(marginal_family, adjust="tukey"))
  png(file.path(base_path, paste0(trait, '_additive_temperature_variety_residuals.png')))
  plot(additive_temperature_variety, which=1)
  dev.off()
}
assess_models_trait("A")
# No evidence of interactions with variety
# Significant effect only of temperature (both models)
# Pairwise difference according to temperature only
assess_models_trait("Ci")
# No evidence of interactions with variety (variety effect also not significant)
# Significant effect only of temperature (both models)
# Pairwise difference according to temperature only
assess_models_trait("ETR")
# No evidence of interactions with variety (variety effect also not significant)
# Significant effect of temperature (both models) and variety
# Pairwise difference according to temperature only
# plot temperature differences
plot_temperature_trait <- function(trait) {
  additive_temperature_variety <- lm(as.formula(paste(trait, "~", "temperature + variety")), photosynthesis_23_28)
  marginal_temperature <- emmeans::emmeans(additive_temperature_variety, ~ temperature)
  max_value <- marginal_temperature |>
	as.data.frame() |>
	dplyr::pull(upper.CL) |>
	max()
  temperature_bracket_data <- pairs(marginal_temperature, adjust="tukey") |>
  	as.data.frame() |>
  	tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
  	dplyr::mutate(
		y.position=max_value * 1.02, #+ dplyr::row_number(),
		label=to_signif(p.value)
  	) |>
  	dplyr::select(group1, group2, p.value, y.position, label) |>
  	dplyr::filter(p.value <= 0.05)
  marginal_temperature <- marginal_temperature |>
  	as.data.frame()
  p <- ggplot2::ggplot(
  	marginal_temperature,
  	ggplot2::aes(x=temperature, y=emmean, ymin=lower.CL, ymax=upper.CL, colour=temperature)
  ) +
  	ggplot2::geom_errorbar() +
  	ggplot2::ylab(parse(text=trait_units[[trait]])) +
	ggplot2::ggtitle(trait_title[[trait]]) +
  	ggplot2::theme(legend.position='none') +
  	ggplot2::xlab(ggplot2::element_blank()) +
  	ggplot2::scale_color_manual(
		values = rev(rainbow(2))
  	) +
  	ggpubr::stat_pvalue_manual(temperature_bracket_data, label='label', inherit.aes = F)
	ggplot2::ggsave(file.path(base_path, paste0(trait, "_temperature.png")), width=2, height=6, p)
}

lapply(traits, plot_temperature_trait)
