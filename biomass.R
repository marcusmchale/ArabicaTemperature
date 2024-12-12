# install.packages("car")
# install.packages("emmeans")
# install.packages("tidyverse")
source("helpers.R")
base_path <- "output/biomass"
dir.create(file.path(base_path), showWarnings = F)

alpha <- 0.05

samples <- read.table("samples/samples_23_28.csv", header=T, sep=",", stringsAsFactors = F) |>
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

biomass <- read.table("data/biomass.tsv", sep="\t", header=T)  |>
  dplyr::left_join(samples, by="variety") |>
  dplyr::arrange(heterozygosity, family) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety)),
	temperature= factor(temperature, levels=c("23°C", "28°C"))
  )

#Temperature effects per variety
nested_temperature_variety <- lm(biomass ~ 0 + variety + temperature + variety:temperature, biomass)
car::Anova(nested_temperature_variety, type=2)

individual_temperature_resonses <- summary(nested_temperature_variety)$coefficients |>
  as.data.frame() |>
  tibble::rownames_to_column("coef") |>
  dplyr::filter(grepl('temperature', coef)) |>
  dplyr::mutate(
	variety=stringr::str_match(coef, 'variety([a-z|A-Z|0-9|\\s]+)')[,2],
	p.value=`Pr(>|t|)`,
	q.value=p.adjust(`Pr(>|t|)`, method='BH')
  ) |>
  dplyr::select(variety, p.value, q.value)
# No evidence of an impact of temperature on each variety after FDR correction.

# plot boxplot of biomass across varieties
p <- ggplot2::ggplot(biomass, ggplot2::aes(x=temperature, y=biomass, colour=temperature)) +
  ggplot2::geom_boxplot() +
  #ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust=1)) +
  ggplot2::scale_color_manual(
	values = colours_23_28
  ) +
  ggplot2::facet_wrap(~variety, ) +
  ggplot2::xlab("") +
  ggplot2::ylab(parse(text=bquote("g.DW^-1"))) +
  ggplot2::theme(legend.position = 'none') +
  ggplot2::ggtitle("Biomass")
  #ggplot2::scale_x_discrete(breaks = NULL)
ggplot2::ggsave(file.path(base_path, "biomass_boxplot.png"), width=4, height=6, p)

# Consider a two factor model
full_temperature_variety <- lm(biomass ~ temperature * variety, biomass)
car::Anova(full_temperature_variety, type=2)
# no significant interactions

additive_temperature_variety <- lm(biomass ~ temperature + variety, biomass)
car::Anova(additive_temperature_variety, type=2)

# but temperature effect is also not significant.
png(file.path(base_path, 'biomass_additive_temperature_variety_residuals.png'))
plot(additive_temperature_variety, which=1)
dev.off()
# no evidence of heteroskedasticity
# also no significant evidence of a consistent temperature effect

# to consider heterozygosity/family we need to a different model
# need to account for grouped measures of variety, and distinct responses of variety to temperature
temperature_family_heterozygosity <- lme4::lmer(biomass ~ temperature + family + heterozygosity + (1|variety) + (1|variety:temperature) , biomass)
car::Anova(temperature_family_heterozygosity, type=2)
# significant main effects of family and heterozygosity

# First check for interactions that might need to be considered
temperature_family_heterozygosity_full <- lme4::lmer(biomass ~ temperature + family + heterozygosity + temperature:family + temperature:heterozygosity + family:heterozygosity + (1|variety) + (1|variety:temperature), biomass)
car::Anova(temperature_family_heterozygosity_full, type=2)
# very low probability of family:heterozygosity interactions, remove it first
temperature_family_heterozygosity_reduced <- lme4::lmer(biomass ~ temperature + family + heterozygosity + temperature:family + temperature:heterozygosity + (1|variety) + (1|variety:temperature), biomass)
car::Anova(temperature_family_heterozygosity_reduced, type=2)
# the other two interactions are also not significant, remove them both (also tested sequentially removing each)
temperature_family_heterozygosity_reduced1 <- lme4::lmer(biomass ~ temperature + family + heterozygosity + temperature:family + (1|variety) + (1|variety:temperature), biomass)
car::Anova(temperature_family_heterozygosity_reduced1, type=2)
temperature_family_heterozygosity_reduced2 <- lme4::lmer(biomass ~ temperature + family + heterozygosity + temperature:heterozygosity + (1|variety) + (1|variety:temperature), biomass)
car::Anova(temperature_family_heterozygosity_reduced2, type=2)
# Seems reasonable to proceed with the additive model

# Prefer the simplicity of the additive temperature variety model for temperature effects
# however for heterozygosity and family effects we use the temperature_family_heterozygosity specification.
marginal_heterozygosity <- emmeans::emmeans(temperature_family_heterozygosity, ~ heterozygosity)
pairs(marginal_heterozygosity, adjust="tukey")
# No significant pairwise differences
marginal_family <- emmeans::emmeans(temperature_family_heterozygosity, ~ family)
pairs(marginal_family, adjust="tukey")
# No significant pairwise differences