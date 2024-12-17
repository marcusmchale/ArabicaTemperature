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
	temperature = factor(temperature, levels=c("23°C", "28°C")),
	group = paste(variety,temperature, sep="."),
	group = factor(group, levels=unique(group))
  ) |>
  dplyr::arrange(temperature, variety)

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

variety_temperature_full <- lm(biomass ~ variety * temperature, biomass)
car::Anova(variety_temperature_full, type=2)

variety_temperature_additive <- lm(biomass ~ variety + temperature, biomass)
car::Anova(variety_temperature_additive, type=2)

variety_nested_temperature <- lm(biomass ~ variety + variety:temperature, biomass)
car::Anova(variety_nested_temperature, type=2)
#

individual_temperature_resonses <- summary(variety_nested_temperature)$coefficients |>
  as.data.frame() |>
  tibble::rownames_to_column("coef") |>
  dplyr::filter(grepl('temperature', coef)) |>
  dplyr::mutate(
	variety=stringr::str_match(coef, 'variety([a-z|A-Z|0-9|\\s]+)')[,2],
	q.value=p.adjust(`Pr(>|t|)`, method='BH')
  ) |>
  dplyr::select(variety, Estimate, "Std. Error", "t value", "Pr(>|t|)", q.value) |>
  dplyr::mutate(dplyr::across(dplyr::where(is.numeric), \(x) round(x, 2)))
# any significant effects are positive, none after after FDR correction by BH.
write.table(
  individual_temperature_resonses,
  file=file.path(base_path, "biomass_differences.tsv"),
  row.names=F
)


# Consider the importance of heterozygosity using random effects models to account for variety and family
temperature_heterozygosity_random_variety_family_full_model <- lme4::lmer(
  biomass ~ temperature * heterozygosity + (1|variety) + (1|family) + (1|variety:temperature),
  biomass
)
car::Anova(temperature_heterozygosity_random_variety_family_full_model, type=2)
# interactions not significant, p=0.077,
marginal_temp <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_full_model, ~ temperature)
pairs(marginal_temp, adjust="tukey", reverse=T)
marginal_het <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_full_model, ~ heterozygosity)
pairs(marginal_het, adjust="tukey", reverse=T)
# temperature and heterozygosity not significantly different across all varieties in the full model.
# However, if we do consider the interactions, marginal means indicate meaningful differences (see below)
marginal_temp_het <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_full_model, ~ temperature|heterozygosity)
pairs(marginal_temp_het, adjust="tukey", reverse=T)

max_value <- marginal_temp_het |>
  as.data.frame() |>
  dplyr::pull(upper.CL) |>
  max()

temperature_bracket_data <- pairs(marginal_temp_het, adjust="tukey") |>
  as.data.frame() |>
  tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
  dplyr::mutate(
	  y.position=max_value * 1.02, #+ dplyr::row_number(),
	  label=to_signif(p.value)
  ) |>
  dplyr::select(group1, group2, heterozygosity, p.value, y.position, label) |>
  dplyr::filter(p.value <= 0.05)

marginal_temperature <- marginal_temp_het |>
	as.data.frame()

p <- ggplot2::ggplot(
  marginal_temperature,
  ggplot2::aes(x=temperature, y=emmean, ymin=lower.CL, ymax=upper.CL, colour=temperature)
) +
  ggplot2::geom_errorbar() +
  ggplot2::facet_wrap(~ heterozygosity) +
  ggplot2::ylab(parse(text=bquote("g.DW^-1"))) +
  ggplot2::ggtitle("Biomass") +
  ggplot2::theme(legend.position='none') +
  ggplot2::xlab(ggplot2::element_blank()) +
  ggplot2::scale_color_manual(
	  values = colours_23_28
  ) +
  ggpubr::stat_pvalue_manual(temperature_bracket_data, label='label', inherit.aes = F)

ggplot2::ggsave(file.path(base_path, paste0("biomass_temperature_heterozygosity.png")), width=4, height=4, p)
# This figure suggests that only wild varieties are affected by increased temperature, and this is a positive effect.

# If we exclude the interaction term:
temperature_heterozygosity_random_variety_family_additive_model <- lme4::lmer(
  biomass ~ temperature + heterozygosity + (1|variety) + (1|family) + (1|variety:temperature),
  biomass
)
car::Anova(temperature_heterozygosity_random_variety_family_additive_model, type=2)
# temperature is no longer significant, though heterozygosity is (without pairwise differences though)
marginal_temp <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_additive_model, ~ temperature)
pairs(marginal_temp, adjust="tukey", reverse=T)
marginal_het <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_additive_model, ~ heterozygosity)
pairs(marginal_het, adjust="tukey", reverse=T)

# plot this for reference
max_value <- marginal_temp |>
  as.data.frame() |>
  dplyr::pull(upper.CL) |>
  max()

temperature_bracket_data <- pairs(marginal_temp, adjust="tukey") |>
  as.data.frame() |>
  tidyr::separate_wider_delim(cols=contrast, delim = ' - ', names=c("group1", "group2")) |>
  dplyr::mutate(
	  y.position=max_value * 1.02, #+ dplyr::row_number(),
	  label=to_signif(p.value)
  ) |>
  dplyr::select(group1, group2, p.value, y.position, label) |>
  dplyr::filter(p.value <= 0.05)

marginal_temperature <- marginal_temp |>
	as.data.frame()

p <- ggplot2::ggplot(
  marginal_temperature,
  ggplot2::aes(x=temperature, y=emmean, ymin=lower.CL, ymax=upper.CL, colour=temperature)
) +
  ggplot2::geom_errorbar() +
  ggplot2::ylab(parse(text=bquote("g.DW^-1"))) +
  ggplot2::ggtitle("Biomass") +
  ggplot2::theme(legend.position='none') +
  ggplot2::xlab(ggplot2::element_blank()) +
  ggplot2::scale_color_manual(
	  values = colours_23_28
  ) +
  ggpubr::stat_pvalue_manual(temperature_bracket_data, label='label', inherit.aes = F)

ggplot2::ggsave(file.path(base_path, paste0("biomass_temperature.png")), width=2, height=4, p)





marginal_temperature <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_additive_model, ~ temperature|heterozygosity)
pairs(marginal_temperature, adjust="tukey", reverse=T)
marginal_temperature <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_additive_model, ~ temperature)
pairs(marginal_temperature, adjust="tukey", reverse=T)
marginal_temperature <- emmeans::emmeans(temperature_heterozygosity_random_variety_family_additive_model, ~ heterozygosity)
pairs(marginal_temperature, adjust="tukey", reverse=T)
# no pairwise tests are significant

