# install.packages("car")
# install.packages("emmeans")
# install.packages("tidyverse")
source("configuration.R")
source("helper_functions.R")
base_path <- "output/photosynthesis_23_28"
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
	temperature= factor(temperature, levels=c("23°C", "28°C"))
  )

traits <- c("A", "Ci", "ETR", "Gs")

varieties_anovas <- lapply(traits, plot_trait_boxplot, observations=photosynthesis_23_28, directory=base_path, colours=colours_23_28)
write.table(bind_anovas(varieties_anovas), file=file.path(base_path, "pvals.tsv"), sep='\t', row.names=F)

# important to note that the Gs shows a signficant interaction. From examination though it is always the same direction.
# examine the sign and scale of the interaction effects.
photosynthesis_23_28_mod <- photosynthesis_23_28
contrasts(photosynthesis_23_28_mod$variety) <- contr.sum
m_Gs_additive <- lm(Gs ~ temperature + variety, photosynthesis_23_28_mod)
m_Gs_interaction <- lm(Gs ~temperature * variety, photosynthesis_23_28_mod)
summary(m_Gs_interaction)
car::Anova(m_Gs_interaction, type='III')
# The main effect of temperature for Gs is still significant.

# plot temperature differences
temperature_anovas <- lapply(traits, plot_temperature_trait, observations=photosynthesis_23_28, directory=base_path)
write.table(bind_anovas(temperature_anovas), file=file.path(base_path, "temperature_pvals.tsv"), sep='\t', row.names=F)
# replace the Gs temperature effect plot with one that accounts for interactions (i.e. average effect across cultivars).
plot_temperature_trait(trait = "Gs", observations=photosynthesis_23_28, directory=base_path, type="*")

heterozygosities_anovas <- lapply(traits, plot_temperature_het_trait, observations=photosynthesis_23_28, directory=base_path)
write.table(bind_anovas(heterozygosities_anovas), file=file.path(base_path, "heterozygosities_pvals.tsv"), sep='\t', row.names=F)

# consider any evidence for heterosis in the temperature response.
lapply(traits, assess_trait_for_heterosis, observations=photosynthesis_23_28, directory=base_path)
# there is a difference in the temperature response within Family A between hybrid and wild for "A", "ETR" and "Gs"

lapply(traits, assess_trait_for_heterosis_mixed, observations=photosynthesis_23_28, directory=base_path)
