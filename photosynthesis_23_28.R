
source("configuration.R")
source("helper_functions.R")
base_path <- "output/photosynthesis_23_28"
dir.create(file.path(base_path), showWarnings = F)

samples_23_28 <- read.table("samples/samples_23_28.csv", header=T, sep=",", stringsAsFactors = F) |>
  dplyr::select(dplyr::all_of(c("variety", "family", "heterozygosity", "maternal", "paternal", "pedigree"))) |>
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

traits <- c("A", "Ci", "ETR", "Gs")

exclude_plants <- read.table('data/plants_to_exclude_23_28.txt', header=T, sep=',')$Plant

photosynthesis_23_28 <- read.table("data/photosynthesis_23_28.csv", sep=",", header=T)  |>
	dplyr::mutate(
		variety= dplyr::replace_values(motif, "H1"~"Centroamericano", "Male sterile"~"T4905"),
		plant=plant.name.cel, temperature=paste0(substr(trait1,1,2), "°C")) |>
	dplyr::filter(!plant %in% exclude_plants) |>
	dplyr::select(dplyr::all_of(c('variety', 'temperature', traits))) |>
  	dplyr::left_join(samples_23_28, by="variety") |>
  	dplyr::arrange(heterozygosity, family, temperature) |>
  	dplyr::mutate(
		variety = factor(variety, levels=unique(variety)),
		temperature= factor(temperature, levels=c("23°C", "28°C"))
  	)

# write replicates for each trait as a table
reps <- photosynthesis_23_28 |>
	dplyr::select(dplyr::all_of(c("variety", "temperature", traits))) |>
	tidyr::pivot_longer(cols=dplyr::all_of(traits), names_to="trait", values_to="value", values_drop_na = T) |>
	dplyr::group_by(trait, temperature, variety) |>
	dplyr::summarise(replicates = dplyr::n())
write.table(reps, file=file.path(base_path, "replicates.tsv"), sep='\t', row.names=F)

varieties_anovas <- lapply(traits, plot_trait_boxplot, observations=photosynthesis_23_28, directory=base_path, colours=colours_23_28)
write.table(bind_anovas(varieties_anovas), file=file.path(base_path, "pvals.tsv"), sep='\t', row.names=F)
# no significant interactions found!

# plot temperature differences
temperature_anovas <- lapply(traits, plot_temperature_trait, observations=photosynthesis_23_28, directory=base_path)
write.table(bind_anovas(temperature_anovas), file=file.path(base_path, "temperature_pvals.tsv"), sep='\t', row.names=F)

heterozygosities_anovas <- lapply(traits, plot_temperature_het_trait, observations=photosynthesis_23_28, directory=base_path)
write.table(bind_anovas(heterozygosities_anovas), file=file.path(base_path, "heterozygosities_pvals.tsv"), sep='\t', row.names=F)
# Evidence that A varies with heterozygosity class (p=0.04621352)

# Use model accounting for interaction term in heterozygosity * temperature for A
photosynthesis_23_28_mod <- photosynthesis_23_28
contrasts(photosynthesis_23_28_mod$variety) <- contr.sum
m_A_interaction <- m <- fit_random_het_temp("A", photosynthesis_23_28_mod, "*")
summary(m_A_interaction)
car::Anova(m_A_interaction, type='III')
h_em <- emmeans::emmeans(m_A_interaction, ~ temperature|heterozygosity)
pairs(h_em, adjust="Tukey")
h2_em <- emmeans::emmeans(m_A_interaction, ~ temperature)
pairs(h2_em, adjust="Tukey")

# Generate a figure for estimated effect of A with the estimates from this mixed model.
plot_temperature_het_trait_emmean(trait="A",observations=photosynthesis_23_28, directory=base_path)

# consider any evidence for heterosis in the temperature response.
lapply(traits, assess_trait_for_heterosis, observations=photosynthesis_23_28, directory=base_path)
# none found
lapply(traits, assess_trait_for_heterosis_mixed, observations=photosynthesis_23_28, directory=base_path)
# none found