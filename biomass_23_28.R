
source("configuration.R")
source("helper_functions.R")
base_path <- "output/biomass_23_28"
dir.create(file.path(base_path), recursive=TRUE)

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

biomass_start <- read.table("data/biomass_start.tsv", sep="\t", header=T) |>
  dplyr::mutate(
	variety = factor(Variety),
	variety = forcats::fct_recode(
	  variety,
	  "Centroamericano" = "H1 (H)",
	  "Rume Sudan" = "Rume sudan",
	  "T4905" = "Mâle stérile"
	),
	temperature = factor(Temperature),
	temperature = forcats::fct_recode(temperature, "23°C" = "23", "28°C" = "28"),
	height = High..cm. * 10,
	diameter = stem.diameter..mm.,
	internodes = lea.pair.number - 1,
	id = Plant
  ) |>
  dplyr::filter(variety %in% levels(samples$variety)) |>
  dplyr::select(variety, temperature, id, height, diameter, internodes) |>
  dplyr::mutate(id = ifelse(temperature=="28°C", id - 8, id))  # from sophie, samples are mislabelled, this corrects them

biomass_end <- read.table("data/biomass_end.tsv", sep="\t", header=T) |>
  dplyr::mutate(
	temperature = factor(Temperature),
	temperature = forcats::fct_recode(
	  Temperature,
	  "23°C" = "23/18",
	  "28°C" = "28/23",
	),
	variety = factor(genotype.),
	variety = forcats::fct_recode(
		variety,
		"Centroamericano" = "H1",
		"T4905" = "Male sterile",
	  ),
	id = Plant.name.,
	height = height..cm. * 10,
	diameter = Diameter..mm.,
	internodes = internodes,
	leaf = Leaves.Dry.Biomass..g.,
	stem = Stem.Dry.Biomass,
	root = Root.Dry.Biomass.
	) |>
  dplyr::select(variety, temperature, id, height, diameter, internodes, leaf, stem, root)

exclude_plants <- read.table('data/plants_to_exclude_23_28.txt', header=T, sep=',')$Plant

biomass <- dplyr::left_join(biomass_start, biomass_end, by=c("variety", "temperature", "id"), suffix=c(".start", ".end")) |>
  dplyr::left_join(samples, by="variety") |>
  dplyr::arrange(heterozygosity, family) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety)),
	temperature = factor(temperature, levels=c("23°C", "28°C"))
  ) |>
  dplyr::arrange(temperature, variety) |>
  dplyr::rowwise() |>
  dplyr::mutate(biomass = sum(root, stem, leaf)) |>
  dplyr::filter(!is.na(height.end)) |>
  dplyr::mutate(
	height = height.end - height.start,
	diameter = diameter.end - diameter.start,
	internodes = internodes.end - internodes.start
  )

biomass <- biomass |>
	dplyr::filter(!id %in% exclude_plants)

write.table(biomass, file.path(base_path, "biomass.tsv"), sep='\t', row.names=F)

traits <- c(
  "biomass",
  "root",
  "leaf",
  "stem",
  "height",
  "diameter",
  "internodes"
)

# write replicates for each trait as a table
reps <- biomass |>
	dplyr::select(dplyr::all_of(c("variety", "temperature", traits))) |>
	tidyr::pivot_longer(cols=traits, names_to="trait", values_to="value", values_drop_na = T) |>
	dplyr::group_by(trait, temperature, variety) |>
	dplyr::summarise(replicates = dplyr::n())
write.table(reps, file=file.path(base_path, "replicates.tsv"), sep='\t', row.names=F)

varieties_anovas <- lapply(traits, plot_trait_boxplot, observations=biomass, directory=base_path, colours=colours_23_28)
write.table(bind_anovas(varieties_anovas), file=file.path(base_path, "pvals.tsv"), sep='\t', row.names=F)

# plot temperature differences
temperature_anovas <- lapply(traits, plot_temperature_trait, observations=biomass, directory=base_path)
write.table(bind_anovas(temperature_anovas), file=file.path(base_path, "temperature_pvals.tsv"), sep='\t', row.names=F)

heterozygosities_anovas <- lapply(traits, plot_temperature_het_trait, observations=biomass, directory=base_path)
write.table(bind_anovas(heterozygosities_anovas), file=file.path(base_path, "heterozygosities_pvals.tsv"), sep='\t', row.names=F)

# Adjust model accounting for interaction term in heterozygosity * temperature for height
biomass_mod <- biomass
contrasts(biomass_mod$variety) <- contr.sum
m_height_interaction <- m <- fit_random_het_temp("height", biomass_mod, "*")
summary(m_height_interaction)
car::Anova(m_height_interaction, type='III')
h_em <- emmeans::emmeans(m_height_interaction, ~ temperature|heterozygosity)
pairs(h_em, adjust="Tukey")
h2_em <- emmeans::emmeans(m_height_interaction, ~ temperature)
pairs(h2_em, adjust="Tukey")

# consider replacing the figure for estimated effect of height with the estimates from this mixed model.
# but this could be hard to intepret so keep it simple and use additive models for the figure
# but provide the split figures across heterozygosity classes as a supp.
plot_temperature_het_trait_emmean(trait="height",observations= biomass, directory=base_path)

# consider any evidence for heterosis in the temperature response.
lapply(traits, assess_trait_for_heterosis, observations=biomass, directory=base_path)
#none found
lapply(traits, assess_trait_for_heterosis_mixed, observations=biomass, directory=base_path)
#none found
