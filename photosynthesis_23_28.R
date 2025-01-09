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

traits <- c("A", "Ci", "ETR")

varieties_anovas <- lapply(traits, plot_trait_boxplot, observations=photosynthesis_23_28, directory=base_path, colours=colours_23_28)
write.table(bind_anovas(varieties_anovas), file=file.path(base_path, "pvals.tsv"), sep='\t', row.names=F)

# plot temperature differences
temperature_anovas <- lapply(traits, plot_temperature_trait, observations=photosynthesis_23_28, directory=base_path)
write.table(bind_anovas(temperature_anovas), file=file.path(base_path, "temperature_pvals.tsv"), sep='\t', row.names=F)

heterozygosities_anovas <- lapply(traits, plot_temperature_het_trait, observations=photosynthesis_23_28, directory=base_path)
write.table(bind_anovas(heterozygosities_anovas), file=file.path(base_path, "heterozygosities_pvals.tsv"), sep='\t', row.names=F)
