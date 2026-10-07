source("configuration.R")
source("helper_functions.R")
base_path <- "output/photosynthesis_25_36_42"
dir.create(file.path(base_path), showWarnings = F)

photosynthesis_25_36_42 <- read.table("data/photosynthesis_25_36_42.csv", sep="\t", header=T)  |>
  dplyr::mutate(
	temperature= factor(temperature, levels=c("25°C", "36°C", "42°C"))
  )

traits <- c("A", "Ci", "ETR")

# write replicates for each trait as a table
reps <- photosynthesis_25_36_42 |>
	dplyr::select(c("temperature", traits)) |>
	tidyr::pivot_longer(cols=traits, names_to="trait", values_to="value", values_drop_na = T) |>
	dplyr::group_by(trait, temperature) |>
	dplyr::summarise(replicates = dplyr::n())
write.table(reps, file=file.path(base_path, "replicates.tsv"), sep='\t', row.names=F)

anovas <- lapply(
	traits,
	plot_trait_boxplot,
	observations=photosynthesis_25_36_42,
	directory=base_path,
	colours=colours_25_36_42,
	width=2,
	height=3
)
write.table(bind_anovas(anovas), file=file.path(base_path, "pvals.tsv"), sep='\t', row.names=F)
