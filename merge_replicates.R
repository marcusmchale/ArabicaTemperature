output_path <- "output"

biomass_reps <- read.table(file.path(output_path,"biomass_23_28", "replicates.tsv"), header=T) |>
  dplyr::filter(trait != "internodes") |>
  dplyr::mutate(group=paste(variety, temperature)) |>
  dplyr::select(trait, group, replicates)

photosynthesis_23_28_reps <- read.table(file.path(output_path,"photosynthesis_23_28", "replicates.tsv"), header=T) |>
  dplyr::mutate(group=paste(variety, temperature)) |>
  dplyr::select(trait, group, replicates)

photosynthesis_25_36_42_reps <- read.table(file.path(output_path,"photosynthesis_25_36_42", "replicates.tsv"), header=T) |>
  dplyr::mutate(group=temperature) |>
  dplyr::select(trait, group, replicates)

gene_expression_23_28_reps <- read.table(file.path(output_path,"gene_expression_23_28", "bio_reps_included.tsv"), header=T, check.names=F) |>
  tidyr::pivot_longer(2:3, names_to="temperature", values_to = "replicates") |>
  dplyr::mutate(trait="RNA", group=paste(variety, temperature)) |>
  dplyr::select(trait, group, replicates)

gene_expression_25_36_42_reps <- read.table(file.path(output_path,"gene_expression_25_36_42", "bio_reps_included.tsv"),header=T, check.names=F) |>
  tidyr::pivot_longer(2:4, names_to="temperature", values_to = "replicates") |>
  dplyr::filter(replicates > 0) |>
  dplyr::mutate(trait="RNA", group=paste(temperature, day.hour)) |>
  dplyr::select(trait, group, replicates)

lesions_reps <- data.frame(
  trait=rep("Lesions", 5),
  group=c("25°C D0", "36°C D6", "42°C D6", "36°C D10", "42°C D10"),
  replicates=c(18,9,9,9,9)
)


replicates <- photosynthesis_23_28_reps |>
  dplyr::full_join(photosynthesis_25_36_42_reps) |>
  dplyr::full_join(biomass_reps) |>
  dplyr::full_join(lesions_reps) |>
  dplyr::full_join(gene_expression_23_28_reps) |>
  dplyr::full_join(gene_expression_25_36_42_reps) |>
  tidyr::pivot_wider(names_from=trait, values_from=replicates)

write.table(replicates, file.path(output_path,'all_replicates.tsv'), sep= '\t', row.names=F)