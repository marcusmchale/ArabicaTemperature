# Title     : Analysis of heat wave data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/11/2024
base_path <- file.path('output', 'gene_expression_25_36_42')
dir.create(base_path, showWarnings=F)
qc_path <- file.path(base_path, 'qc')
dir.create(qc_path, showWarnings=F)
outputfile <- file(file.path(qc_path, 'output.txt'))
msgfile <- file(file.path(qc_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

s2c <- read.table(file.path('samples/samples_25_36_42.csv'), sep=',', header=T, stringsAsFactors = F) |>
  dplyr::filter(!grepl('and', sample)) |>  # there is one library pooled from two samples. We won't use this.
  dplyr::mutate(
	sample = stringr::str_extract(sample, pattern="[0-9,{1,2}]+"),
	sample = factor(sample, levels = unique(sample)),
	temperature = factor(temperature, levels=c("25°C", "36°C", "42°C")),
	day.hour = paste(day, hour, sep="."),
	day.hour = factor(day.hour, levels=unique(day.hour)),
	group = paste(day, hour, gsub("°C", "", temperature), sep='.')
  ) |>
  dplyr::distinct() |>
  dplyr::arrange(temperature, day, hour)
write.table(s2c, file=file.path('samples/bio_samples_25_36_42.csv'), sep=',', row.names=F)

t2g <- read.table(file.path('ref', 't2g.csv'), sep=',', header=F)
files <- file.path('data/25_36_42_kallisto_100', s2c$sample, "abundance.h5")

txi_kallisto <- tximport::tximport(
  files,
  type = 'kallisto',
  tx2gene = t2g,
  countsFromAbundance = "lengthScaledTPM"
)

depth <- colSums(txi_kallisto$counts)
s2c$sample <- factor(s2c$sample, levels=s2c$sample[order(-depth)])
depth_plot <- ggplot2::ggplot(
  s2c,
  ggplot2::aes(x=sample)
) +
  ggplot2::geom_bar(
	ggplot2::aes(
	  weight=depth
	)
  ) +
  ggplot2::geom_hline(yintercept=mean(depth)) +
  ggplot2::ylab('Count') +
  ggplot2::xlab('Library') +
  ggplot2::ggtitle('Read count per library') +
    ggplot2::theme(
	  axis.text= ggplot2::element_text(angle=45, hjust=1),
	  plot.margin = ggplot2::unit(c(20,20,20,20), 'mm')
	)
ggplot2::ggsave(file.path(qc_path, 'depth.png'), depth_plot)

normalised_counts <- DESeq2::DESeqDataSetFromTximport(
  txi_kallisto,
  s2c,
  reformulate('sample')
) |>
  DESeq2::estimateSizeFactors() |>
  BiocGenerics::counts(normalized=TRUE)

# plot number of genes detected to assess library quality
detection_threshold <- 5
n_genes <- colSums(normalised_counts >= detection_threshold)
box_stats_n_genes <- boxplot.stats(n_genes)
s2c$sample <- factor(s2c$sample, levels=s2c$sample[order(n_genes)])
n_genes_plot <- ggplot2::ggplot(
  s2c,
  ggplot2::aes(
	x=sample,
	y=n_genes,
	fill=day.hour,
	shape=temperature
  )
) +
  ggplot2::geom_hline(yintercept=box_stats_n_genes$stats[1],linetype='dashed', color='red') +
  ggplot2::geom_hline(yintercept=box_stats_n_genes$stats[5],linetype='dashed', color='red') +
  ggplot2::geom_point(size=3) +
  ggplot2::ggtitle(paste0('Number of genes detected (count > ',	detection_threshold,')')) +
  ggplot2::xlab('Library') +
  ggplot2::ylab('Detected') +
  ggplot2::labs(fill = 'day.hour', shape = 'temperature', size = ggplot2::element_blank()) +
  ggplot2::guides(fill = ggplot2::guide_legend(override.aes=list(shape=22)))+
  ggplot2::theme(
	axis.text= ggplot2::element_text(angle=45, hjust=1),
	plot.margin = ggplot2::unit(c(20,20,20,20), 'mm')
  ) +
  ggplot2::scale_shape_manual(values=c(21,23,24))
ggplot2::ggsave(file.path(qc_path, 'detected_genes.png'), n_genes_plot, width=10)

# rRNA
rRNA_transcripts <- readLines(file.path('ref', 'rRNA_targets.txt'))
rRNA_transcripts <- paste0('ref|', rRNA_transcripts, '|')
rRNA_genes <- unique(t2g[t2g$V1 %in% rRNA_transcripts,]$V2)
rRNA_count <- txi_kallisto$counts[row.names(txi_kallisto$counts) %in% as.character(rRNA_genes),]
rRNA_percent <- 100*(colSums(rRNA_count)/depth)
box_stats_rRNA <- boxplot.stats(rRNA_percent)
s2c$sample <- factor(s2c$sample, levels=s2c$sample[order(-rRNA_percent)])
rRNA_plot <- ggplot2::ggplot(
  s2c,
  ggplot2::aes(
	x=sample,
	y=rRNA_percent,
	fill=day.hour,
	shape=temperature
  )
) +
  ggplot2::geom_hline(yintercept=box_stats_rRNA$stats[1],linetype='dashed', color='red') +
  ggplot2::geom_hline(yintercept=box_stats_rRNA$stats[5],linetype='dashed', color='red') +
  ggplot2::geom_point(size=3) +
  ggplot2::ggtitle(paste0('Percent rRNA')) +
  ggplot2::xlab('Library') +
  ggplot2::ylab('Percent') +
  ggplot2::labs(fill = 'day.hour', shape = 'temperature', size = ggplot2::element_blank()) +
  ggplot2::guides(fill = ggplot2::guide_legend(override.aes=list(shape=22)))+
  ggplot2::theme(
	axis.text= ggplot2::element_text(angle=45, hjust=1),
	plot.margin = ggplot2::unit(c(20,20,20,20), 'mm')
  ) +
  ggplot2::scale_shape_manual(values=c(21,23,24))
ggplot2::ggsave(file.path(qc_path, 'percent_rRNA.png'), rRNA_plot, width=10)

outliers <- s2c$sample[n_genes %in% box_stats_n_genes$out]

writeLines(as.character(outliers), file.path(qc_path, 'outliers.txt'))

sink(NULL, type="message")
sink(NULL, type="output")
