# Title     : Analysis of TempHet data
# Objective : Analysis using limma
# Created by: marcus
# Created on: 19/1/2024
base_path <- file.path('output', 'gene_expression_23_28')
dir.create(base_path, showWarnings=F)
qc_path <- file.path(base_path, 'qc')
dir.create(qc_path, showWarnings=F)
outputfile <- file(file.path(qc_path, 'output.txt'))
msgfile <- file(file.path(qc_path, 'msg.txt'), open='a')
sink(file=outputfile, type='output', append=TRUE, split=TRUE)
sink(file=msgfile, type="message")
timestamp()
sessionInfo()

s2c <- read.table(file.path('samples/samples_23_28_with_plant.csv'), sep=',', header=T, stringsAsFactors = F) |>
  dplyr::mutate(
	sample = stringr::str_extract(sample, pattern="[0-9,{1,2}]+"),
	group = paste(make.names(variety), substr(temperature, 0, 2), sep='.'),
	family = factor(family, levels=c("A", "B", "C")),
	heterozygosity = factor(heterozygosity, levels=c("Pure", "Hybrid", "Wild"))
  ) |>
  dplyr::distinct() |>
  dplyr::arrange(family, heterozygosity) |>
  dplyr::mutate(
	variety = factor(variety, levels=unique(variety)),
	temperature = factor(temperature, levels=unique(temperature))
  )
write.table(s2c, file=file.path('samples/bio_samples_23_28.csv'), sep=',', row.names=F)

t2g <- read.table(file.path('ref', 't2g.csv'), sep=',', header=F)

files <- file.path('data/23_28_kallisto_100', s2c$sample, "abundance.h5")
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
colnames(normalised_counts) <- s2c$sample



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
	fill=variety,
	shape=temperature
  )
) +
  ggplot2::geom_hline(yintercept=box_stats_n_genes$stats[1],linetype='dashed', color='red') +
  ggplot2::geom_hline(yintercept=box_stats_n_genes$stats[5],linetype='dashed', color='red') +
  ggplot2::geom_point(size=3) +
  ggplot2::ggtitle(paste0('Number of genes detected (count > ',	detection_threshold,')')) +
  ggplot2::xlab('Library') +
  ggplot2::ylab('Detected') +
  ggplot2::labs(fill = 'variety', shape = 'temperature', size = "none") +
  ggplot2::guides(fill = ggplot2::guide_legend(override.aes=list(shape=22)))+
  ggplot2::theme(
	axis.text= ggplot2::element_text(angle=45, hjust=1),
	plot.margin = ggplot2::unit(c(20,20,20,20), 'mm')
  ) +
  ggplot2::scale_shape_manual(values=c(21,24))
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
	fill=variety,
	shape=temperature
  )
) +
  ggplot2::geom_hline(yintercept=box_stats_rRNA$stats[1],linetype='dashed', color='red') +
  ggplot2::geom_hline(yintercept=box_stats_rRNA$stats[5],linetype='dashed', color='red') +
  ggplot2::geom_point(size=3) +
  ggplot2::ggtitle(paste0('Percent rRNA')) +
  ggplot2::xlab('Library') +
  ggplot2::ylab('Percent') +
  ggplot2::labs(fill = 'variety', shape = 'temperature', size = "none") +
  ggplot2::guides(fill = ggplot2::guide_legend(override.aes=list(shape=22)))+
  ggplot2::theme(
	axis.text= ggplot2::element_text(angle=45, hjust=1),
	plot.margin = ggplot2::unit(c(20,20,20,20), 'mm')
  ) +
  ggplot2::scale_shape_manual(values=c(21,24))
ggplot2::ggsave(file.path(qc_path, 'percent_rRNA.png'), rRNA_plot, width=10)

outliers <- s2c$sample[n_genes %in% box_stats_n_genes$out]
writeLines(as.character(outliers), file.path(qc_path, 'outliers.txt'))

## For subsequent analyses there were some plants excluded following identifying notes
# for purposes of the PCA figure, we should remove these.
exclude_plants <- read.table('data/plants_to_exclude_23_28.txt', header=T, sep=',')$Plant
exclude_samples <- s2c |>
	dplyr::filter(plant %in% exclude_plants) |>
	dplyr::pull(sample)



# exclude outliers and excluded_samples then normalize with deseq2 vst
select_data <- txi_kallisto$counts[,
 	!colnames(normalised_counts) %in% c(outliers, exclude_samples)
] |>
	round() |>
	DESeq2::vst()
select_s2c <- s2c[!s2c$sample %in% c(outliers, exclude_samples), ] |>
	dplyr::rename("cultivar"="variety")
pc_data <- prcomp(t(select_data), center=TRUE, scale=FALSE)
n_dims <- 8
importance <- summary(pc_data)$importance[2,]
pc_table <- as.data.frame(pc_data$x)[,1:n_dims] |>
	dplyr::mutate(
		sample = select_s2c$sample
	) |>
	dplyr::left_join(select_s2c, by="sample")


print_pca_plot <- function(x, y) {

	x_label <- paste0(x, " ", signif(importance[x],2)*100, "%")
	y_label <- paste0(y, " ", signif(importance[y],2)*100, "%")

	pca_plot <- ggplot2::ggplot(
		pc_table,
		ggplot2::aes(
		  x=.data[[x]],
		  y=.data[[y]]
		)
	  ) +
		 ggplot2::geom_point(
				  size = 3,
				  alpha = 0.5,
				  stroke = 1,
				  ggplot2::aes(colour=cultivar, shape=temperature)
			  ) +
		  #ggrepel::geom_text_repel(
		#	ggplot2::aes(
		#		label=sample
		#	),
		#	min.segment.length= ggplot2::unit(0,'lines')
		  #) +
		  ggplot2::xlab(x_label) +
		  ggplot2::ylab(y_label) +
		ggplot2::theme(legend.position = 'none')

	ggplot2::ggsave(file.path(qc_path, paste0(x,'_', y, '.png')), pca_plot, width=3, height=3)

}
print_pca_plot('PC1', 'PC2')
print_pca_plot('PC1', 'PC3')
print_pca_plot('PC2', 'PC3')
print_pca_plot('PC3', 'PC4')
print_pca_plot('PC5', 'PC6')
print_pca_plot('PC7', 'PC8')


sink(NULL, type="message")
sink(NULL, type="output")