Rscript biomass_23_28.R
Rscript photosynthesis_23_28.R
Rscript photosynthesis_25_36_42.R
Rscript merge_photosynthesis.R
Rscript QC_23_28.R
Rscript QC_25_36_42.R
Rscript gene_expression_23_28.R
Rscript gene_expression_25_36_42.R
./bin_enrichment.sh
#./clust.sh
Rscript enrichment_plots.R
Rscript heatmaps.R

#Rscript plot_clusters.R
./merge_results_to_xls.sh
