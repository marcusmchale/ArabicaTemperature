IN_PATH=output/gene_expression_25_36_42/clust_input
OUT_PATH=output/gene_expression_25_36_42/clust_output
#clust ${IN_PATH} -n 4 -o $OUT_PATH
awk -F'\t' ' FNR >= 3 {print $1}' ${OUT_PATH}/Clusters_Objects.tsv > ${OUT_PATH}/c0
awk -F'\t' ' FNR >= 3 {print $2}' ${OUT_PATH}/Clusters_Objects.tsv > ${OUT_PATH}/c1
awk -F'\t' ' FNR >= 3 {print $3}' ${OUT_PATH}/Clusters_Objects.tsv > ${OUT_PATH}/c2
awk -F'\t' ' FNR >= 2 {print $1}' ${IN_PATH}/36°C.tsv | tr -d '"' > ${OUT_PATH}/background

. ~/PycharmProjects/BinEnrichment/venv/bin/activate
python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt ${OUT_PATH}/c0_bins.tsv ${OUT_PATH}/background $OUT_PATH/c0
python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt ${OUT_PATH}/c1_bins.tsv ${OUT_PATH}/background $OUT_PATH/c1
python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt ${OUT_PATH}/c2_bins.tsv ${OUT_PATH}/background $OUT_PATH/c2




