BASE_PATH=~/PycharmProjects/ArabicaTemperature
source ${BASE_PATH}/venv/bin/activate
IN_PATH=${BASE_PATH}'/output/gene_expression_25_36_42/clust_input'
OUT_PATH=${BASE_PATH}'/output/gene_expression_25_36_42/clust_output'

#mkdir ${IN_PATH}
#ln -s ${BASE_PATH}'/output/gene_expression_25_36_42/treat-control/LFC_36°C.tsv' ${IN_PATH}'/36°C.tsv'
#ln -s ${BASE_PATH}'/output/gene_expression_25_36_42/treat-control/LFC_42°C.tsv' ${IN_PATH}'/42°C.tsv'

#clust ${IN_PATH} -n 4 -o $OUT_PATH

# Write the background genes to a file
awk -F'\t' ' FNR >= 2 {print $1}' ${IN_PATH}'/36°C.tsv' | tr -d '"' > ${OUT_PATH}'/background'
# Write each cluster to a file
awk -v dir=$OUT_PATH -F'\t' 'NR >= 3 {for (i = 1; i <= NF; i++) print $i > dir "/c"i-1".txt"}' ${OUT_PATH}/Clusters_Objects.tsv

CLUST_ITER=$(awk -F'\t' 'FNR==1 {print NF-1}' ${OUT_PATH}/Clusters_Objects.tsv)

# Now perform enrichment analysis on genes within each cluster
source ~/PycharmProjects/BinEnrichment/venv/bin/activate
for i in $( seq 0 $CLUST_ITER)
  do
    python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt "${OUT_PATH}/c${i}_bins.tsv" "${OUT_PATH}/background" "$OUT_PATH/c${i}.txt"
  done





