BASE_PATH=~/PycharmProjects/ArabicaTemperature
TIGHTNESS=2

source ${BASE_PATH}/venv/bin/activate

#IN_PATH=${BASE_PATH}'/output/gene_expression_25_36_42/clust_input'
#OUT_PATH=${BASE_PATH}'/output/gene_expression_25_36_42/clust_output'
##
#mkdir ${IN_PATH}
#mkdir ${OUT_PATH}
#
## Create a symlink for path to gene expression for each condition
#ln -s ${BASE_PATH}'/output/gene_expression_25_36_42/treat-control/LFC_36°C.tsv' ${IN_PATH}'/36°C.tsv'
#ln -s ${BASE_PATH}'/output/gene_expression_25_36_42/treat-control/LFC_42°C.tsv' ${IN_PATH}'/42°C.tsv'
## Write the background genes to a file
#awk -F'\t' ' FNR >= 2 {print $1}' ${IN_PATH}'/36°C.tsv' | tr -d '"' > ${OUT_PATH}'/background'
#
## Perform clustering at 36
#mkdir $OUT_PATH'/36°C'
#clust -t ${TIGHTNESS} ${IN_PATH}'/36°C.tsv' -n 4 -o ${OUT_PATH}'/36°C'
### Write each cluster to a file
#awk -v dir=${OUT_PATH}'/36°C' -F'\t' 'NR >= 3 {for (i = 1; i <= NF; i++) print $i > dir "/c"i-1".txt"}' ${OUT_PATH}'/36°C/Clusters_Objects.tsv'
#
### Now perform enrichment analysis on genes within each cluster
#CLUST_ITER=$(awk -F'\t' 'FNR==1 {print NF-1}' ${OUT_PATH}'/36°C/Clusters_Objects.tsv')
#for i in $( seq 0 $CLUST_ITER)
#  do
#    python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt "${OUT_PATH}/36°C/c${i}_bins.tsv" "${OUT_PATH}/background" "${OUT_PATH}/36°C/c${i}.txt"
#  done
#
## perform clustering at 42
#mkdir $OUT_PATH'/42°C'
#clust -t ${TIGHTNESS} ${IN_PATH}'/42°C.tsv' -n 4 -o ${OUT_PATH}'/42°C'
### Write each cluster to a file
#awk -v dir=${OUT_PATH}'/42°C' -F'\t' 'NR >= 3 {for (i = 1; i <= NF; i++) print $i > dir "/c"i-1".txt"}' ${OUT_PATH}'/42°C/Clusters_Objects.tsv'
#
### Now perform enrichment analysis on genes within each cluster
#CLUST_ITER=$(awk -F'\t' 'FNR==1 {print NF-1}' ${OUT_PATH}'/42°C/Clusters_Objects.tsv')
#for i in $( seq 0 $CLUST_ITER)
#  do
#    python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt "${OUT_PATH}/42°C/c${i}_bins.tsv" "${OUT_PATH}/background" "${OUT_PATH}/42°C/c${i}.txt"
#  done
#

## cluster without the H6 time-point as it has too strong an influence on clustering.
IN_PATH_H3=${BASE_PATH}'/output/gene_expression_25_36_42/clust_input_H3'
OUT_PATH_H3=${BASE_PATH}'/output/gene_expression_25_36_42/clust_output_H3'
#
mkdir ${IN_PATH_H3}
mkdir ${OUT_PATH_H3}
# Create a symlink for path to gene expression for each condition
ln -s ${BASE_PATH}'/output/gene_expression_25_36_42/treat-control/LFC_H3_36°C.tsv' ${IN_PATH_H3}'/36°C.tsv'
ln -s ${BASE_PATH}'/output/gene_expression_25_36_42/treat-control/LFC_H3_42°C.tsv' ${IN_PATH_H3}'/42°C.tsv'
# Write the background genes to a file
awk -F'\t' ' FNR >= 2 {print $1}' ${IN_PATH_H3}'/36°C.tsv' | tr -d '"' > ${OUT_PATH_H3}'/background'

# Perform clustering at 36
mkdir $OUT_PATH_H3'/36°C'
clust -t ${TIGHTNESS} ${IN_PATH_H3}'/36°C.tsv' -n 4 -o ${OUT_PATH_H3}'/36°C'
## Write each cluster to a file
awk -v dir=${OUT_PATH_H3}'/36°C' -F'\t' 'NR >= 3 {for (i = 1; i <= NF; i++) print $i > dir "/c"i-1".txt"}' ${OUT_PATH_H3}'/36°C/Clusters_Objects.tsv'

## Now perform enrichment analysis on genes within each cluster
CLUST_ITER=$(awk -F'\t' 'FNR==1 {print NF-1}' ${OUT_PATH_H3}'/36°C/Clusters_Objects.tsv')
for i in $( seq 0 $CLUST_ITER)
  do
    python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt "${OUT_PATH_H3}/36°C/c${i}_bins.tsv" "${OUT_PATH_H3}/background" "${OUT_PATH_H3}/36°C/c${i}.txt"
  done

# perform clustering at 42
mkdir $OUT_PATH_H3'/42°C'
clust -t ${TIGHTNESS} ${IN_PATH_H3}'/42°C.tsv' -n 4 -o ${OUT_PATH_H3}'/42°C'
## Write each cluster to a file
awk -v dir=${OUT_PATH_H3}'/42°C' -F'\t' 'NR >= 3 {for (i = 1; i <= NF; i++) print $i > dir "/c"i-1".txt"}' ${OUT_PATH_H3}'/42°C/Clusters_Objects.tsv'

## Now perform enrichment analysis on genes within each cluster
CLUST_ITER=$(awk -F'\t' 'FNR==1 {print NF-1}' ${OUT_PATH_H3}'/42°C/Clusters_Objects.tsv')
for i in $( seq 0 $CLUST_ITER)
  do
    python ~/PycharmProjects/BinEnrichment/ gene_lists ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt "${OUT_PATH_H3}/42°C/c${i}_bins.tsv" "${OUT_PATH_H3}/background" "${OUT_PATH_H3}/42°C/c${i}.txt"
  done
