source ~/PycharmProjects/BinEnrichment/venv/bin/activate
ROOT_DIR=~/'PycharmProjects/ArabicaTemperature'
REF=${ROOT_DIR}'/ref/mercator_gene_level.txt'
OUT_DIR=${ROOT_DIR}'/output'
FILES=(
  ${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_All_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_Pure_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_Hybrid_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_Wild_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/differential_effect_Hybrid - Pure_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/differential_effect_Hybrid - Wild_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/differential_effect_Pure - Wild_28-23'
  ${OUT_DIR}'/gene_expression_23_28/domestication/Pure - Wild'
  ${OUT_DIR}'/gene_expression_23_28/domestication/Pure_23 - Wild_23'
  ${OUT_DIR}'/gene_expression_23_28/domestication/Pure_28 - Wild_28'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.3.36'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.6.36'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/2.3.36'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/3.3.36'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/7.3.36'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/10.3.36'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.3.42'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.6.42'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/2.3.42'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/3.3.42'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/7.3.42'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/10.3.42'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/1.3'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/1.6'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/2.3'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/3.3'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/7.3'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/10.3'
)
parallel -j 3 "python ~/PycharmProjects/BinEnrichment/ limma" ${REF} {1}_bins.tsv {1}.tsv  ::: "${FILES[@]}"

#python ~/PycharmProjects/BinEnrichment/ \
#   gene_lists_directional \
#   ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_same_direction_bins.tsv' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/background.txt' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_up.txt' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_down.txt'
#
#python ~/PycharmProjects/BinEnrichment/ \
#   gene_lists_directional \
#   ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_same_direction_36_bins.tsv' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/background.txt' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_up_36.txt' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_down_36.txt'
#
#python ~/PycharmProjects/BinEnrichment/ \
#   gene_lists_directional \
#   ~/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_same_direction_42_bins.tsv' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/background.txt' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_up_42.txt' \
#   ${OUT_DIR}'/gene_expression_25_36_42/treat-control/all_down_42.txt'