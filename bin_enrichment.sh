source ~/PycharmProjects/BinEnrichment/venv/bin/activate
ROOT_DIR=~/'PycharmProjects/ArabicaTemperature'
REF=${ROOT_DIR}'/ref/mercator_gene_level.txt'
OUT_DIR=${ROOT_DIR}'/output'
FILES=(
  ${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_All_28-23.tsv'
  #${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_Pure_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_Hybrid_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/main_effect_Wild_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/differential_effect_Hybrid - Pure_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/differential_effect_Hybrid - Wild_28-23'
  #${OUT_DIR}'/gene_expression_23_28/temperature/differential_effect_Pure - Wild_28-23'
  ${OUT_DIR}'/gene_expression_23_28/domestication/Pure - Wild.tsv'
  ${OUT_DIR}'/gene_expression_23_28/domestication/Pure_23 - Wild_23.tsv'
  ${OUT_DIR}'/gene_expression_23_28/domestication/Pure_28 - Wild_28.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.3.36.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.6.36.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/2.3.36.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/3.3.36.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/7.3.36.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/10.3.36.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.3.42.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/1.6.42.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/2.3.42.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/3.3.42.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/7.3.42.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/treat-control/10.3.42.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/1.3.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/1.6.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/2.3.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/3.3.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/7.3.tsv'
  ${OUT_DIR}'/gene_expression_25_36_42/42-36/10.3.tsv'
)

parallel -j 3 '
  REF="/home/marcus/PycharmProjects/ArabicaTemperature/ref/mercator_gene_level.txt"
  TSV="{=uq=}"
  FILE="${TSV%.tsv}"
  echo Processing: "${FILE}"

  # Create temporary files for background, up and down lists
  BL_FILE="${FILE}_bl.txt"
  UL_FILE="${FILE}_ul.txt"
  DL_FILE="${FILE}_dl.txt"

  ## Write to the temporary files
  cut -f1 "${TSV}" | tail -n +2 | tr -d "\"" > "$BL_FILE"
  awk -F"\t" '\''NR > 1 && $3 > 0 && $7 < 0.05 {print $1}'\'' "$TSV" | tr -d "\"" > "$UL_FILE"
  awk -F"\t" '\''NR > 1 && $3 < 0 && $7 < 0.05 {print $1}'\'' "$TSV" | tr -d "\"" > "$DL_FILE"

  # Run the command with temporary file paths using input files
  python ~/PycharmProjects/BinEnrichment/ \
    --mapping "$REF" \
    --output "${FILE}_bins.tsv" \
    -bf "$BL_FILE" \
    -uf "$UL_FILE" \
    -df "$DL_FILE"

  # Clean up temporary files after the script finishes
  rm "$BL_FILE" "$UL_FILE" "$DL_FILE"
' ::: "${FILES[@]}"

