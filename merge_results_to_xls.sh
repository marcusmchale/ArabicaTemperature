BASEDIR=~/PycharmProjects/ArabicaTemperature/output

cd ${BASEDIR}/gene_expression_23_28/temperature
pwd
ssconvert -I Gnumeric_stf:stf_csvtab -M DEG_28-23.xlsx ./*_28-23.tsv
# For the bins we have to do it in two steps as ssconvert doesn't allow for specification of input type
# and libreoffice doesn't allow merger
# For input options see: https://help.libreoffice.org/latest/en-US/text/shared/guide/csv_params.html?DbPAR=SHARED
libreoffice --headless --convert-to xlsx --infilter="CSV:9,34,76,1,2/2/1/1/1/1/1/1/2/1/1/2" ./*_bins.tsv
ssconvert -I Gnumeric_Excel:xlsx -M BINS_28-23.xlsx ./*_bins.xlsx

cd ${BASEDIR}/gene_expression_23_28/domestication
pwd
ssconvert -I Gnumeric_stf:stf_csvtab -M DEG_Pure-Wild.xlsx ./*{3,8,d}.tsv
libreoffice --headless --convert-to xlsx --infilter="CSV:9,34,76,1,2/2/1/1/1/1/1/1/2/1/1/2" ./*_bins.tsv
ssconvert -I Gnumeric_Excel:xlsx -M BINS_Pure-Wild.xlsx ./*_bins.xlsx

cd ${BASEDIR}/gene_expression_25_36_42/treat-control
pwd
ssconvert -I Gnumeric_stf:stf_csvtab -M DEG_36_42-25.xlsx ./*[26].tsv
libreoffice --headless --convert-to xlsx --infilter="CSV:9,34,76,1,2/2/1/1/1/1/1/1/2/1/1/2" ./*_bins.tsv
ssconvert -I Gnumeric_Excel:xlsx -M BINS_36_42-25.xlsx ./*_bins.xlsx

cd ${BASEDIR}/gene_expression_25_36_42/42-36
pwd
ssconvert -I Gnumeric_stf:stf_csvtab -M DEG_42-36.xlsx ./*[0-9].tsv
libreoffice --headless --convert-to xlsx --infilter="CSV:9,34,76,1,2/2/1/1/1/1/1/1/2/1/1/2" ./*_bins.tsv
ssconvert -I Gnumeric_Excel:xlsx -M BINS_42-36.xlsx ./*_bins.xlsx
