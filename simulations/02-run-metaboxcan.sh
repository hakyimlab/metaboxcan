#!/usr/bin/env bash
# For each simulated phenotype in one folder: GWAS (plink2), harmonization, then MetaboXcan.
# Usage: bash 02-run-metaboxcan.sh config.sh SETTING H2
#   SETTING  folder below SIM_DIR, for example causal_5050/5mets_10genes
#   H2       simulated heritability: 0 for noise, 0.10 for polygenic,
#            otherwise (metabolites + genes + 10) / 100, for example 0.25
# Needs plink2, nextflow, and the environments of MetaboXcan and summary-gwas-imputation.
# Submit one job per setting on a cluster; finished phenotypes are skipped.
set -euo pipefail
source "$1"; setting=$2; h2=$3
pheno_file=$(ls "$SIM_DIR/$setting"/*_phenotype_plink2.txt)
out="$RESULTS_DIR/$setting"; mkdir -p "$out/gwas" "$out/metaboxcan" "$out/summaries"
out=$(cd "$out" && pwd)

for pheno in $(head -n 1 "$pheno_file" | cut -f 3-); do
  [[ -f "$out/summaries/${pheno}_summary.xlsx" ]] && continue
  gwas="$out/gwas/sim.${pheno}.glm.linear"; parsed="$out/gwas/${pheno}.txt.gz"

  plink2 --bfile "$PLINK_PREFIX" --pheno "$pheno_file" --pheno-name "$pheno" \
    --glm allow-no-covars --out "$out/gwas/sim"

  # Rename the first column and drop variants with a plink2 error code
  awk -F'\t' 'NR==1 {sub(/^#CHROM/, "CHROM"); for (i=1; i<=NF; i++) if ($i=="ERRCODE") e=i; print; next}
              $e=="."' "$gwas" > "$gwas.clean" && mv "$gwas.clean" "$gwas"

  python3 "$GWAS_PARSING" -gwas_file "$gwas" \
    -output_column_map ID variant_id -output_column_map POS position \
    -output_column_map CHROM chromosome -output_column_map REF non_effect_allele \
    -output_column_map ALT effect_allele -output_column_map BETA effect_size \
    -output_column_map P pvalue -output_column_map A1_FREQ frequency \
    -output_column_map SE standard_error -output_column_map OBS_CT sample_size \
    --enforce_numeric_columns --chromosome_format -genome_build b38 \
    -output_order variant_id panel_variant_id chromosome position effect_allele non_effect_allele frequency pvalue effect_size standard_error zscore sample_size \
    -output "$parsed"

  mkdir -p "$out/metaboxcan/$pheno"
  (cd "$out/metaboxcan/$pheno" && nextflow run "$METABOXCAN" -resume \
    --gene_models_folder "$GENE_MODELS" --metabolite_models_folder "$METABOLITE_MODELS" \
    --gwas_file "$parsed" --gwas_name "$pheno" --gwas_N "$GWAS_N" --gwas_h2 "$h2" \
    --outdir "$out/metaboxcan/$pheno")
  cp "$out/metaboxcan/$pheno/report/summaries/${pheno}_summary.xlsx" "$out/summaries/"
done
