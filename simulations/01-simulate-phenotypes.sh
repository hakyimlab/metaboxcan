#!/usr/bin/env bash
# Simulates the phenotypes for all settings in the paper, 20 replicates each.
# Usage: bash 01-simulate-phenotypes.sh config.sh     (up to 64 GB of memory)
set -euo pipefail
source "$1"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
pct() { printf "0.%02d" "$1"; }

# No causal metabolites or genes: noise only, and polygenic background only (10%)
Rscript "$HERE/run_null_sim_noise.R" --plink-prefix "$PLINK_PREFIX" \
  --n-replicates "$N_REPLICATES" --output-dir "$SIM_DIR/null/noise" --seed "$SEED"
Rscript "$HERE/run_null_sim_randsnp.R" --plink-prefix "$PLINK_PREFIX" \
  --n-replicates "$N_REPLICATES" --output-dir "$SIM_DIR/null/polygenic" --h2 0.1 --seed "$SEED"

# Each causal gene and metabolite explains 1% of trait variance on average; polygenic background 10%
for gene in 1 5 10; do
  Rscript "$HERE/run_null_sim_randsnp_genes.R" \
    --plink-prefix "$PLINK_PREFIX" --expression-file "$EXPRESSION_FILE" \
    --output-dir "$SIM_DIR/null/0mets_${gene}genes" --h2-snp 0.10 --h2-gene "$(pct $gene)" \
    --n-genes "$gene" --n-replicates "$N_REPLICATES" --seed "$SEED"
done

# Causal metabolites. 5050 and 8020: weights of the gene-mediated part and of our SNP predictor
for split in 5050 8020; do
  for met in 1 5 10; do
    for gene in 1 5 10; do
      Rscript "$HERE/run_sim_metab_randsnp_genes_${split}.R" \
        --plink-prefix "$PLINK_PREFIX" --expression-file "$EXPRESSION_FILE" \
        --metabolite-file "$METABOLITE_FILE" --gene-metabolite-file "$GENE_METABOLITE_FILE" \
        --output-dir "$SIM_DIR/causal_${split}/${met}mets_${gene}genes" \
        --h2-mu "$(pct $met)" --h2-snp 0.10 --h2-gene "$(pct $gene)" \
        --n-causal "$met" --n-genes "$gene" --n-replicates "$N_REPLICATES" --seed "$SEED"
    done
  done
done
