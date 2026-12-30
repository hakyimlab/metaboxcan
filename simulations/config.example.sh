# Copy to config.sh and fill in the paths. Used by 01-simulate-phenotypes.sh and 02-run-metaboxcan.sh.

# Individual-level inputs (METSIM; controlled access, see README.md)
PLINK_PREFIX=/path/to/genotypes_rsid                       # .bed/.bim/.fam, no extension
EXPRESSION_FILE=/path/to/predicted_expression_Whole_Blood.txt   # FID, IID, one column per gene
METABOLITE_FILE=/path/to/predicted_metabolites.txt              # FID, IID, one column per metabolite

# Significant M-TWAS associations (gene, metabolite, mean_zscore, pvalue)
GENE_METABOLITE_FILE=/path/to/gene2metabo-softimpute-acat_sig.txt

# Prediction models with phi values, for the inflation adjustment
GENE_MODELS='/path/to/gene/models/en_*.{db,txt.gz}'
METABOLITE_MODELS='/path/to/metabolite/models/metsim-invnorm-softimpute-filt.{db,txt.gz}'

# Software
METABOXCAN=/path/to/metaboxcan/main.nf
GWAS_PARSING=/path/to/summary-gwas-imputation/src/gwas_parsing.py

SIM_DIR=/path/to/simulated_phenotypes
RESULTS_DIR=/path/to/simulation_results
GWAS_N=6136
SEED=20261215
N_REPLICATES=20
