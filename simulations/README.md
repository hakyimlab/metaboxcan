## MWAS simulations

Code for the simulations in the MetaboXcan paper: MWAS false positives when no metabolite is causal, and detection of causal metabolites.

### Scripts

| Script | Simulated trait |
|---|---|
| `run_null_sim_noise.R` | noise only |
| `run_null_sim_randsnp.R` | polygenic background + noise |
| `run_null_sim_randsnp_genes.R` | causal genes + polygenic background + noise |
| `run_sim_metab_randsnp_genes_5050.R` | causal metabolites + causal genes + polygenic background + noise |
| `run_sim_metab_randsnp_genes_8020.R` | same, with a less accurate metabolite predictor |

In the last two, the genetic component of each causal metabolite is the sum of a gene-mediated part and our SNP predictor, weighted 50/50 or 80/20. The two scripts differ only in these weights. The model is described at the top of each script. Some comments mention earlier scripts that are not included here.

### Inputs

- METSIM genotypes (N = 6,136), and gene expression (GTEx v8 whole blood) and metabolite levels predicted from them. The genotypes are individual-level data with controlled access: dbGaP [phs000743](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000743.v4.p1). They are not in this repository.
- Metabolite prediction models and significant M-TWAS associations: [Zenodo](https://doi.org/10.5281/zenodo.25761794).
- Gene expression models with phi values: see the [main README](../README.md).

Software: R (`genio`, `data.table`, `optparse`, `readxl`), plink2, [summary-gwas-imputation](https://github.com/hakyimlab/summary-gwas-imputation), and MetaboXcan.

### Steps

```bash
cp config.example.sh config.sh     # then fill in the paths

# 1. Simulate the phenotypes (all settings, 20 replicates each)
bash 01-simulate-phenotypes.sh config.sh

# 2. GWAS and MetaboXcan, one setting at a time: folder and simulated heritability
bash 02-run-metaboxcan.sh config.sh null/noise 0
bash 02-run-metaboxcan.sh config.sh null/polygenic 0.10
bash 02-run-metaboxcan.sh config.sh null/0mets_5genes 0.15
bash 02-run-metaboxcan.sh config.sh causal_5050/5mets_10genes 0.25

# 3. Count false positives, and causal metabolites detected
Rscript 03-summarize-mwas.R /path/to/simulation_results/null
Rscript 03-summarize-mwas.R /path/to/simulation_results/causal_5050 \
  /path/to/simulated_phenotypes/causal_5050 /path/to/predicted_metabolites.txt
```

### Notes

- Causal genes and metabolites each explain 1% of the trait variance on average, and the polygenic background 10%. Settings: 1, 5 or 10 causal genes, with 0, 1, 5 or 10 causal metabolites.
- All settings start from the same seed (20261215), so some replicates share causal metabolites across settings, and the 50/50 and 80/20 simulations use the same causal metabolites.
- `01-simulate-phenotypes.sh` and `02-run-metaboxcan.sh` are simplified versions of the Slurm scripts used for the paper, without cluster paths. They have not been run end to end in this form.
- The simulations in the paper were run with an earlier MetaboXcan version, which also reported g-MWAS. g-MWAS was later removed. The MWAS step is the same.
