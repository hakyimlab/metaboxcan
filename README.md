## MetaboXcan workflow
This is a pipeline used to perform associations between genes, metabolites and complex traits to generate MetaboXcan reports.

![](bin/metabo_workflow.png)

### Changes from the previous version (December 2026)

- **Added:** a [summary figure](#summary-figure) of the TWAS, MWAS and M-TWAS results, with the correlations between the predicted levels of the genes and metabolites. It needs one new data file, `metsim-predicted-correlations.db`, [available on Zenodo](https://doi.org/10.5281/zenodo.25761794). Without it, the pipeline runs and skips the figure.
- **Added:** a [stricter M-TWAS threshold](#stricter-m-twas-threshold), `--strict_mtwas`. It is off by default.
- **Removed:** g-MWAS, which combined the TWAS p values of the genes linked to each metabolite. It gave too many false positives in simulations. The "Multiomic overview" section of the report, including its enrichment analysis, and the g-MWAS sheet of the Excel summary are gone. The R package `gprofiler2` is no longer needed.
- **Not changed:** the TWAS, MWAS, pathway and network results, with the default settings.

The example report in `report/` shows the CKD results in the paper (Wuttke 2019 GWAS). It was put together from the pipeline results and some additional analyses, so its layout differs from the automatic report.

### Env set up
You can install the environment required to execute metaboxcan using the [`env.yaml`](./env/env.yaml) file provided in this repository
```{bash}
conda env create -f env/env.yaml
conda activate metaboxcan
```
Before executing metaboxcan you need to ensure all packages listed in [rpackages.txt](./env/rpackages.txt) are installed in R. MetaboXcan was developed on R 4.2.1 and should work in later versions of R.

### Data preparation
After you clone the repository, download the data files:

1. **From [Zenodo](https://doi.org/10.5281/zenodo.25761794):** the metabolite prediction models (`metsim-invnorm-softimpute-filt.db` and `.txt.gz`), which can be stored in any folder, and `metsim-predicted-correlations.db` (111 MB), which goes in the `data` folder and is needed for the [summary figure](#summary-figure).
2. **From this [box folder](https://uchicago.app.box.com/s/acryijtnxltz5a0dpf1qdkljwyxcodjn):** `metaboxcan.zip`, which has the other files for the `data` folder. It also has an older copy of the pipeline; extract only the data files:

```{bash}
cd metaboxcan
unzip -j /path/to/metaboxcan.zip 'metaboxcan_pipeline/data/*' -x '*/._*' -d data
```

The significant M-TWAS associations, the gene-metabolite network and the GENCODE gene annotation are in both places. The files are identical.

### GWAS preparation
The GWAS summary statistics should be preprocessed using the [summary-gwas-imputation](https://github.com/hakyimlab/summary-gwas-imputation) tool. The tutorial for harmonizing the sumstats is available [here](https://github.com/hakyimlab/MetaXcan/wiki/Tutorial:-GTEx-v8-MASH-models-integration-with-a-Coronary-Artery-Disease-GWAS) ensuring the genome build is hg38.

At minimum the following columns should be present:

    - variant_id (rsid for each variant)
    - effect_allele
    - non_effect_allele
    - zscore

Harmonization allows for easy matching of variant ids and running the workflow.

### Estimating Trait heritability
To adjust for inflation you need the trait heritability which can be estimated using the [LDSC software](https://github.com/bulik/ldsc) as described [here](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation) but a short example looks like; 

```{bash}
ldsc.py \
  --h2 scz.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out scz_h2
```
Follow the LDSC tutorial to set up the environment and estimate the heritability.

### Running the metaboXcan pipeline

You can run the workflow with or without adjusting for inflation using the variance control method. If you run the pipeline to adjust for inflation use the metabolite models from [Zenodo](https://doi.org/10.5281/zenodo.25761794), which include the phi values. You also need the GWAS sample size(N) and Heritability ($h^2$).

* Run MetaboXcan with adjusting for inflation

```{bash}
nextflow run main.nf \
  --keepIntermediate -resume \
  --gene_models_folder '/path/to/gene/models/en_*.{db,txt.gz}' \
  --metabolite_models_folder '/path/to/metabolite/models/metsim-invnorm-softimpute-filt.{db,txt.gz}' \
  --gwas_file '/path/to/gwas_file.txt.gz'
  --gwas_N 150000 \ 
  --gwas_h2 0.245 \
  --outdir /path/to/output/directory/
```

* Run MetaboXcan without adjusting for inflation

```{bash}
nextflow run main.nf \
  --keepIntermediate -resume \
  --gene_models_folder '/path/to/gene/models/en_*.{db,txt.gz}' \
  --metabolite_models_folder '/path/to/metabolite/models/metsim-invnorm-softimpute-filt.{db,txt.gz}' \
  --gwas_file '/path/to/gwas_file.txt.gz'
  --outdir /path/to/output/directory/
```

### Stricter M-TWAS threshold

By default, gene-metabolite (M-TWAS) associations are significant at p < 0.05/21,625, which corrects for the number of genes. Add `--strict_mtwas` to correct for both genes and metabolites: p < 0.05/(21,625 x 1,391) = 1.7 x 10<sup>-9</sup>.

```{bash}
nextflow run main.nf --strict_mtwas [other options as above]
```

The option changes the gene-metabolite links in the report and the summary figure, and removes the other gene-metabolite edges from the network, so network clusters can change. The TWAS, MWAS and pathway results do not change. The associations and the network used are saved in `strict_mtwas` in the output directory.

To test it: `Rscript tests/test_strict_mtwas.R`

### Summary figure

The pipeline also draws one figure that shows the TWAS, MWAS and M-TWAS results together with the correlations between the predicted levels of the genes and metabolites involved. Highly correlated associations should not be read as independent evidence. The figure does not identify the causal gene or metabolite, and a low correlation does not exclude a shared signal.

It needs the correlation file `metsim-predicted-correlations.db` ([Zenodo](https://doi.org/10.5281/zenodo.25761794)) in the `data` folder. Without that file the pipeline runs as before and skips the figure. Results are written to `report/<gwas_name>_summary_figure`: a `.png`, a `.pdf`, and `.tsv` tables with every value shown, including the tissue behind each correlation.

- **Metabolites shown:** those significant in MWAS (Bonferroni), at most 25. If none is significant, the 5 with the smallest p values.
- **Genes shown:** those linked to these metabolites in M-TWAS and those significant in TWAS (Bonferroni), at most 100. To add others, use `--summary_genes 'UMOD,GATM'`. A note in the figure says when results are left out.

You can also draw the figure from existing results, without rerunning the pipeline:

```{bash}
Rscript bin/summary_figure.R \
  --smultixcan_file multixcan_CKD_results.txt \
  --smetaboxcan_file CKD_metsim-invnorm-softimpute-filt.csv \
  --gene_metabo_assoc_file data/gene2metabo-softimpute-acat_sig.txt \
  --gene_annotation data/gene_annotation.v26.GRCh38.txt \
  --metabo_pathways data/curated_metabolite_map.tsv \
  --correlation_db data/metsim-predicted-correlations.db \
  --phenotype_name CKD \
  --extra_genes UMOD \
  --output_prefix CKD_summary_figure
```

About the correlations:

- They were calculated from predicted levels in METSIM (6,136 Finnish men) and may differ in other ancestries.
- They apply to the GTEx v8 elastic net gene models (49 tissues) and the `metsim-invnorm-softimpute` metabolite models. Genes or metabolites from other models appear in grey.
- For gene pairs, the value is the largest |r| over all pairs of tissues; for a gene and a metabolite, the largest |r| over tissues. These values tend to be higher for genes with models in more tissues.
- Gene pairs more than 5 Mb apart, and genes more than 5 Mb from every SNP in a metabolite predictor, were not calculated.

To test the figure code: `Rscript tests/test_summary_figure.R`

### Simulations

The code for the MWAS simulations in the paper is in [`simulations`](./simulations/README.md).
