#! /usr/bin/env nextflow

/*
==================================================
                    MetaboXcan
==================================================
 MetaboXcan Analysis Pipeline.
 #### Homepage / Documentation
 https:://github.com/hakyimlab/metaboxcan
---------------------------------------------------
*/

// Enable DSL 2 syntax
nextflow.enable.dsl = 2


def helpMessage(){
    log.info """
    Usage:
    The typical command for running the pipeline is as follows:

    nextflow run main.nf

    Mandatory arguments:
      --gene_models_folder [path]
      --metabolite_models_folder [path]
      --gwas_file [path]
      --gwas_name [char]
      --covariance [file]

    Options:
      --gwas_N [num]
      --gwas_h2 [num]
      --correlation_db [file]  correlations of predicted levels, for the summary figure
      --summary_genes [char]   genes to add to the summary figure, comma-separated
      --strict_mtwas           M-TWAS threshold corrected for genes and metabolites, 0.05/(genes x metabolites)
    """.stripIndent()
}

// Show help message
if (params.help) {
    helpMessage()
    exit 0
}

// catching both -name and --name if specified by user
custom_runName = params.name
if (!(workflow.runName ==~ /[a-z]+_[a-z]+/)) {
    custom_runName = workflow.runName
}

//Header log info
def summary = [:]
if (workflow.revision) summary['Pipeline Release'] = workflow.revision
summary['Run Name']              = custom_runName ?: workflow.runName
summary['GWAS name']             = params.gwas_name
summary['GWAS file']             = params.gwas_file
if (params.gwas_N) {
    summary['GWAS sample size']  = params.gwas_N
    summary['GWAS heritability'] = params.gwas_h2
}
summary['Gene models']           = params.gene_models_folder
summary['Metabolite models']     = params.metabolite_models_folder
summary['M-TWAS threshold']      = params.strict_mtwas ? '0.05/(genes x metabolites)' : '0.05/genes (default)'
summary['Max Resources']         = "$params.max_memory memory, $params.max_cpus cpus, $params.max_time time per job"
summary['Output dir']            = params.outdir
summary['Launch dir']            = workflow.launchDir
summary['Working dir']           = workflow.workDir
summary['Script dir']            = workflow.projectDir
summary['User']                  = workflow.userName

//log it out
log.info summary.collect { k,v -> "${k.padRight(18)}: $v" }.join("\n")
log.info "-\033[2m--------------------------------------------------\033[0m-"

//set channels
gene_models = Channel.fromFilePairs(params.gene_models_folder)
metabolite_models = Channel.fromFilePairs(params.metabolite_models_folder)
gwas = Channel
            .fromPath(params.gwas_file)
            .map {gwas_file -> tuple(params.gwas_name,gwas_file)}
gene_annot = Channel.fromPath(params.gene_annot)
gene2metabo = Channel.fromPath(params.gene2metabo)
mqtl_db = Channel.fromPath(params.mqtl)
ld_blocks = Channel.fromPath(params.ld_blocks)
metabolite_map = Channel.fromPath(params.metabolite_metadata)
omics_network = Channel.fromPath(params.omics_network)
gene_info = Channel.fromPath(params.gene_info)


// Import modules
include {smultixcan;gwas_database;html_report;summary_figure;strict_mtwas } from './modules/metaxcan.nf'

// Import workflows
include { spredixcan; smetaboxcan } from './workflow/main_workflow.nf' addParams(outdir: "${params.outdir}")

// Create workflows
workflow OMICS_PIPELINE {
   take:
      gene_models
      metabolite_models
      gwas
      gene2metabo
      gene_annot
      mqtl_db
      metabolite_map
      ld_blocks
      omics_network
      gene_info

   main:
      // M-TWAS associations and network, optionally at the stricter threshold
      mtwas_links = gene2metabo
      network = omics_network
      if (params.strict_mtwas) {
          strict_mtwas(gene2metabo, omics_network)
          mtwas_links = strict_mtwas.out.links
          network = strict_mtwas.out.network
      }

      // Run Summary prediXcan
      spredixcan(gene_models,gwas)

      // Run smultixcan
      smultixcan(spredixcan.out.db.collect(),spredixcan.out.outname.collect(),gwas)

      // Run Summary metaboXcan
      smetaboxcan(metabolite_models,gwas)

      // Convert sumstat to db
      gwas_database(gwas)

      // Generate a report with a locus zoom plot
      html_report(spredixcan.out.outname.collect(), smultixcan.out.multixcan, smetaboxcan.out.outname,
                  metabolite_models,gwas_database.out,mtwas_links,gene_annot,mqtl_db,metabolite_map,
                  ld_blocks,network,gene_info)

      // Summary figure, only if the correlation file has been downloaded
      if (file(params.correlation_db).exists()) {
          summary_figure(smultixcan.out.multixcan, smetaboxcan.out.outname, mtwas_links, gene_annot,
                         metabolite_map, Channel.fromPath(params.correlation_db))
      } else {
          log.warn "No summary figure: correlation file not found (${params.correlation_db}). See the README."
      }
}

workflow {
    main:
      //gwas.view()
      OMICS_PIPELINE(gene_models,metabolite_models,gwas,gene2metabo,gene_annot,mqtl_db,metabolite_map,
                    ld_blocks,omics_network,gene_info)
}
