#! /usr/bin/env Rscript
# Keep only the M-TWAS (gene-metabolite) associations significant after correcting for both the number of
# genes and the number of metabolites, and remove the other gene-metabolite edges from the omics network.
# The files in the data folder were made with the default threshold, 0.05/genes.
#
# Command line: strict_mtwas.R --help
suppressMessages(library(data.table))

strict_threshold <- function(n_genes = 21625, n_metabolites = 1391, alpha = .05) alpha/(n_genes * n_metabolites)

# links: gene-metabolite association table; network: table with source, target and score. Returns both, filtered.
strict_mtwas <- function(links, network, threshold = strict_threshold()) {
  links <- as.data.table(links); network <- as.data.table(network)
  met <- intersect(c("Metabolite", "metabo"), names(links))[1]   # both names are in use
  if (is.na(met) || !all(c("gene", "pvalue") %in% names(links))) stop("The gene-metabolite association file needs the columns gene, Metabolite and pvalue", call. = FALSE)
  if (!all(c("source", "target") %in% names(network))) stop("The network file needs the columns source and target", call. = FALSE)
  if (!is.numeric(links$pvalue)) stop("The pvalue column of the gene-metabolite association file is not numeric", call. = FALSE)
  is_strict <- !is.na(links$pvalue) & links$pvalue < threshold

  # network genes have no version number (ENSG00000171766, not ENSG00000171766.12)
  pair <- paste(sub("\\..*", "", links$gene), links[[met]])
  s <- startsWith(network$source, "ENSG"); t <- startsWith(network$target, "ENSG"); edge <- s != t   # one gene, one metabolite
  edge_pair <- ifelse(s, paste(network$source, network$target), paste(network$target, network$source))
  if (any(edge) && !any(edge_pair[edge] %in% pair)) stop("No gene-metabolite edge of the network is in the association file. Check that the two files belong together.", call. = FALSE)
  keep <- !edge | edge_pair %in% pair[is_strict]
  list(links = links[is_strict], network = network[keep], threshold = threshold,
       n = c(links = nrow(links), links_kept = sum(is_strict), edges = sum(edge), edges_kept = sum(edge & keep)))
}

if (sys.nframe() == 0L) {   # run as a script, not sourced
  suppressMessages(library(optparse))
  o <- function(name, help, default = NULL, type = "character") make_option(paste0("--", name), type = type, default = default, help = help)
  opt <- parse_args(OptionParser(option_list = list(
    o("gene_metabo_assoc_file", "Significant gene-metabolite associations (M-TWAS)"), o("omics_network", "Omics network with source, target and score"),
    o("n_genes", "Number of genes tested [%default]", 21625, "double"), o("n_metabolites", "Number of metabolites tested [%default]", 1391, "double"),
    o("output_links", "Output file for the associations", "strict_gene2metabo.txt"), o("output_network", "Output file for the network", "strict_network.tsv"))))
  required <- c("gene_metabo_assoc_file", "omics_network")
  absent <- required[vapply(required, function(k) is.null(opt[[k]]), TRUE)]
  if (length(absent)) stop("Missing: ", paste0("--", absent, collapse = ", "), call. = FALSE)
  res <- strict_mtwas(fread(opt$gene_metabo_assoc_file), fread(opt$omics_network), strict_threshold(opt$n_genes, opt$n_metabolites))
  fwrite(res$links, opt$output_links, sep = "\t", na = "NA", quote = FALSE); fwrite(res$network, opt$output_network, sep = "\t", na = "NA", quote = FALSE)
  cat(sprintf("Strict M-TWAS threshold: p < %.3g\n%d of %d gene-metabolite associations kept\n%d of %d gene-metabolite edges kept in the network\n",
              res$threshold, res$n["links_kept"], res$n["links"], res$n["edges_kept"], res$n["edges"]))
}
