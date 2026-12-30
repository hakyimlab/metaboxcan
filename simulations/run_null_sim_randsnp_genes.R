## Null simulation (random polygenic background + randomly selected genes,
## FIXED variance split, SYNTHETIC gene effect sizes):
##   Y = scale(X %*% gamma) * sqrt(h2_snp)
##     + scale(G_selected %*% beta_selected) * sqrt(h2_gene)
##     + scale(epsilon) * sqrt(1 - h2_snp - h2_gene)
##
##   - X %*% gamma: same synthetic genome-wide "infinitesimal" background as
##     ../run_null_sim_randsnp.R -- gamma_i ~ N(0, 1) per SNP, drawn fresh
##     for every replicate.
##   - G_selected %*% beta_selected: G is the predicted gene-expression
##     matrix (same file format as ../run_null_sim_twas.R); for each
##     (replicate, n_genes) combination, --n-genes genes are drawn
##     UNIFORMLY AT RANDOM from every gene in the expression file, and
##     beta_selected ~ N(0, 1) per selected gene. UNLIKE
##     ../run_null_sim_randsnp_twas.R, this is NOT a real TWAS effect size
##     for any real trait -- it's a fully synthetic effect, so this branch
##     has no dependence on any real disease biology at all, complementing
##     the real-TWAS-effect branch with a "purer" null.
##   - epsilon ~ N(0, 1) per individual.
##
## --h2-snp and --h2-gene are FIXED single values (default 0.05 each, i.e.
## noise = 0.9) -- NOT a sweep like ../run_null_sim_randsnp_twas.R's
## --snp-share, since this script's only point of variation is --n-genes.
## --h2-snp + --h2-gene must be in [0, 1]; noise gets the remainder.
##
## --n-genes is a comma-separated SWEEP (default "1,10,50,all"): one full
## (gene-selection, phenotype) pass per value, each with its own freshly
## sampled gene subset and freshly drawn beta. "all" selects every gene in
## the expression file (no sampling, no skip-if-too-large logic -- unlike
## a numeric value, "all" is always valid regardless of panel size).
##
## The random-SNP background (X %*% gamma) is drawn ONCE PER REPLICATE and
## REUSED across every --n-genes value within that replicate (not redrawn
## per value) -- it's the expensive part (one chunked pass over every SNP
## in the panel), and it's independent of which genes get selected, so
## reusing it isolates the --n-genes sweep from replicate-to-replicate
## SNP-background noise within the same replicate (same rationale as
## ../run_null_sim_randsnp_twas.R's own gamma/gene_signal reuse).
##
## --n-replicates (default 1): each replicate draws its own fresh gamma,
## gene selection(s) + beta, and noise.
##
## Genotype is read once via genio::read_plink() -- genio's read_bed()
## always reads the full .bed into memory regardless of any SNP subsetting
## argument (see ../run_simulation_lasso.R's header). The X %*% gamma
## multiplication itself is done in row-chunks (--chunk-rows SNPs at a
## time) to avoid materializing a full-precision intermediate across all
## SNPs at once.
##
## The phenotype column is named "randsnpgenes_h<x>_g<n_genes>_rep<k>",
## x = round((h2_snp + h2_gene) * 10), n_genes is the literal sweep label
## (e.g. "1", "10", "50", or "all"), k = replicate index.
##
## Output (in <output_dir>; <pct> below = round((h2_snp + h2_gene) * 100),
## e.g. h2_snp=h2_gene=0.05 -> pct=10; <x> = round((h2_snp + h2_gene) * 10)
## -> 1):
##   - null_sim_randsnpgenes_h2_<pct>.tsv: IID, then one column per
##     (n_genes, replicate) combination
##   - null_sim_randsnpgenes_h<x>_phenotype_plink2.txt: the same
##     phenotypes, in this project's standard PLINK2 multi-phenotype
##     format (`#FID`, IID, then every phenotype column)
##   - null_sim_randsnpgenes_h2_<pct>_phenotype_list.txt: those column
##     names, one per line
##   - null_sim_randsnpgenes_h2_<pct>_metadata.txt: one line per
##     (n_genes, replicate) -- selected genes, achieved snp/gene/total
##     signal ratios and noise ratio, plus n_snps/n_genes_available/seed
##
## Usage:
##   Rscript run_null_sim_randsnp_genes.R \
##     --plink-prefix <prefix> \
##     --expression-file <predicted_expression.txt> \
##     --output-dir <dir> \
##     [--h2-snp <0-1, default 0.05>] [--h2-gene <0-1, default 0.05>] \
##     [--n-genes <comma-separated, default "1,10,50,all">] \
##     [--n-replicates <integer, default 1>] \
##     [--chunk-rows <integer, default 20000>] [--seed <integer, default 20261215>]
## where <plink_prefix> is a PLINK .bed/.bim/.fam triple without the
## extension, passed straight to genio::read_plink().

suppressPackageStartupMessages({
  library(genio)
  library(data.table)
  library(optparse)
})

option_list <- list(
  make_option("--plink-prefix", type = "character", dest = "plink_prefix", default = NULL,
              help = "PLINK .bed/.bim/.fam prefix (no extension)"),
  make_option("--expression-file", type = "character", dest = "expression_file", default = NULL,
              help = "Predicted gene expression matrix: FID, IID, then one column per gene"),
  make_option("--output-dir", type = "character", dest = "output_dir", default = NULL,
              help = "Output directory for the simulated phenotypes + metadata"),
  make_option("--h2-snp", type = "double", dest = "h2_snp", default = 0.05,
              help = "Variance explained by the random-SNP background [default %default]"),
  make_option("--h2-gene", type = "double", dest = "h2_gene", default = 0.05,
              help = "Variance explained by the randomly selected genes [default %default]"),
  make_option("--n-genes", type = "character", dest = "n_genes", default = "1,10,50,all",
              help = "Comma-separated sweep of how many random genes to select per replicate; 'all' uses every gene in the expression file [default %default]"),
  make_option("--n-replicates", type = "integer", dest = "n_replicates", default = 1,
              help = "Number of independent replicates (fresh gamma, gene selection, beta, and noise each) [default %default]"),
  make_option("--chunk-rows", type = "integer", dest = "chunk_rows", default = 20000,
              help = "SNP rows per chunk for the genotype x gamma multiplication [default %default]"),
  make_option("--seed", type = "integer", dest = "seed", default = 20261215,
              help = "RNG seed [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (opt$h2_snp < 0 || opt$h2_snp > 1) stop(sprintf("--h2-snp must be in [0, 1], got %s", opt$h2_snp))
if (opt$h2_gene < 0 || opt$h2_gene > 1) stop(sprintf("--h2-gene must be in [0, 1], got %s", opt$h2_gene))
if (opt$h2_snp + opt$h2_gene > 1) {
  stop(sprintf("--h2-snp + --h2-gene must be <= 1, got %s + %s = %s", opt$h2_snp, opt$h2_gene, opt$h2_snp + opt$h2_gene))
}
if (opt$n_replicates < 1) stop("--n-replicates must be >= 1")

required <- c("plink_prefix", "expression_file", "output_dir")
missing_opts <- required[vapply(opt[required], is.null, logical(1))]
if (length(missing_opts) > 0) {
  stop(sprintf(
    "Missing required argument(s): %s\nUsage: Rscript run_null_sim_randsnp_genes.R --plink-prefix <prefix> --expression-file <file> --output-dir <dir>",
    paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", ")
  ))
}

plink_prefix    <- opt$plink_prefix
expression_file <- opt$expression_file
output_dir      <- opt$output_dir
h2_snp          <- opt$h2_snp
h2_gene         <- opt$h2_gene
h2_noise        <- 1 - h2_snp - h2_gene
h2_x10          <- round((h2_snp + h2_gene) * 10)  # phenotype-column naming convention
CHUNK_ROWS      <- opt$chunk_rows

## --n-genes tokens are either a positive integer or the literal "all" --
## kept as a character sweep (not coerced to one numeric type) since "all"
## has no fixed numeric value until the gene panel is loaded below.
n_genes_tokens <- trimws(strsplit(opt$n_genes, ",")[[1]])
is_all_token   <- tolower(n_genes_tokens) == "all"
numeric_tokens <- suppressWarnings(as.integer(n_genes_tokens[!is_all_token]))
if (anyNA(numeric_tokens) || any(numeric_tokens < 1)) {
  stop(sprintf("Could not parse --n-genes '%s': every entry must be a positive integer or 'all'", opt$n_genes))
}
n_genes_sweep <- unique(c(as.character(sort(unique(numeric_tokens))), if (any(is_all_token)) "all" else NULL))
if (length(n_genes_sweep) == 0) stop("--n-genes produced an empty sweep")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

message(sprintf("h2_snp = %.4f, h2_gene = %.4f, noise = %.4f, n_replicates = %d, seed = %d",
                h2_snp, h2_gene, h2_noise, opt$n_replicates, opt$seed))
message(sprintf("n_genes sweep: %s", paste(n_genes_sweep, collapse = ", ")))

## --- Load genotype (see header note: genio always reads the full .bed) ---
message("=== Loading genotype via genio::read_plink() ===")
geno <- read_plink(plink_prefix)
X   <- geno$X    # SNPs (rows) x individuals (columns), dosage 0/1/2
fam <- geno$fam  # fam, id, pat, mat, sex, pheno
n_snps <- nrow(X)
n_ind  <- ncol(X)
message(sprintf("Genotype: %d SNPs x %d individuals", n_snps, n_ind))

## Sample IDs kept exactly as given (including any "_") -- see
## ../run_null_sim_randsnp_twas.R's matching header note.
geno_sample_ids <- fam$id
geno_fid        <- fam$fam

## Genotype x gamma, in row-chunks of CHUNK_ROWS SNPs at a time, with
## per-SNP mean-imputation of missing calls before the weighted sum (same
## pattern as ../run_null_sim_randsnp.R and ../run_null_sim_randsnp_twas.R).
compute_snp_signal <- function(gamma) {
  signal <- numeric(n_ind)
  for (chunk_start in seq(1L, n_snps, by = CHUNK_ROWS)) {
    chunk_end <- min(chunk_start + CHUNK_ROWS - 1L, n_snps)
    geno_chunk <- X[chunk_start:chunk_end, , drop = FALSE]

    for (i in seq_len(nrow(geno_chunk))) {
      row <- geno_chunk[i, ]
      if (anyNA(row)) geno_chunk[i, is.na(row)] <- mean(row, na.rm = TRUE)
    }

    signal <- signal + as.numeric(gamma[chunk_start:chunk_end] %*% geno_chunk)
  }
  signal
}

## scale() on a zero-variance vector divides by an SD of 0, producing NaN
## -- route through this helper everywhere a signal could (in principle,
## e.g. n_genes=1 landing on a degenerate column) be constant.
scale_or_zero <- function(x) {
  s <- sd(x)
  if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric(scale(x))
}

## --- Load predicted gene expression (every gene in the file is eligible
## -- there is no TWAS file to restrict the pool to here) ---
header <- names(fread(expression_file, nrows = 0))
id_cols <- intersect(c("FID", "IID"), header)
if (length(id_cols) == 0) stop(sprintf("Expression file %s has no FID/IID column(s). Columns: %s",
                                        expression_file, paste(header, collapse = ", ")))
expr_genes <- setdiff(header, id_cols)
if (length(expr_genes) == 0) stop(sprintf("Expression file %s has no gene columns.", expression_file))

expr <- fread(expression_file)
iid_col <- if ("IID" %in% id_cols) "IID" else id_cols[1]
expr_sample_ids <- as.character(expr[[iid_col]])
expr_fid <- if ("FID" %in% id_cols) as.character(expr[["FID"]]) else expr_sample_ids

if (!identical(expr_sample_ids, geno_sample_ids)) {
  stop(sprintf(
    "Sample order mismatch between --plink-prefix (.fam, %d samples) and --expression-file (%d samples) -- this script assumes both are in the same order, like every other simulation driver here.",
    length(geno_sample_ids), length(expr_sample_ids)
  ))
}
sample_ids_out <- geno_sample_ids
fid_out <- geno_fid

G <- as.matrix(expr[, ..expr_genes])
## Mean-impute missing predicted-expression values, per gene.
for (j in seq_len(ncol(G))) {
  col <- G[, j]
  if (anyNA(col)) G[is.na(col), j] <- mean(col, na.rm = TRUE)
}
message(sprintf("%d genes available in the expression file -- this is the pool --n-genes samples from", ncol(G)))

## A numeric --n-genes value larger than the available gene panel is
## skipped with a warning (not an error) -- "all" is always valid
## regardless of panel size, since it never samples.
numeric_sweep <- suppressWarnings(as.integer(n_genes_sweep[n_genes_sweep != "all"]))
too_large <- numeric_sweep[numeric_sweep > ncol(G)]
if (length(too_large) > 0) {
  warning(sprintf("--n-genes value(s) %s exceed the %d-gene available pool -- skipping those",
                  paste(too_large, collapse = ", "), ncol(G)))
}
n_genes_sweep <- n_genes_sweep[n_genes_sweep == "all" | suppressWarnings(as.integer(n_genes_sweep)) <= ncol(G)]
if (length(n_genes_sweep) == 0) stop("No --n-genes value fits within the available gene pool.")

all_pheno <- data.table(IID = sample_ids_out)
pheno_names <- character(0)
meta_lines <- character(0)

for (k in seq_len(opt$n_replicates)) {
  gamma <- rnorm(n_snps)
  snp_signal <- compute_snp_signal(gamma)
  snp_component <- scale_or_zero(snp_signal) * sqrt(h2_snp)

  for (n_genes_label in n_genes_sweep) {
    selected <- if (n_genes_label == "all") colnames(G) else sample(colnames(G), as.integer(n_genes_label))
    beta <- rnorm(length(selected))
    gene_signal <- as.numeric(G[, selected, drop = FALSE] %*% beta)
    gene_component <- scale_or_zero(gene_signal) * sqrt(h2_gene)

    noise_component <- scale_or_zero(rnorm(n_ind)) * sqrt(h2_noise)
    y <- snp_component + gene_component + noise_component

    achieved_snp_ratio    <- var(snp_component) / var(y)
    achieved_gene_ratio   <- var(gene_component) / var(y)
    achieved_signal_ratio <- var(snp_component + gene_component) / var(y)
    achieved_noise_ratio  <- var(noise_component) / var(y)

    col_name <- sprintf("randsnpgenes_h%d_g%s_rep%d", h2_x10, n_genes_label, k)
    all_pheno[[col_name]] <- y
    pheno_names <- c(pheno_names, col_name)
    meta_lines <- c(meta_lines, sprintf(
      "n_genes=%s rep=%d genes=%s achieved_snp_ratio=%.4f achieved_gene_ratio=%.4f achieved_signal_ratio=%.4f achieved_noise_ratio=%.4f",
      n_genes_label, k, paste(selected, collapse = ";"),
      achieved_snp_ratio, achieved_gene_ratio, achieved_signal_ratio, achieved_noise_ratio
    ))

    message(sprintf(
      "n_genes=%s, rep=%d: achieved snp ratio = %.4f, gene ratio = %.4f, total signal ratio = %.4f, noise ratio = %.4f (target snp=%.4f, gene=%.4f, noise=%.4f)",
      n_genes_label, k, achieved_snp_ratio, achieved_gene_ratio, achieved_signal_ratio, achieved_noise_ratio,
      h2_snp, h2_gene, h2_noise
    ))
  }
}

h2_pct <- round((h2_snp + h2_gene) * 100)
out_file   <- file.path(output_dir, sprintf("null_sim_randsnpgenes_h2_%d.tsv", h2_pct))
plink_file <- file.path(output_dir, sprintf("null_sim_randsnpgenes_h%d_phenotype_plink2.txt", h2_x10))
list_file  <- file.path(output_dir, sprintf("null_sim_randsnpgenes_h2_%d_phenotype_list.txt", h2_pct))
meta_file  <- file.path(output_dir, sprintf("null_sim_randsnpgenes_h2_%d_metadata.txt", h2_pct))

fwrite(all_pheno, out_file, sep = "\t")
## This project's standard PLINK2 multi-phenotype format: `#FID`, IID,
## then phenotype columns.
plink_pheno <- cbind(data.table(FID = fid_out), all_pheno)
setnames(plink_pheno, "FID", "#FID")
fwrite(plink_pheno, plink_file, sep = "\t")
writeLines(pheno_names, list_file)
writeLines(c(
  sprintf("n_snps=%d", n_snps),
  sprintf("n_individuals=%d", n_ind),
  sprintf("n_genes_available=%d", ncol(G)),
  sprintf("h2_snp_target=%.4f", h2_snp),
  sprintf("h2_gene_target=%.4f", h2_gene),
  sprintf("h2_noise_target=%.4f", h2_noise),
  sprintf("n_genes_sweep=%s", paste(n_genes_sweep, collapse = ",")),
  sprintf("seed=%d", opt$seed),
  meta_lines
), meta_file)

message(sprintf("Done. %d phenotype column(s) written to %s (PLINK format: %s, list: %s, metadata: %s)",
                length(pheno_names), out_file, plink_file, list_file, meta_file))
