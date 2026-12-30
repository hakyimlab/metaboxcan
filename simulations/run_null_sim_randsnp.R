## Null simulation (random polygenic background branch): Y = scale(X %*%
## gamma) * sqrt(h2) + scale(epsilon) * sqrt(1 - h2), where X is the FULL
## genome-wide genotype dosage matrix (every SNP in the panel, not a
## p-value-selected subset) and gamma is a freshly-drawn gamma_i ~ N(0, 1)
## per SNP -- i.e. a synthetic "infinitesimal" genetic background with no
## real GWAS effect sizes at all, unlike ../run_null_sim_gwas.R (which uses
## an actual GWAS's own BETA for SNPs clearing a p-value threshold). epsilon
## is also drawn ~ N(0, 1) per individual. This is the random-SNP-effect
## counterpart to run_null_sim_randsnp_twas.R (which adds a TWAS-gene
## component on top of the same kind of random-SNP background).
##
## Same scale()*sqrt(h2) + scale()*sqrt(1-h2) composition used throughout
## this project's other simulations (e.g. R/simulate_sweep.R,
## ../run_simulation_lasso.R).
##
## Multiple independent replicates are supported (--n-replicates): each
## replicate draws its own fresh gamma AND its own fresh noise, so pooling
## phenotype columns across replicates gives a well-powered null-calibration
## check, exactly as ../run_null_sim_noise.R's --n-replicates does for the
## pure-noise branch.
##
## Genotype is read once via genio::read_plink() -- genio's read_bed()
## always reads the full .bed into memory regardless of any SNP subsetting
## argument (see ../run_simulation_lasso.R's header for the confirmation),
## so there's no way to do a partial/selective read with this package. For
## a very large genome-wide panel this is the memory bottleneck, not
## anything in this script. The X %*% gamma multiplication itself IS done
## in row-chunks (--chunk-rows SNPs at a time, like ../run_null_sim_gwas.R)
## to avoid materializing a full-precision intermediate across all SNPs at
## once.
##
## The phenotype column is named "randsnp_h<x>_rep<k>", x = round(h2 * 10),
## k = replicate index -- the same h2*10 suffix convention this project's
## other simulations use (e.g. sgmt_<combo>_c<n_causal>_<h2*10>_<rep> in
## ../run_simulation_sgmt_h2causal_sweep.R).
##
## Output (in <output_dir>, one call = one h2 level; <pct> below =
## round(h2 * 100), e.g. h2=0.1 -> pct=10; <x> = round(h2 * 10) -> 1):
##   - null_sim_randsnp_h2_<pct>.tsv: IID, then one column per replicate
##     ("randsnp_h<x>_rep<k>")
##   - null_sim_randsnp_h<x>_phenotype_plink2.txt: the same phenotypes, in
##     this project's standard PLINK2 multi-phenotype format (`#FID`,
##     IID, then every phenotype column -- see e.g.
##     ../run_simulation_sgmt_h2causal_sweep.R's own
##     "*_phenotype_plink2.txt" output for the same convention)
##   - null_sim_randsnp_h2_<pct>_phenotype_list.txt: those column names,
##     one per line
##   - null_sim_randsnp_h2_<pct>_metadata.txt: one line per replicate --
##     achieved signal/noise variance ratios, plus n_snps/n_individuals/seed
##
## Usage:
##   Rscript run_null_sim_randsnp.R \
##     --plink-prefix <prefix> --output-dir <dir> \
##     [--h2 <0-1, default 0.5>] [--n-replicates <integer, default 1>] \
##     [--chunk-rows <integer, default 20000>] [--seed <integer, default 20261019>]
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
  make_option("--output-dir", type = "character", dest = "output_dir", default = NULL,
              help = "Output directory for the simulated phenotype(s) + metadata"),
  make_option("--h2", type = "double", dest = "h2", default = 0.5,
              help = "Variance explained by the random-SNP genetic score; noise gets 1 - h2 [default %default]"),
  make_option("--n-replicates", type = "integer", dest = "n_replicates", default = 1,
              help = "Number of independent replicates (fresh gamma + noise each) [default %default]"),
  make_option("--chunk-rows", type = "integer", dest = "chunk_rows", default = 20000,
              help = "SNP rows per chunk for the genotype x gamma multiplication [default %default]"),
  make_option("--seed", type = "integer", dest = "seed", default = 20261019,
              help = "RNG seed [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (opt$h2 < 0 || opt$h2 > 1) stop(sprintf("--h2 must be in [0, 1], got %s", opt$h2))
if (opt$n_replicates < 1) stop("--n-replicates must be >= 1")

required <- c("plink_prefix", "output_dir")
missing_opts <- required[vapply(opt[required], is.null, logical(1))]
if (length(missing_opts) > 0) {
  stop(sprintf(
    "Missing required argument(s): %s\nUsage: Rscript run_null_sim_randsnp.R --plink-prefix <prefix> --output-dir <dir>",
    paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", ")
  ))
}

plink_prefix <- opt$plink_prefix
output_dir   <- opt$output_dir
h2           <- opt$h2
h2_x10       <- round(h2 * 10)  # phenotype-column naming convention, e.g. h2=0.1 -> "h1"
CHUNK_ROWS   <- opt$chunk_rows

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

message(sprintf("h2 = %.2f (noise = %.2f), n_replicates = %d, seed = %d",
                h2, 1 - h2, opt$n_replicates, opt$seed))

## --- Load genotype (see header note: genio always reads the full .bed) ---
message("=== Loading genotype via genio::read_plink() ===")
geno <- read_plink(plink_prefix)
X   <- geno$X    # SNPs (rows) x individuals (columns), dosage 0/1/2
fam <- geno$fam  # fam, id, pat, mat, sex, pheno
n_snps <- nrow(X)
n_ind  <- ncol(X)
message(sprintf("Genotype: %d SNPs x %d individuals", n_snps, n_ind))

## Sample IDs kept exactly as given (including any "_") -- this project's
## other *_phenotype_plink2.txt producers (e.g.
## ../run_simulation_sgmt_h2causal_sweep.R) never rewrite FID/IID, so this
## stays consistent with every other simulated-phenotype file here.
sample_ids_out <- fam$id
fid_out <- fam$fam  # for the PLINK-format output below

## Genotype x gamma, in row-chunks of CHUNK_ROWS SNPs at a time, with
## per-SNP mean-imputation of missing calls before the weighted sum (same
## pattern as ../run_null_sim_gwas.R's naive-threshold branch).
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

all_pheno <- data.table(IID = sample_ids_out)
pheno_names <- character(0)
meta_lines <- character(0)

for (k in seq_len(opt$n_replicates)) {
  gamma <- rnorm(n_snps)
  genetic_score <- compute_snp_signal(gamma)

  score_sd <- sd(genetic_score)
  signal_component <- if (is.na(score_sd) || score_sd == 0) {
    rep(0, length(genetic_score))
  } else {
    as.numeric(scale(genetic_score)) * sqrt(h2)
  }
  noise_component <- as.numeric(scale(rnorm(n_ind))) * sqrt(1 - h2)
  y <- signal_component + noise_component

  achieved_signal_ratio <- var(signal_component) / var(y)
  achieved_noise_ratio  <- var(noise_component) / var(y)

  col_name <- sprintf("randsnp_h%d_rep%d", h2_x10, k)
  all_pheno[[col_name]] <- y
  pheno_names <- c(pheno_names, col_name)
  meta_lines <- c(meta_lines, sprintf(
    "rep=%d achieved_signal_ratio=%.4f achieved_noise_ratio=%.4f",
    k, achieved_signal_ratio, achieved_noise_ratio
  ))

  message(sprintf("Replicate %d: achieved signal ratio = %.4f, noise ratio = %.4f (target %.2f / %.2f)",
                  k, achieved_signal_ratio, achieved_noise_ratio, h2, 1 - h2))
}

h2_pct <- round(h2 * 100)
out_file   <- file.path(output_dir, sprintf("null_sim_randsnp_h2_%d.tsv", h2_pct))
plink_file <- file.path(output_dir, sprintf("null_sim_randsnp_h%d_phenotype_plink2.txt", h2_x10))
list_file  <- file.path(output_dir, sprintf("null_sim_randsnp_h2_%d_phenotype_list.txt", h2_pct))
meta_file  <- file.path(output_dir, sprintf("null_sim_randsnp_h2_%d_metadata.txt", h2_pct))

fwrite(all_pheno, out_file, sep = "\t")
## This project's standard PLINK2 multi-phenotype format: `#FID`, IID,
## then phenotype columns (see e.g.
## ../run_simulation_sgmt_h2causal_sweep.R's own "*_phenotype_plink2.txt"
## output for the same convention).
plink_pheno <- cbind(data.table(FID = fid_out), all_pheno)
setnames(plink_pheno, "FID", "#FID")
fwrite(plink_pheno, plink_file, sep = "\t")
writeLines(pheno_names, list_file)
writeLines(c(
  sprintf("n_snps=%d", n_snps),
  sprintf("n_individuals=%d", n_ind),
  sprintf("h2_target=%.4f", h2),
  sprintf("seed=%d", opt$seed),
  meta_lines
), meta_file)

message(sprintf("Done. %d phenotype column(s) written to %s (PLINK format: %s, list: %s, metadata: %s)",
                length(pheno_names), out_file, plink_file, list_file, meta_file))
