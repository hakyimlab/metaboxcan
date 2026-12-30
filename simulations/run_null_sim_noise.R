## Null simulation (pure-noise branch): Y = epsilon, epsilon ~ N(0, 1) i.i.d,
## independent of genotype and of h2 -- the baseline control for the TWAS-
## and GWAS-branch null simulations in this folder: no genetic signal
## whatsoever, used to check that a downstream pipeline's false-positive
## rate matches its nominal level with no architecture at all to exploit.
## There is no --h2 argument here: unlike the other two branches, this one
## has no signal component to scale, by design.
##
## Sample IDs/count come from an existing genotype panel's .fam file (only
## the .fam is read, not the .bed, to avoid loading the full genotype
## matrix for a simulation that doesn't use it) when --plink-prefix is
## given; otherwise --n-individuals sets the sample size directly (IDs are
## then just "1".."n").
##
## Output (in <output_dir>):
##   - null_sim_noise.tsv: IID, then one column per replicate
##     ("noise_rep<k>", k = 1..--n-replicates)
##   - null_sim_noise_phenotype_plink2.txt: the same phenotypes, in this
##     project's standard PLINK2 multi-phenotype format (`#FID`, IID,
##     then every phenotype column -- see e.g.
##     ../run_simulation_sgmt_h2causal_sweep.R's own
##     "*_phenotype_plink2.txt" output for the same convention). FID
##     falls back to IID when --n-individuals was used instead of
##     --plink-prefix, i.e. no family structure is available
##   - null_sim_noise_phenotype_list.txt: those column names, one per line
##
## Usage:
##   Rscript run_null_sim_noise.R --output-dir <dir> \
##     (--plink-prefix <prefix> | --n-individuals <N>) \
##     [--n-replicates <integer, default 1>] [--seed <integer, default 20261019>]
## where <plink_prefix> is a PLINK .bed/.bim/.fam triple without the
## extension (only its .fam is read, via genio::read_fam()).

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
  library(genio)
})

option_list <- list(
  make_option("--plink-prefix", type = "character", dest = "plink_prefix", default = NULL,
              help = "PLINK .bed/.bim/.fam prefix (only .fam is read) -- sets sample IDs/count"),
  make_option("--n-individuals", type = "integer", dest = "n_individuals", default = NULL,
              help = "Number of individuals, used instead of --plink-prefix (IDs become '1'..'n')"),
  make_option("--n-replicates", type = "integer", dest = "n_replicates", default = 1,
              help = "Number of independent noise-only phenotype replicates [default %default]"),
  make_option("--output-dir", type = "character", dest = "output_dir", default = NULL,
              help = "Output directory for the simulated phenotype(s)"),
  make_option("--seed", type = "integer", dest = "seed", default = 20261019,
              help = "RNG seed [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$output_dir)) stop("Missing required argument: --output-dir")
if (is.null(opt$plink_prefix) && is.null(opt$n_individuals)) {
  stop("Must supply either --plink-prefix or --n-individuals")
}
if (opt$n_replicates < 1) stop("--n-replicates must be >= 1")

dir.create(opt$output_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

if (!is.null(opt$plink_prefix)) {
  fam <- read_fam(opt$plink_prefix)
  ## Sample IDs kept exactly as given (including any "_") -- this
  ## project's other *_phenotype_plink2.txt producers (e.g.
  ## ../run_simulation_sgmt_h2causal_sweep.R) never rewrite FID/IID, so
  ## this stays consistent with every other simulated-phenotype file here.
  sample_ids_out <- fam$id
  fid_out <- fam$fam  # for the PLINK-format output below
} else {
  sample_ids_out <- as.character(seq_len(opt$n_individuals))
  fid_out <- sample_ids_out  # no family structure available -- FID falls back to IID
}
n <- length(sample_ids_out)
message(sprintf("n_individuals = %d, n_replicates = %d, seed = %d", n, opt$n_replicates, opt$seed))

out <- data.table(IID = sample_ids_out)
pheno_names <- character(0)
for (k in seq_len(opt$n_replicates)) {
  col_name <- sprintf("noise_rep%d", k)
  out[[col_name]] <- rnorm(n)
  pheno_names <- c(pheno_names, col_name)
}

out_file   <- file.path(opt$output_dir, "null_sim_noise.tsv")
plink_file <- file.path(opt$output_dir, "null_sim_noise_phenotype_plink2.txt")
list_file  <- file.path(opt$output_dir, "null_sim_noise_phenotype_list.txt")
fwrite(out, out_file, sep = "\t")
## This project's standard PLINK2 multi-phenotype format: `#FID`, IID,
## then phenotype columns (see e.g.
## ../run_simulation_sgmt_h2causal_sweep.R's own "*_phenotype_plink2.txt"
## output for the same convention).
plink_pheno <- cbind(data.table(FID = fid_out), out)
setnames(plink_pheno, "FID", "#FID")
fwrite(plink_pheno, plink_file, sep = "\t")
writeLines(pheno_names, list_file)

message(sprintf("Done. %d phenotype column(s) written to %s (PLINK format: %s, list: %s)",
                length(pheno_names), out_file, plink_file, list_file))
