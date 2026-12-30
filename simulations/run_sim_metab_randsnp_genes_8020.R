## Simulation with a REAL causal-metabolite effect (NOT a null simulation,
## unlike every other script in this folder -- this is the "alternative"
## companion to ../run_null_sim_randsnp_genes.R, adding back a genuine
## metabolite -> phenotype path on top of the same random-SNP +
## random-gene background):
##
##   Y = scale(M_R[, causal] %*% mu)              * sqrt(h2_mu)
##     + scale(X %*% gamma)                       * sqrt(h2_snp)
##     + scale(G_selected %*% beta_selected)      * sqrt(h2_gene)
##     + scale(epsilon)                           * sqrt(1 - h2_mu - h2_snp - h2_gene)
##
## M_R (one column per metabolite in --metabolite-file) is built exactly
## as in ../run_simulation_sgmt_genecombo.R's "sgmt" (D-framework) model,
## but with the (gene, metabolite) variance split FIXED at 0.8/0.2 instead
## of that script's 3-way sweep:
##   M_R[, j] = scale(gene_signal[, j]) * sqrt(0.8) + scale(M[, j]) * sqrt(0.2)
##   gene_signal[, j] = T[, assoc_genes(j)] %*% phi[assoc_genes(j), j]
##   phi  = sign(mean_zscore) * qnorm(pmax(pvalue, 1e-300)/2, lower.tail = FALSE)
##          (M-TWAS ACAT p-value turned back into a signed z-score magnitude
##          -- see ../run_simulation_sgmt_genecombo.R's header for why this
##          particular qnorm() form stays numerically finite at p = 0)
##   M[, j] = the metabolite's own predicted-expression/genetic score
##            (--metabolite-file, e.g. a MetSIM-style predicted-metabolite
##            matrix: X %*% delta, already pre-computed upstream of this
##            script, NOT recomputed here)
##   T      = predicted gene expression (--expression-file, same matrix as
##            --expression-file elsewhere in this folder)
##   assoc_genes(j), phi = from --gene-metabolite-file (gene, Metabolite,
##            mean_zscore, pvalue columns; same format as
##            gene2metabo-softimpute-acat_sig.txt)
## Metabolites with NO usable associated gene (phi identically 0 for every
## gene) are excluded from the causal-metabolite sampling pool below --
## their M_R would otherwise carry less than the full target (0.8, 0.2)
## variance split (see ../run_simulation_sgmt_genecombo.R's matching note).
##
## --n-causal is a comma-separated SWEEP (default "20,50,100,200"): the
## number of metabolites made causal. Each (replicate, n_causal) cell
## draws its OWN fresh random causal-metabolite set and its own mu ~
## N(0, 1) -- deliberately resampled per cell, not nested/shared across
## --n-causal values, per ../R/simulate_sweep.R's sim_sweep_cell()
## rationale (detectability depends heavily on WHICH metabolites are
## causal, so a representative average needs fresh draws, not one
## architecture reused at every sweep value). A --n-causal value larger
## than the usable metabolite pool is skipped with a warning.
##
## G_selected (the independent random-gene background) is drawn from every
## gene in --expression-file EXCEPT the genes actually used in any of
## THIS cell's causal metabolites' gene_signal (assoc_genes(j) for j in
## the causal set) -- i.e. a gene's effect can never enter Y through both
## the metabolite path and the independent gene path at once, which would
## otherwise conflate the two signal sources. This exclusion set is
## therefore specific to each (replicate, n_causal) cell (it depends on
## which metabolites got drawn causal), so --n-genes' "too large" check
## (like --n-causal's) can't be done once up front -- it's evaluated fresh
## for every cell and skipped with a warning when it doesn't fit, same
## message style as elsewhere. beta_selected ~ N(0, 1) per selected gene
## (fully synthetic, same rationale as ../run_null_sim_randsnp_genes.R).
## --n-genes supports "all" (every eligible, i.e. non-excluded, gene).
##
## Reuse across sweeps, from least to most specific (same principle as
## ../run_null_sim_randsnp_twas.R and ../run_null_sim_randsnp_genes.R --
## never redraw a signal that doesn't depend on the sweep dimension being
## varied):
##   - X %*% gamma: once per REPLICATE, reused across every --n-causal and
##     --n-genes value (independent of both).
##   - causal-metabolite set, mu, and M_R[, causal] %*% mu: once per
##     (replicate, n_causal) CELL, reused across every --n-genes value
##     (--n-genes only affects the independent gene term, not this one).
##   - G_selected, beta_selected, and its signal: fresh for every
##     (replicate, n_causal, n_genes) combination (the exclusion set
##     itself is already cell-specific, so there's no broader reuse
##     available here).
##
## Genotype is read once via genio::read_plink() -- genio's read_bed()
## always reads the full .bed into memory regardless of any SNP subsetting
## argument. The X %*% gamma multiplication is done in row-chunks
## (--chunk-rows SNPs at a time), same as every other script here.
##
## The phenotype column is named
## "metabgenes_h<x>_c<n_causal>_g<n_genes>_rep<k>", x =
## round((h2_mu + h2_snp + h2_gene) * 10), n_genes is the literal sweep
## label ("1", "10", "50", or "all"), k = replicate index.
##
## Output (in <output_dir>; <pct> = round((h2_mu + h2_snp + h2_gene) * 100),
## e.g. defaults 0.1 + 0.05 + 0.05 -> pct=20; <x> = ... * 10 -> 2):
##   - metab_randsnp_genes_h2_<pct>.tsv: IID, then one column per
##     (n_causal, n_genes, replicate) combination
##   - metab_randsnp_genes_h<x>_phenotype_plink2.txt: the same phenotypes,
##     in this project's standard PLINK2 multi-phenotype format (`#FID`,
##     IID, then every phenotype column)
##   - metab_randsnp_genes_h2_<pct>_phenotype_list.txt: those column
##     names, one per line
##   - metab_randsnp_genes_h2_<pct>_metadata.txt: one line per (n_causal,
##     n_genes, replicate) -- causal metabolites + mu, excluded/selected
##     genes, achieved mu/snp/gene/total/noise ratios, plus
##     n_snps/n_metabolites_available/seed
##
## Usage:
##   Rscript run_sim_metab_randsnp_genes_8020.R \
##     --plink-prefix <prefix> \
##     --expression-file <predicted_expression.txt> \
##     --metabolite-file <predicted_metabolites.txt> \
##     --gene-metabolite-file <gene2metabo_sig.txt> \
##     --output-dir <dir> \
##     [--h2-mu <0-1, default 0.1>] [--h2-snp <0-1, default 0.05>] [--h2-gene <0-1, default 0.05>] \
##     [--n-causal <comma-separated, default "20,50,100,200">] \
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
  make_option("--metabolite-file", type = "character", dest = "metabolite_file", default = NULL,
              help = "Predicted metabolite matrix (X %*% delta): FID, IID, then one column per metabolite"),
  make_option("--gene-metabolite-file", type = "character", dest = "gene_metabolite_file", default = NULL,
              help = "M-TWAS significant gene-metabolite pairs (gene, Metabolite, mean_zscore, pvalue columns)"),
  make_option("--output-dir", type = "character", dest = "output_dir", default = NULL,
              help = "Output directory for the simulated phenotypes + metadata"),
  make_option("--h2-mu", type = "double", dest = "h2_mu", default = 0.1,
              help = "Variance explained by the causal metabolites [default %default]"),
  make_option("--h2-snp", type = "double", dest = "h2_snp", default = 0.05,
              help = "Variance explained by the random-SNP background [default %default]"),
  make_option("--h2-gene", type = "double", dest = "h2_gene", default = 0.05,
              help = "Variance explained by the independent randomly selected genes [default %default]"),
  make_option("--n-causal", type = "character", dest = "n_causal", default = "20,50,100,200",
              help = "Comma-separated sweep of the number of causal metabolites [default %default]"),
  make_option("--n-genes", type = "character", dest = "n_genes", default = "1,10,50,all",
              help = "Comma-separated sweep of how many independent random genes to select per cell; 'all' uses every eligible (non-excluded) gene [default %default]"),
  make_option("--n-replicates", type = "integer", dest = "n_replicates", default = 1,
              help = "Number of independent replicates (fresh gamma, causal-metabolite set, gene selection, and noise each) [default %default]"),
  make_option("--chunk-rows", type = "integer", dest = "chunk_rows", default = 20000,
              help = "SNP rows per chunk for the genotype x gamma multiplication [default %default]"),
  make_option("--seed", type = "integer", dest = "seed", default = 20261215,
              help = "RNG seed [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

for (nm in c("h2_mu", "h2_snp", "h2_gene")) {
  if (opt[[nm]] < 0 || opt[[nm]] > 1) stop(sprintf("--%s must be in [0, 1], got %s", gsub("_", "-", nm), opt[[nm]]))
}
h2_sum <- opt$h2_mu + opt$h2_snp + opt$h2_gene
if (h2_sum > 1) {
  stop(sprintf("--h2-mu + --h2-snp + --h2-gene must be <= 1, got %.4f + %.4f + %.4f = %.4f",
               opt$h2_mu, opt$h2_snp, opt$h2_gene, h2_sum))
}
if (opt$n_replicates < 1) stop("--n-replicates must be >= 1")

required <- c("plink_prefix", "expression_file", "metabolite_file", "gene_metabolite_file", "output_dir")
missing_opts <- required[vapply(opt[required], is.null, logical(1))]
if (length(missing_opts) > 0) {
  stop(sprintf(
    "Missing required argument(s): %s\nUsage: Rscript run_sim_metab_randsnp_genes_8020.R --plink-prefix <prefix> --expression-file <file> --metabolite-file <file> --gene-metabolite-file <file> --output-dir <dir>",
    paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", ")
  ))
}

plink_prefix         <- opt$plink_prefix
expression_file      <- opt$expression_file
metabolite_file      <- opt$metabolite_file
gene_metabolite_file <- opt$gene_metabolite_file
output_dir           <- opt$output_dir
h2_mu    <- opt$h2_mu
h2_snp   <- opt$h2_snp
h2_gene  <- opt$h2_gene
h2_noise <- 1 - h2_sum
h2_x10   <- round(h2_sum * 10)  # phenotype-column naming convention
CHUNK_ROWS <- opt$chunk_rows
GENE_METAB_VAR_SHARE <- 0.8  # fixed 0.8/0.2 split inside M_R, per the header note
SNP_METAB_VAR_SHARE <- 1 - GENE_METAB_VAR_SHARE

n_causal_sweep <- suppressWarnings(as.integer(trimws(strsplit(opt$n_causal, ",")[[1]])))
if (anyNA(n_causal_sweep) || length(n_causal_sweep) == 0 || any(n_causal_sweep < 1)) {
  stop(sprintf("Could not parse --n-causal '%s' as a comma-separated list of positive integers", opt$n_causal))
}
n_causal_sweep <- sort(unique(n_causal_sweep))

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

message(sprintf("h2_mu = %.4f, h2_snp = %.4f, h2_gene = %.4f, noise = %.4f, n_replicates = %d, seed = %d",
                h2_mu, h2_snp, h2_gene, h2_noise, opt$n_replicates, opt$seed))
message(sprintf("n_causal sweep: %s", paste(n_causal_sweep, collapse = ", ")))
message(sprintf("n_genes sweep: %s", paste(n_genes_sweep, collapse = ", ")))

## --- Load genotype (see header note: genio always reads the full .bed) ---
message("=== Loading genotype via genio::read_plink() ===")
geno <- read_plink(plink_prefix)
X   <- geno$X
fam <- geno$fam
n_snps <- nrow(X)
n_ind  <- ncol(X)
message(sprintf("Genotype: %d SNPs x %d individuals", n_snps, n_ind))

geno_sample_ids <- fam$id
geno_fid        <- fam$fam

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

scale_or_zero <- function(x) {
  s <- sd(x)
  if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric(scale(x))
}

## --- Load predicted gene expression T (every gene is eligible for the
## independent gene term; a subset of these also feed gene_signal below) ---
message("=== Loading predicted gene expression ===")
expr_header <- names(fread(expression_file, nrows = 0))
expr_id_cols <- intersect(c("FID", "IID"), expr_header)
if (length(expr_id_cols) == 0) stop(sprintf("Expression file %s has no FID/IID column(s).", expression_file))
expr_genes <- setdiff(expr_header, expr_id_cols)

expr <- fread(expression_file)
expr_iid_col <- if ("IID" %in% expr_id_cols) "IID" else expr_id_cols[1]
expr_sample_ids <- as.character(expr[[expr_iid_col]])
if (!identical(expr_sample_ids, geno_sample_ids)) {
  stop(sprintf(
    "Sample order mismatch between --plink-prefix (.fam, %d samples) and --expression-file (%d samples) -- this script assumes both are in the same order, like every other simulation driver here.",
    length(geno_sample_ids), length(expr_sample_ids)
  ))
}

G <- as.matrix(expr[, ..expr_genes])
for (j in seq_len(ncol(G))) {
  col <- G[, j]
  if (anyNA(col)) G[is.na(col), j] <- mean(col, na.rm = TRUE)
}
message(sprintf("%d genes available in the expression file", ncol(G)))

## --- Load predicted metabolite matrix M (X %*% delta, precomputed upstream) ---
message("=== Loading predicted metabolites ===")
metab_header <- names(fread(metabolite_file, nrows = 0))
metab_id_cols <- intersect(c("FID", "IID"), metab_header)
if (length(metab_id_cols) == 0) stop(sprintf("Metabolite file %s has no FID/IID column(s).", metabolite_file))
metab_cols <- setdiff(metab_header, metab_id_cols)
if (length(metab_cols) == 0) stop(sprintf("Metabolite file %s has no metabolite columns.", metabolite_file))

metab <- fread(metabolite_file)
metab_iid_col <- if ("IID" %in% metab_id_cols) "IID" else metab_id_cols[1]
metab_sample_ids <- as.character(metab[[metab_iid_col]])
if (!identical(metab_sample_ids, geno_sample_ids)) {
  stop(sprintf(
    "Sample order mismatch between --plink-prefix (.fam, %d samples) and --metabolite-file (%d samples) -- this script assumes both are in the same order, like every other simulation driver here.",
    length(geno_sample_ids), length(metab_sample_ids)
  ))
}
sample_ids_out <- geno_sample_ids
fid_out <- geno_fid

M <- as.matrix(metab[, ..metab_cols])
for (j in seq_len(ncol(M))) {
  col <- M[, j]
  if (anyNA(col)) M[is.na(col), j] <- mean(col, na.rm = TRUE)
}
message(sprintf("%d metabolites available in the metabolite file", ncol(M)))

## --- Column auto-detection for the gene-metabolite association file ---
GENE_CANDS   <- c("gene", "gene_id", "GENE", "GeneID", "ensembl_id", "ID")
METAB_CANDS  <- c("Metabolite", "metabolite", "metabolite_id", "metabo", "Metab", "METABOLITE", "CHEM_ID")
MEANZ_CANDS  <- c("mean_zscore", "meanz", "mean_z", "zscore", "Z", "ZSCORE")
PVAL_CANDS   <- c("pvalue", "p_value", "PVALUE", "pval", "P", "Pvalue")

pick_col <- function(dt, candidates, what, path) {
  idx <- match(tolower(candidates), tolower(names(dt)))
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) {
    stop(sprintf(
      "Could not find a %s column in %s (tried: %s). Actual columns: %s",
      what, path, paste(candidates, collapse = ", "), paste(names(dt), collapse = ", ")
    ))
  }
  names(dt)[idx[1]]
}

message("=== Loading gene-metabolite association file ===")
g2m_raw <- fread(gene_metabolite_file)
g2m_gene_col  <- pick_col(g2m_raw, GENE_CANDS, "gene id", gene_metabolite_file)
g2m_metab_col <- pick_col(g2m_raw, METAB_CANDS, "metabolite id", gene_metabolite_file)
g2m_meanz_col <- pick_col(g2m_raw, MEANZ_CANDS, "mean zscore", gene_metabolite_file)
g2m_pval_col  <- pick_col(g2m_raw, PVAL_CANDS, "pvalue", gene_metabolite_file)

g2m <- data.table(
  gene       = as.character(g2m_raw[[g2m_gene_col]]),
  Metabolite = as.character(g2m_raw[[g2m_metab_col]]),
  mean_zscore = as.numeric(g2m_raw[[g2m_meanz_col]]),
  pvalue     = as.numeric(g2m_raw[[g2m_pval_col]])
)

## Direct match only (no version-stripped fallback) -- same as
## ../run_simulation_sgmt_genecombo.R's own sig_avail filter; this file's
## gene IDs are expected to already match --expression-file's exactly.
sig_avail <- g2m[gene %in% colnames(G) & Metabolite %in% metab_cols]
message(sprintf(
  "%d / %d gene-metabolite pairs usable (gene has a predicted-expression model AND metabolite is in --metabolite-file)",
  nrow(sig_avail), nrow(g2m)
))
if (nrow(sig_avail) == 0) stop("No usable gene-metabolite pairs -- every metabolite's gene_signal would be identically 0.")

## Numerically stable p -> |z| conversion (see header note).
sig_avail[, phi := sign(mean_zscore) * qnorm(pmax(pvalue, 1e-300) / 2, lower.tail = FALSE)]

no_gene_metabs <- setdiff(metab_cols, unique(sig_avail$Metabolite))
message(sprintf(
  "%d / %d metabolites have >= 1 usable associated gene; %d have none -- excluded from the causal-metabolite sampling pool below",
  length(unique(sig_avail$Metabolite)), length(metab_cols), length(no_gene_metabs)
))

genes_used <- unique(sig_avail$gene)
W <- matrix(0, nrow = length(genes_used), ncol = length(metab_cols),
            dimnames = list(genes_used, metab_cols))
W[cbind(match(sig_avail$gene, genes_used), match(sig_avail$Metabolite, metab_cols))] <- sig_avail$phi

gene_signal_full <- G[, genes_used, drop = FALSE] %*% W
message(sprintf("gene_signal: %d samples x %d metabolites (via %d genes)", nrow(gene_signal_full), ncol(gene_signal_full), length(genes_used)))

## genes_used_by_metab[[metabolite]] = the genes with nonzero phi for that
## metabolite -- this is the per-metabolite exclusion set the independent
## gene term (G_selected) must avoid for any metabolite drawn causal.
genes_used_by_metab <- lapply(metab_cols, function(m) genes_used[W[, m] != 0])
names(genes_used_by_metab) <- metab_cols

## --- Build M_R (fixed 0.8/0.2 gene/metabolite variance split) ---
message("=== Building M_R (metabolite genetic-prediction + gene-expression signal) ===")
M_R <- matrix(0, nrow = n_ind, ncol = length(metab_cols), dimnames = list(sample_ids_out, metab_cols))
for (j in seq_len(length(metab_cols))) {
  M_R[, j] <- scale_or_zero(gene_signal_full[, j]) * sqrt(GENE_METAB_VAR_SHARE) +
    scale_or_zero(M[, j]) * sqrt(SNP_METAB_VAR_SHARE)
}

## Exclude the no-gene metabolites from the causal-sampling pool, same
## rationale as ../run_simulation_sgmt_genecombo.R.
causal_pool <- setdiff(metab_cols, no_gene_metabs)
M_R_pool <- M_R[, causal_pool, drop = FALSE]

too_large_causal <- n_causal_sweep[n_causal_sweep > length(causal_pool)]
if (length(too_large_causal) > 0) {
  warning(sprintf("--n-causal value(s) %s exceed the %d-metabolite usable pool -- skipping those",
                  paste(too_large_causal, collapse = ", "), length(causal_pool)))
}
n_causal_sweep <- n_causal_sweep[n_causal_sweep <= length(causal_pool)]
if (length(n_causal_sweep) == 0) stop("No --n-causal value fits within the usable metabolite pool.")

all_pheno <- data.table(IID = sample_ids_out)
pheno_names <- character(0)
meta_lines <- character(0)

for (k in seq_len(opt$n_replicates)) {
  gamma <- rnorm(n_snps)
  snp_signal <- compute_snp_signal(gamma)
  snp_component <- scale_or_zero(snp_signal) * sqrt(h2_snp)

  for (n_causal in n_causal_sweep) {
    causal_idx <- sample(causal_pool, n_causal)
    mu <- rnorm(n_causal)
    metabolite_signal <- as.numeric(M_R_pool[, causal_idx, drop = FALSE] %*% mu)
    metabolite_component <- scale_or_zero(metabolite_signal) * sqrt(h2_mu)

    ## Genes already "spent" on this cell's causal metabolites, via their
    ## gene_signal -- never eligible for the independent gene term below.
    excluded_genes <- unique(unlist(genes_used_by_metab[causal_idx], use.names = FALSE))
    eligible_genes <- setdiff(colnames(G), excluded_genes)

    for (n_genes_label in n_genes_sweep) {
      n_target <- if (n_genes_label == "all") length(eligible_genes) else as.integer(n_genes_label)
      if (n_target > length(eligible_genes)) {
        warning(sprintf(
          "rep=%d, n_causal=%d: --n-genes=%s exceeds the %d-gene eligible pool (after excluding %d genes already used by the causal metabolites) -- skipping",
          k, n_causal, n_genes_label, length(eligible_genes), length(excluded_genes)
        ))
        next
      }
      selected <- if (n_genes_label == "all") eligible_genes else sample(eligible_genes, n_target)
      stopifnot(length(intersect(selected, excluded_genes)) == 0)  ## never share a gene with the causal metabolites' own gene_signal

      beta <- rnorm(length(selected))
      gene_term_signal <- as.numeric(G[, selected, drop = FALSE] %*% beta)
      gene_term_component <- scale_or_zero(gene_term_signal) * sqrt(h2_gene)

      noise_component <- scale_or_zero(rnorm(n_ind)) * sqrt(h2_noise)
      y <- metabolite_component + snp_component + gene_term_component + noise_component

      achieved_mu_ratio     <- var(metabolite_component) / var(y)
      achieved_snp_ratio    <- var(snp_component) / var(y)
      achieved_gene_ratio   <- var(gene_term_component) / var(y)
      achieved_signal_ratio <- var(metabolite_component + snp_component + gene_term_component) / var(y)
      achieved_noise_ratio  <- var(noise_component) / var(y)

      col_name <- sprintf("metabgenes_h%d_c%d_g%s_rep%d", h2_x10, n_causal, n_genes_label, k)
      all_pheno[[col_name]] <- y
      pheno_names <- c(pheno_names, col_name)
      meta_lines <- c(meta_lines, sprintf(
        "n_causal=%d n_genes=%s rep=%d metabolites=%s mu=%s excluded_genes=%s genes=%s achieved_mu_ratio=%.4f achieved_snp_ratio=%.4f achieved_gene_ratio=%.4f achieved_signal_ratio=%.4f achieved_noise_ratio=%.4f",
        n_causal, n_genes_label, k,
        paste(causal_idx, collapse = ";"), paste(signif(mu, 6), collapse = ";"),
        paste(excluded_genes, collapse = ";"), paste(selected, collapse = ";"),
        achieved_mu_ratio, achieved_snp_ratio, achieved_gene_ratio, achieved_signal_ratio, achieved_noise_ratio
      ))

      message(sprintf(
        "n_causal=%d, n_genes=%s, rep=%d: achieved mu ratio = %.4f, snp ratio = %.4f, gene ratio = %.4f, total signal ratio = %.4f, noise ratio = %.4f (target mu=%.4f, snp=%.4f, gene=%.4f, noise=%.4f)",
        n_causal, n_genes_label, k, achieved_mu_ratio, achieved_snp_ratio, achieved_gene_ratio, achieved_signal_ratio, achieved_noise_ratio,
        h2_mu, h2_snp, h2_gene, h2_noise
      ))
    }
  }
}

h2_pct <- round(h2_sum * 100)
out_file   <- file.path(output_dir, sprintf("metab_randsnp_genes_h2_%d.tsv", h2_pct))
plink_file <- file.path(output_dir, sprintf("metab_randsnp_genes_h%d_phenotype_plink2.txt", h2_x10))
list_file  <- file.path(output_dir, sprintf("metab_randsnp_genes_h2_%d_phenotype_list.txt", h2_pct))
meta_file  <- file.path(output_dir, sprintf("metab_randsnp_genes_h2_%d_metadata.txt", h2_pct))

fwrite(all_pheno, out_file, sep = "\t")
plink_pheno <- cbind(data.table(FID = fid_out), all_pheno)
setnames(plink_pheno, "FID", "#FID")
fwrite(plink_pheno, plink_file, sep = "\t")
writeLines(pheno_names, list_file)
writeLines(c(
  sprintf("n_snps=%d", n_snps),
  sprintf("n_individuals=%d", n_ind),
  sprintf("n_genes_available=%d", ncol(G)),
  sprintf("n_metabolites_available=%d", ncol(M)),
  sprintf("n_metabolites_usable=%d", length(causal_pool)),
  sprintf("h2_mu_target=%.4f", h2_mu),
  sprintf("h2_snp_target=%.4f", h2_snp),
  sprintf("h2_gene_target=%.4f", h2_gene),
  sprintf("h2_noise_target=%.4f", h2_noise),
  sprintf("gene_metab_var_share=%.2f", GENE_METAB_VAR_SHARE),
  sprintf("n_causal_sweep=%s", paste(n_causal_sweep, collapse = ",")),
  sprintf("n_genes_sweep=%s", paste(n_genes_sweep, collapse = ",")),
  sprintf("seed=%d", opt$seed),
  meta_lines
), meta_file)

message(sprintf("Done. %d phenotype column(s) written to %s (PLINK format: %s, list: %s, metadata: %s)",
                length(pheno_names), out_file, plink_file, list_file, meta_file))
