# MWAS false positives, recall, and share of causal metabolites among significant ones.
# Usage: Rscript 03-summarize-mwas.R SUMMARY_DIR [METADATA_DIR PREDICTED_METABOLITES]
#   SUMMARY_DIR            searched recursively for *_summary.xlsx (MetaboXcan reports)
#   METADATA_DIR           searched recursively for *_metadata.txt from the causal simulations
#   PREDICTED_METABOLITES  METABOLITE_FILE of config.sh: FID, IID, one column per metabolite
# Give only SUMMARY_DIR for simulations with no causal metabolites.
# Run 50/50 and 80/20 separately: their phenotype names are the same.
suppressPackageStartupMessages({library(readxl); library(data.table)})
a <- commandArgs(TRUE); if (!length(a) %in% c(1, 3)) stop("Expected 1 or 3 arguments; see the header")
THRESHOLD <- 0.05 / 580; MIN_R <- 0.2

# The MWAS sheet was called "metaboxcan" in earlier versions
read_mwas <- \(f) as.data.table(read_excel(f, intersect(c("MWAS", "metaboxcan"), excel_sheets(f))[1]))[, .(metabolite, pvalue)]
files <- list.files(a[1], "_summary\\.xlsx$", recursive = TRUE, full.names = TRUE)
names(files) <- sub("^(null|alt)\\.", "", sub("_summary\\.xlsx$", "", basename(files)))
if (!length(files) || anyDuplicated(names(files))) stop("No summary files, or repeated phenotype names")
p <- rbindlist(lapply(files, read_mwas), idcol = "pheno")
p[, hit := !is.na(pvalue) & pvalue < THRESHOLD]

if (length(a) == 1) {
  n <- p[, .(hits = sum(hit)), by = .(setting = sub("_?rep\\d+$", "", pheno), pheno)]
  print(n[, .(replicates = .N, with_false_positive = sum(hits > 0), false_positives = sum(hits)), by = setting])
  quit()
}

field <- \(l, k) sub(paste0(".*(^| )", k, "=([^ ]*).*"), "\\2", l)
l <- unlist(lapply(list.files(a[2], "_metadata\\.txt$", recursive = TRUE, full.names = TRUE), readLines, warn = FALSE))
l <- l[grepl(" metabolites=", l) & grepl("n_causal=", l)]
causal <- data.table(n_causal = as.integer(field(l, "n_causal")), n_genes = field(l, "n_genes"),
                     rep = field(l, "rep"), metabolite = strsplit(field(l, "metabolites"), ";"))
causal <- causal[, .(metabolite = unlist(metabolite)), by = .(n_causal, n_genes, rep)]
p[, `:=`(n_causal = as.integer(sub(".*_c(\\d+)_.*", "\\1", pheno)), n_genes = sub(".*_g([^_]+)_.*", "\\1", pheno),
         rep = sub(".*_rep(\\d+)$", "\\1", pheno))]
k <- c("n_causal", "n_genes", "rep")
p[, causal := FALSE][causal, on = c(k, "metabolite"), causal := TRUE]

R <- abs(cor(as.matrix(fread(a[3])[, -(1:2)])))
p[, linked := {s <- metabolite[causal]; apply(R[metabolite, s, drop = FALSE], 1, max) >= MIN_R}, by = k]
print(p[causal == TRUE, .(detected = sum(hit), causal = .N, percent = round(100 * mean(hit), 1)), keyby = n_causal])
cat(sprintf("Detected %d of %d causal metabolites in %d replicates\n", p[, sum(causal & hit)], p[, sum(causal)], uniqueN(p$pheno)))
cat(sprintf("Significant: %d; causal %d, correlated with a causal metabolite %d, neither %d\n", p[, sum(hit)],
            p[, sum(hit & causal)], p[, sum(hit & !causal & linked)], p[, sum(hit & !causal & !linked)]))
cat("Most significant metabolite is causal in", p[order(pvalue), .SD[1], by = k][, sum(causal)], "replicates\n")
