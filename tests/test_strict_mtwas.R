# Tests for bin/strict_mtwas.R on small made-up data. Run from the repository folder: Rscript tests/test_strict_mtwas.R
source("bin/strict_mtwas.R")
n_ok <- 0; check <- function(label, ok) { if (!isTRUE(ok)) stop("FAILED: ", label, call. = FALSE); n_ok <<- n_ok + 1; cat("ok  ", label, "\n") }
error <- function(x) tryCatch({ x; "" }, error = conditionMessage)
links <- data.table(gene = c("ENSG01.5", "ENSG02.1", "ENSG03.2", "ENSG04.1"), Metabolite = c("C1", "C1", "C2", "C2"), metabolite_index = 1:4, pvalue = c(1e-12, 1e-7, 0, NA))
net <- data.table(source = c("ENSG01", "C1", "C2", "ENSG01", "C1", "ENSG04"), target = c("C1", "ENSG02", "ENSG03", "ENSG02", "C2", "C2"), score = c(.9, .8, .7, .6, .5, .4))

check("the threshold is 0.05/(21,625 x 1,391)", isTRUE(all.equal(strict_threshold(), 1.66222e-9, tolerance = 1e-5)))
x <- strict_mtwas(links, net)
check("only strict associations are kept", identical(x$links$gene, c("ENSG01.5", "ENSG03.2")))
check("all columns are kept", identical(names(x$links), names(links)) && identical(names(x$network), names(net)))
check("other gene-metabolite edges are removed, in either direction", identical(x$network$score, c(.9, .7, .6, .5)))
check("gene-gene and metabolite-metabolite edges stay", x$network[(source == "ENSG01" & target == "ENSG02") | (source == "C1" & target == "C2"), .N] == 2)
check("counts", identical(unname(x$n), c(4L, 2L, 4L, 2L)))
check("a p value equal to the threshold is not significant", nrow(strict_mtwas(links, net, 1e-12)$links) == 1)
check("both link-file column names work", nrow(strict_mtwas(setnames(copy(links), "Metabolite", "metabo"), net)$links) == 2)
check("files that do not match give an error", grepl("belong together", error(strict_mtwas(copy(links)[, Metabolite := paste0("X", Metabolite)], net))))
check("a missing column gives an error", grepl("needs the columns", error(strict_mtwas(links[, .(gene, Metabolite)], net))))
cat(n_ok, "checks passed\n")
