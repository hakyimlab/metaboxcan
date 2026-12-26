#! /usr/bin/env Rscript
# MetaboXcan summary figure: TWAS, MWAS and M-TWAS results for one trait, drawn together with the
# correlations between the predicted levels of the genes and metabolites involved.
#
# Command line: summary_figure.R --help
# From R:       source("bin/summary_figure.R"); res <- summary_figure(...); res$plot
#
# Panels: a) TWAS p values, b) metabolite-metabolite correlation, c) MWAS p values,
#         d) M-TWAS links (outlines) on the gene-metabolite correlation, e) gene-gene correlation.
suppressMessages({library(data.table); library(ggplot2); library(RSQLite)})

BLUE <- "#257de0"; ORANGE <- "#f47230"; GREY <- "#c9c9c9"; INK <- "#191919"; SUB <- "#666666"
P_FLOOR <- 1e-30   # smaller p values are drawn at this value

r_color <- function(r) {   # |r| from 0 to 1, white to purple; grey if not available
  col <- rep("#e3e3e3", length(r)); ok <- !is.na(r)
  if (any(ok)) col[ok] <- rgb(colorRamp(c("#f7f7f7", "#b9a3d6", "#4a2583"))(pmin(abs(r[ok]), 1)), maxColorValue = 255)
  col
}

need_columns <- function(d, columns, what) {
  absent <- setdiff(columns, names(d))
  if (length(absent)) stop(what, " has no column: ", paste(absent, collapse = ", "), call. = FALSE)
  d
}

# Correlations among the selected genes and metabolites, from the SQLite file
read_correlations <- function(db, genes, metabolites) {
  if (!file.exists(db)) stop("Correlation file not found: ", db, call. = FALSE)
  con <- dbConnect(SQLite(), db, flags = SQLITE_RO); on.exit(dbDisconnect(con))
  G <- as.data.table(dbReadTable(con, "genes"))[gene %in% genes]
  M <- as.data.table(dbReadTable(con, "metabolites"))[metabolite %in% metabolites]
  tissue <- dbReadTable(con, "tissues"); tissue <- setNames(tissue$tissue, tissue$tissue_id)
  g <- paste(G$gene_id, collapse = ","); m <- paste(M$metabolite_id, collapse = ",")
  query <- function(...) as.data.table(dbGetQuery(con, sprintf(...)))
  gg <- query("SELECT * FROM gene_gene WHERE gene1_id IN (%s) AND gene2_id IN (%s)", g, g)
  gm <- query("SELECT * FROM gene_metabolite WHERE metabolite_id IN (%s) AND gene_id IN (%s)", m, g)
  mm <- query("SELECT * FROM metabolite_metabolite WHERE metabolite1_id IN (%s) AND metabolite2_id IN (%s)", m, m)
  gene <- function(i) G$gene[match(i, G$gene_id)]; met <- function(i) M$metabolite[match(i, M$metabolite_id)]
  tis <- function(i) unname(tissue[as.character(i)])
  list(genes = G$gene, metabolites = M$metabolite,
       gene_gene = gg[, .(gene1 = gene(gene1_id), gene2 = gene(gene2_id), r, tissue1 = tis(tissue1_id), tissue2 = tis(tissue2_id))],
       gene_metabolite = gm[, .(metabolite = met(metabolite_id), gene = gene(gene_id), r, tissue = tis(tissue_id))],
       metabolite_metabolite = mm[, .(metabolite1 = met(metabolite1_id), metabolite2 = met(metabolite2_id), r)])
}

# Choose what to show. Metabolites: significant in MWAS (Bonferroni), or the top n_top if none is.
# Genes: with an M-TWAS link to those metabolites, significant in TWAS, or requested in extra_genes.
select_results <- function(twas, mwas, links, annotation, metabolite_map, extra_genes, max_metabolites, max_genes, n_top, alpha) {
  notes <- character()
  need_columns(twas, c("gene", "gene_name", "pvalue"), "The S-MultiXcan file"); need_columns(mwas, c("gene", "pvalue"), "The S-MetaboXcan file")
  if (!"metabo" %in% names(links) && "Metabolite" %in% names(links)) setnames(links, "Metabolite", "metabo")   # both names are in use
  need_columns(links, c("gene", "metabo"), "The gene-metabolite association file")
  need_columns(annotation, c("gene_id", "chr", "start", "end"), "The gene annotation file")
  cut_twas <- alpha/nrow(twas); mwas <- mwas[!is.na(pvalue)]; cut_mwas <- alpha/nrow(mwas)   # same tests as the report
  m <- unique(mwas[, .(metabolite = gene, name = gene, p = pvalue)][order(p)], by = "metabolite")
  if (!is.null(metabolite_map)) {
    need_columns(metabolite_map, c("Metabolite.ID", "Biochemical.name"), "The metabolite map")
    k <- metabolite_map$Biochemical.name[match(m$metabolite, metabolite_map$Metabolite.ID)]; m[!is.na(k) & k != "", name := k[!is.na(k) & k != ""]]
  }
  m[, significant := p < cut_mwas]; n_sig <- sum(m$significant)
  if (n_sig == 0) { m <- head(m, n_top); notes <- c(notes, sprintf("No metabolite was significant in MWAS; the %d with the smallest p values are shown.", nrow(m)))
  } else { m <- m[significant == TRUE]
    if (n_sig > max_metabolites) { m <- head(m, max_metabolites); notes <- c(notes, sprintf("%d of %d significant metabolites are shown (smallest p values).", max_metabolites, n_sig)) } }
  L <- unique(links[metabo %in% m$metabolite, .(metabolite = metabo, gene)])
  g <- unique(twas[, .(gene, gene_name, p = pvalue)][order(p)], by = "gene")
  g[, `:=`(significant = !is.na(p) & p < cut_twas, extra = gene %in% extra_genes | gene_name %in% extra_genes)]
  absent <- extra_genes[!extra_genes %in% c(g$gene, g$gene_name)]
  if (length(absent)) warning("Not in the TWAS results: ", paste(absent, collapse = ", "), call. = FALSE)
  no_twas <- setdiff(L$gene, g$gene)
  if (length(no_twas)) notes <- c(notes, sprintf("%d gene(s) with an M-TWAS link have no TWAS result and are not shown.", length(no_twas)))
  s <- g[significant | extra | gene %in% L$gene]
  if (nrow(s) == 0) { s <- head(g[!is.na(p)], n_top); notes <- c(notes, sprintf("No gene was significant in TWAS or linked to these metabolites; the %d with the smallest p values are shown.", nrow(s))) }
  a <- match(s$gene, annotation$gene_id); s[, `:=`(chr = sub("^chr", "", annotation$chr[a]), start = annotation$start[a], end = annotation$end[a])]
  if (anyNA(s$start)) { notes <- c(notes, sprintf("%d gene(s) without a position are not shown.", sum(is.na(s$start)))); s <- s[!is.na(start)] }
  if (nrow(s) == 0) stop("No gene to show: none of the selected genes is in the gene annotation file", call. = FALSE)
  s <- s[order(!extra, !(significant & gene %in% L$gene), !significant, p)]; s[, shown := seq_len(.N) <= max_genes]
  if (any(!s$shown)) notes <- c(notes, sprintf("%d of %d genes are shown. Order: requested, significant in TWAS and linked, other significant, other linked; then by TWAS p value.", max_genes, nrow(s)))
  list(metabolites = m, genes = s[shown == TRUE][, shown := NULL], omitted_genes = s[shown == FALSE][, shown := NULL], links = L, cut_twas = cut_twas, cut_mwas = cut_mwas, notes = notes)
}

# twas: S-MultiXcan table; mwas: S-MetaboXcan table; links: gene2metabo table; annotation: gene_id, chr, start, end;
# metabolite_map: curated_metabolite_map (names) or NULL; correlation_db: path. Returns the plot, its size in inches and the tables.
summary_figure <- function(twas, mwas, links, annotation, metabolite_map = NULL, correlation_db, trait = "trait",
                           extra_genes = character(), max_metabolites = 25, max_genes = 100, n_top = 5, alpha = .05) {
  tabs <- lapply(list(twas, mwas, links, annotation), function(d) copy(as.data.table(d)))
  if (!is.null(metabolite_map)) metabolite_map <- as.data.table(metabolite_map)
  sel <- select_results(tabs[[1]], tabs[[2]], tabs[[3]], tabs[[4]], metabolite_map, extra_genes, max_metabolites, max_genes, n_top, alpha)
  m <- sel$metabolites; g <- sel$genes; cor <- read_correlations(correlation_db, g$gene, m$metabolite); n <- nrow(m)

  # metabolites: average linkage on 1 - |r|, groups cut at |r| = 0.5, groups ordered by their smallest p value
  R <- matrix(NA_real_, n, n, dimnames = list(m$metabolite, m$metabolite)); mm <- cor$metabolite_metabolite
  R[cbind(mm$metabolite1, mm$metabolite2)] <- mm$r; R[cbind(mm$metabolite2, mm$metabolite1)] <- mm$r; diag(R) <- 1
  if (n > 1) { h <- hclust(as.dist(1 - ifelse(is.na(R), 0, abs(R))), "average"); m[, `:=`(group = cutree(h, h = .5), leaf = match(seq_len(n), h$order))]
  } else m[, `:=`(group = 1L, leaf = 1L)]
  m[, best := min(p), by = group]; m <- m[order(best, group, leaf)][, `:=`(row = .I, group = rleid(group))][, c("best", "leaf") := NULL]
  # genes: genome order, loci split where starts are more than 1.5 Mb apart
  g[, k := match(chr, c(1:22, "X", "Y"), nomatch = 99L)]; g <- g[order(k, chr, start)]
  g[, locus := cumsum(chr != shift(chr, fill = "") | start - shift(start, fill = 0) > 1.5e6)]; g[, `:=`(k = NULL, col = .I + .7*(locus - 1) - .4)]
  gm <- CJ(metabolite = m$metabolite, gene = g$gene, sorted = FALSE); gm <- merge(gm, cor$gene_metabolite, by = c("metabolite", "gene"), all.x = TRUE, sort = FALSE)
  gm[, `:=`(available = metabolite %in% cor$metabolites & gene %in% cor$genes, linked = paste(metabolite, gene) %in% paste(sel$links$metabolite, sel$links$gene))]
  gm[, `:=`(row = m$row[match(metabolite, m$metabolite)], col = g$col[match(gene, g$gene)])]
  gg <- cor$gene_gene[, `:=`(c1 = g$col[match(gene1, g$gene)], c2 = g$col[match(gene2, g$gene)])]
  no_cor <- c(setdiff(m$metabolite, cor$metabolites), setdiff(g$gene, cor$genes))
  if (length(no_cor)) sel$notes <- c(sel$notes, sprintf("%d gene(s) or metabolite(s) are not in the correlation file (grey cells).", length(no_cor)))

  # layout: one canvas, 1 unit = 1 inch, y increases upward, y = 0 at the top of the heatmap
  u <- .128; rh <- .29; bar_w <- 1.05; hT <- 1.35; pt <- function(x) x/.pt
  m[, label := ifelse(nchar(name) > 45, paste0(substr(name, 1, 42), "..."), name)]
  wL <- n*rh/2 + .1; wN <- max(nchar(m$label))*.075 + .15; xQ <- wL + wN; x0 <- xQ + bar_w + .15; GW <- (max(g$col) + .6)*u
  X <- function(col) x0 + col*u; Y <- function(row) -(row - .5)*rh; yb <- -n*rh; lg <- function(p) -log10(pmax(p, P_FLOOR))
  yT <- .75; topT <- max(lg(g$p), lg(sel$cut_twas), na.rm = TRUE)*1.05; topM <- max(lg(m$p), lg(sel$cut_mwas))*1.08
  name_h <- max(nchar(g$gene_name))*.062 + .12; yG <- yb - name_h - .12; depth <- if (nrow(gg)) max(gg$c2 - gg$c1, gg$c1 - gg$c2)/2*u + u/2 else 0
  yE <- min(yG - depth - .3, yb - 1.75); L <- list(); add <- function(...) L <<- c(L, list(...))
  txt <- function(x, y, label, size = 7.5, ...) annotate("text", x = x, y = y, label = label, size = pt(size), ...)
  head_ <- function(x, y, label) txt(x, y, label, 10, fontface = "bold", hjust = 0, colour = INK)
  rects <- function(d, ...) geom_rect(aes(xmin = x1, xmax = x2, ymin = y1, ymax = y2, fill = fill), data = d, inherit.aes = FALSE, ...)
  diamonds <- function(x, y, hx, hy, fill) geom_polygon(aes(x, y, group = id, fill = fill), colour = "#dddddd", linewidth = .15, inherit.aes = FALSE,
    data = data.table(id = rep(seq_along(x), each = 4), x = rep(x, each = 4) + c(-hx, 0, hx, 0), y = rep(y, each = 4) + c(0, hy, 0, -hy), fill = rep(fill, each = 4)))

  # a) TWAS
  loci <- g[, .(x1 = X(min(col) - .55), x2 = X(max(col) + .55), y1 = yT, y2 = yT + hT, fill = "#f3f3f3"), by = locus]
  tick <- pretty(c(0, topT), 4); tick <- tick[tick <= topT]; yc <- yT + lg(sel$cut_twas)/topT*hT
  add(rects(loci), rects(g[!is.na(p), .(x1 = X(col - .34), x2 = X(col + .34), y1 = yT, y2 = yT + lg(p)/topT*hT, fill = ifelse(significant, ORANGE, GREY))]),
      txt(x0 - .06, yT + tick/topT*hT, tick, 8, hjust = 1), txt(x0 - .38, yT + hT/2, "-log10 p", 8.5, angle = 90),
      annotate("segment", x = x0, xend = x0 + GW, y = yc, yend = yc, linetype = 2, colour = SUB, linewidth = .4),
      txt(x0 + .02, yc + .06, "Bonferroni", 7, hjust = 0, colour = SUB), head_(x0, yT + hT + .14, paste("a  TWAS: gene to", trait)))
  # b) metabolite correlation
  if (n > 1) {
    b <- as.data.table(t(combn(n, 2))); b[, r := R[cbind(m$metabolite[V1], m$metabolite[V2])]]; b[, `:=`(x = wL - (V2 - V1)*rh/2, y = Y((V1 + V2)/2), a = abs(r))]
    b[, label := fifelse(is.na(r) | a < .1, "", paste0(ifelse(r > 0, "+", "-"), ifelse(a >= .3, sub("^0", "", sprintf("%.2f", a)), "")))]
    add(diamonds(b$x, b$y, rh/2, rh/2, r_color(b$r)), txt(b$x, b$y, b$label, 5, colour = ifelse(!is.na(b$a) & b$a > .55, "white", INK)))
  }
  add(head_(.02, .45, "b  Metabolite correlation"), txt(xQ - .1, Y(m$row), m$label, 8.5, hjust = 1, fontface = ifelse(m$significant, "bold", "plain")))
  # c) MWAS, bars grow to the left
  xm <- function(v) xQ + bar_w - v/topM*bar_w; tm <- pretty(c(0, topM), 2); tm <- tm[tm <= topM]
  add(rects(m[, .(x1 = xm(lg(p)), x2 = xQ + bar_w, y1 = Y(row) - .3*rh, y2 = Y(row) + .3*rh, fill = ifelse(significant, BLUE, GREY))]),
      annotate("segment", x = xm(lg(sel$cut_mwas)), xend = xm(lg(sel$cut_mwas)), y = .1, yend = yb, linetype = 2, colour = SUB, linewidth = .4),
      txt(xm(tm), yb - .1, tm, 8), txt(xQ + bar_w/2, yb - .27, "-log10 p", 8.5), head_(xQ, .45, "c  MWAS"))
  # d) gene-metabolite correlation and M-TWAS links
  far <- gm$available & is.na(gm$r); gm[, within_5Mb := fifelse(available, !is.na(r), NA)]
  add(geom_rect(aes(xmin = X(col - .5), xmax = X(col + .5), ymin = Y(row) - rh/2, ymax = Y(row) + rh/2, fill = fill, colour = edge), linewidth = .25, inherit.aes = FALSE,
                data = gm[, .(col, row, fill = ifelse(far, "white", r_color(r)), edge = ifelse(far, "#eeeeee", "white"))]))
  if (any(gm$linked)) add(geom_rect(aes(xmin = X(col - .41), xmax = X(col + .41), ymin = Y(row) - .41*rh, ymax = Y(row) + .41*rh), fill = NA, colour = INK, linewidth = .4, inherit.aes = FALSE, data = gm[linked == TRUE]))
  hi <- gm[!is.na(r) & abs(r) >= .5]
  if (nrow(hi)) add(txt(X(hi$col), Y(hi$row), ifelse(abs(hi$r) >= .995, "1.0", sub("^0", "", sprintf("%.2f", abs(hi$r)))), 4.2, colour = ifelse(abs(hi$r) > .55, "white", INK)))
  chrom <- g[, .(a = min(col), b = max(col), n = .N), by = chr]
  add(txt(X((chrom$a + chrom$b)/2), .16, chrom$chr, 7, colour = SUB), txt(x0 - .05, .16, "chr", 7, colour = SUB, hjust = 1), head_(x0, .45, "d  M-TWAS links (outlined) and gene-metabolite correlation"),
      annotate("segment", x = X(chrom$a - .45), xend = X(chrom$b + .45), y = .07, yend = .07, colour = SUB, linewidth = .3),
      txt(X(g$col), yb - .06, g$gene_name, 6.5, angle = 90, hjust = 1, vjust = .5, fontface = ifelse(g$significant, "bold.italic", "italic")))
  cuts <- which(diff(m$group) != 0); if (length(cuts)) add(annotate("segment", x = xQ, xend = x0 + GW, y = -cuts*rh, yend = -cuts*rh, colour = "#9c9c9c", linewidth = .3))
  # e) gene correlation
  if (nrow(gg)) add(diamonds(X((gg$c1 + gg$c2)/2), yG - abs(gg$c2 - gg$c1)/2*u, u/2, u/2, r_color(gg$r)))
  add(head_(x0, yE, "e  Gene correlation (largest across pairs of tissues)"))
  # color bar and legend
  bx <- seq(0, 1.6, length.out = 81); yB <- yb - .75
  add(rects(data.table(x1 = .15 + bx[-81], x2 = .15 + bx[-1], y1 = yB - .1, y2 = yB, fill = r_color((bx[-1] - .01)/1.6))), txt(.15 + 1.6*(0:5)/5, yB - .2, sprintf("%.1f", (0:5)/5), 6.5),
      txt(.95, yB - .43, "|r| of predicted levels\n(with genes: largest across tissues)", 7, lineheight = .95))
  key <- list(c(ORANGE, NA, "Gene significant in TWAS"), c(BLUE, NA, "Metabolite significant in MWAS"), c(GREY, NA, "Not significant"),
              c("white", INK, "Black outline: significant M-TWAS association"), c("white", "#cccccc", "White cell: gene > 5 Mb from every SNP in the metabolite predictor"))
  if (length(no_cor)) key <- c(key, list(c("#e3e3e3", NA, "Grey cell: correlation not available")))
  if (min(g$p, m$p, na.rm = TRUE) < P_FLOOR) sel$notes <- c(sel$notes, sprintf("p values below %g are drawn at %g.", P_FLOOR, P_FLOOR))
  kx <- ifelse(seq_along(key) <= 3, x0 - 1.2, x0 + .95); ky <- yE - .3 - .19*(ifelse(seq_along(key) <= 3, seq_along(key), seq_along(key) - 3) - 1)
  for (i in seq_along(key)) add(annotate("rect", xmin = kx[i], xmax = kx[i] + .13, ymin = ky[i] - .065, ymax = ky[i] + .065, fill = key[[i]][1], colour = key[[i]][2], linewidth = .4), txt(kx[i] + .25, ky[i], key[[i]][3], 7.5, hjust = 0))
  y_end <- min(ky) - .2
  if (length(sel$notes)) { add(txt(.05, y_end - .08, paste("Note:", paste(sel$notes, collapse = "\n")), 7, hjust = 0, vjust = 1, colour = SUB, lineheight = 1)); y_end <- y_end - .1 - .125*length(sel$notes) }
  xr <- c(-.05, max(x0 + GW + .1, x0 + 4.6)); yr <- c(y_end - .05, yT + hT + .3)
  plot <- ggplot() + L + scale_fill_identity() + scale_colour_identity() + coord_fixed(xlim = xr, ylim = yr, expand = FALSE, clip = "off") + theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin())
  list(plot = plot, width = diff(xr), height = diff(yr), notes = sel$notes,
       tables = list(metabolites = m[, .(metabolite, name, p, significant, group)], genes = g[, .(gene, gene_name, chr, start, end, p, significant, locus)], omitted_genes = sel$omitted_genes,
                     gene_metabolite = gm[, .(metabolite, metabolite_name = m$name[match(metabolite, m$metabolite)], gene, gene_name = g$gene_name[match(gene, g$gene)], r, tissue, within_5Mb, mtwas_significant = linked)],
                     gene_gene = gg[, .(gene1, gene2, gene_name1 = g$gene_name[match(gene1, g$gene)], gene_name2 = g$gene_name[match(gene2, g$gene)], r, tissue1, tissue2)],
                     metabolite_metabolite = mm))
}

save_summary_figure <- function(res, prefix) {
  dir.create(dirname(prefix), showWarnings = FALSE, recursive = TRUE)
  png_type <- if (Sys.info()[["sysname"]] == "Darwin") "quartz" else "cairo"   # cairo works without a display on a cluster
  png(paste0(prefix, ".png"), width = res$width, height = res$height, units = "in", res = 300, type = png_type); print(res$plot); dev.off()
  pdf(paste0(prefix, ".pdf"), width = res$width, height = res$height); print(res$plot); dev.off()
  if (!file.exists(paste0(prefix, ".png"))) stop("Could not write ", prefix, ".png", call. = FALSE)
  for (k in names(res$tables)) if (nrow(res$tables[[k]])) fwrite(res$tables[[k]], paste0(prefix, "_", k, ".tsv"), sep = "\t", na = "NA")
}

if (sys.nframe() == 0L) {   # run as a script, not sourced
  suppressMessages(library(optparse))
  o <- function(name, help, default = NULL, type = "character") make_option(paste0("--", name), type = type, default = default, help = help)
  opt <- parse_args(OptionParser(option_list = list(
    o("smultixcan_file", "S-MultiXcan results (TWAS)"), o("smetaboxcan_file", "S-MetaboXcan results (MWAS)"),
    o("gene_metabo_assoc_file", "Significant gene-metabolite associations (M-TWAS)"), o("gene_annotation", "Gene annotation with gene_id, chr, start, end"),
    o("metabo_pathways", "Metabolite map with Metabolite.ID and Biochemical.name (optional, for names)"), o("correlation_db", "SQLite file with correlations of predicted levels"),
    o("phenotype_name", "Trait name shown in the figure", "trait"), o("extra_genes", "Genes to add, comma-separated names or Ensembl IDs", ""),
    o("max_metabolites", "Largest number of metabolites shown [%default]", 25L, "integer"), o("max_genes", "Largest number of genes shown [%default]", 100L, "integer"),
    o("output_prefix", "Path and prefix of the output files", "summary_figure"))))
  required <- c("smultixcan_file", "smetaboxcan_file", "gene_metabo_assoc_file", "gene_annotation", "correlation_db")
  absent <- required[vapply(required, function(k) is.null(opt[[k]]), TRUE)]
  if (length(absent)) stop("Missing: ", paste0("--", absent, collapse = ", "), call. = FALSE)
  extra <- trimws(strsplit(opt$extra_genes, ",")[[1]])
  res <- summary_figure(fread(opt$smultixcan_file), fread(opt$smetaboxcan_file), fread(opt$gene_metabo_assoc_file), fread(opt$gene_annotation),
                        if (!is.null(opt$metabo_pathways)) fread(opt$metabo_pathways), opt$correlation_db, opt$phenotype_name, extra[extra != ""],
                        opt$max_metabolites, opt$max_genes)
  save_summary_figure(res, opt$output_prefix)
  cat(sprintf("%d metabolites, %d genes, %d M-TWAS links\n", nrow(res$tables$metabolites), nrow(res$tables$genes), sum(res$tables$gene_metabolite$mtwas_significant)))
  if (length(res$notes)) cat(paste("Note:", res$notes), sep = "\n")
}
