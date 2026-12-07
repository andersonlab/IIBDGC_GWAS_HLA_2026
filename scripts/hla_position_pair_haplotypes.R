# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
#
# hla_position_pair_haplotypes.R - step 12c of hla_fine_mapping_README.md.
#
# Do two amino acid positions mark the same haplotypes? For each pair, the residue
# each phased chromosome carries at the two positions, cross-tabulated, from the
# phased VCF the omnibus ran on (AA_<GENE>_<POS>_<BP>_<EXON>_<RESIDUE> markers, ALT =
# residue present). Composite markers (a set of residues, e.g. _AD) are dropped first,
# with the pattern hla_joint_additive_loo.R uses, as the rounds dropped them: each
# overlaps the single-residue markers, so with them in nearly every chromosome is
# "multi". A chromosome carrying none of the remaining markers is "none", one carrying
# more than one is "multi" (should not happen for a well-formed position).
#
# Per pair it reports:
#   CRAMERS_V        association of the two residue tables, 0 (independent) to 1
#   PRED_A_TO_B      share of chromosomes whose residue at B is the one most often seen
#                    with their residue at A - how well A's residue predicts B's -
#                    against BASE_B, the share predicted by B's commonest residue alone;
#                    PRED_B_TO_A / BASE_A the other way round
#   TOP_R2           the largest r2 between a residue of A and a residue of B (residue
#                    indicators across chromosomes), and which pair it is
# and writes the residue cross-table (count and frequency per residue pair).
#
# Usage: Rscript hla_position_pair_haplotypes.R <vcf> <out_prefix> <GENE_POS,GENE_POS> [...]
#   e.g. Rscript hla_position_pair_haplotypes.R ${fm}/data/hla_all_datasets_hg19_cd_eur.bgl.phased.vcf.gz \
#            ${own}/cd_pair_haplotypes DQB1_37,DQB1_57 B_114,B_116
#
# Writes <out_prefix>.summary.tsv (one row per pair) and
# <out_prefix>.<A>_<B>.table.tsv (one row per residue pair). Needs bcftools on PATH.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: hla_position_pair_haplotypes.R <vcf> <out_prefix> <GENE_POS,GENE_POS> [...]")
vcf <- args[1]; out <- args[2]; pairs <- strsplit(args[-(1:2)], ",")
if (any(lengths(pairs) != 2)) stop("each pair is GENE_POS,GENE_POS, e.g. DQB1_37,DQB1_57")
if (!file.exists(vcf)) stop("no VCF: ", vcf)
if (Sys.which("bcftools") == "") stop("bcftools not on PATH")

## the residue each chromosome carries at a position
residues_at <- function(gp) {
    g <- strsplit(gp, "_")[[1]]
    if (length(g) != 2) stop("not GENE_POS: ", gp)
    cmd <- sprintf("bcftools view -i 'ID~\"^AA_%s_%s_\"' %s | bcftools query -f '%%ID[\\t%%GT]\\n'",
                   g[1], g[2], shQuote(vcf))
    lines <- system(cmd, intern = TRUE)
    if (length(lines) == 0) stop("no markers for ", gp, " in ", vcf)
    f <- strsplit(lines, "\t", fixed = TRUE)
    ids <- vapply(f, `[`, "", 1)
    gt <- do.call(rbind, lapply(f, `[`, -1))                       # markers x samples
    composite <- grepl("^AA_.*_[A-Zx]{2,}$", ids)
    gt <- gt[!composite, , drop = FALSE]; ids <- ids[!composite]
    if (length(ids) == 0) stop(gp, ": only composite markers")
    if (any(!grepl("^[01]\\|[01]$", gt))) stop(gp, ": unphased or missing genotypes")
    h <- cbind(substr(gt, 1, 1) == "1", substr(gt, 3, 3) == "1")   # markers x chromosomes
    h <- matrix(as.integer(h), nrow = nrow(gt))
    n_on <- colSums(h)
    res <- sub("^.*_", "", ids)                                     # the residue letter
    out <- rep("none", ncol(h))
    one <- n_on == 1
    out[one] <- res[apply(h[, one, drop = FALSE], 2, which.max)]
    out[n_on > 1] <- "multi"
    message(gp, ": ", length(ids), " marker(s) (", sum(composite), " composite dropped), ", ncol(h), " chromosomes; ",
            sum(n_on == 0), " none, ", sum(n_on > 1), " multi")
    out
}

cache <- list()
get_res <- function(gp) { if (is.null(cache[[gp]])) cache[[gp]] <<- residues_at(gp); cache[[gp]] }

summ <- rbindlist(lapply(pairs, function(pr) {
    a <- get_res(pr[1]); b <- get_res(pr[2])
    if (length(a) != length(b)) stop("different numbers of chromosomes for ", pr[1], " and ", pr[2])
    n <- length(a)
    tab <- table(A = a, B = b)
    k <- min(dim(tab)) - 1
    # a position with a single class has no association to measure
    v <- if (k > 0) sqrt(as.numeric(suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)) / (n * k)) else NA_real_
    pred_ab <- sum(apply(tab, 1, max)) / n; base_b <- max(colSums(tab)) / n
    pred_ba <- sum(apply(tab, 2, max)) / n; base_a <- max(rowSums(tab)) / n
    # best residue-pair r2 between indicators
    r2 <- outer(rownames(tab), colnames(tab), Vectorize(function(x, y) {
        ia <- a == x; ib <- b == y
        if (sd(ia) == 0 || sd(ib) == 0) return(NA_real_)
        cor(ia, ib)^2
    }))
    top <- if (all(is.na(r2))) NA_real_ else max(r2, na.rm = TRUE)
    w <- if (is.na(top)) c(1, 1) else which(r2 == top, arr.ind = TRUE)[1, ]
    tt <- as.data.table(tab)[N > 0][, FREQ := N / n][order(-N)]
    setnames(tt, c("A", "B"), c(pr[1], pr[2]))
    fwrite(tt, sprintf("%s.%s_%s.table.tsv", out, pr[1], pr[2]), sep = "\t")
    cat(sprintf("########## %s x %s: %d chromosomes ##########\n", pr[1], pr[2], n))
    cat(sprintf("  Cramer's V %.3f | %s predicts %s for %.1f%% (%s's commonest residue alone %.1f%%) | %s predicts %s for %.1f%% (alone %.1f%%) | top r2 %.3f (%s %s - %s %s)\n",
                v, pr[1], pr[2], 100 * pred_ab, pr[2], 100 * base_b, pr[2], pr[1], 100 * pred_ba, 100 * base_a,
                top, pr[1], rownames(tab)[w[1]], pr[2], colnames(tab)[w[2]]))
    cat("  residue pairs at >= 0.5% of chromosomes:\n")
    tt0 <- tt[FREQ >= 0.005]
    for (i in seq_len(nrow(tt0)))
        cat(sprintf("    %-6s %-6s %6.2f%%\n", tt0[[1]][i], tt0[[2]][i], 100 * tt0$FREQ[i]))
    cat("\n")
    data.table(PAIR = paste(pr, collapse = " x "), N_CHROMOSOMES = n,
               N_RESIDUES_A = nrow(tab), N_RESIDUES_B = ncol(tab), CRAMERS_V = v,
               PRED_A_TO_B = pred_ab, BASE_B = base_b, PRED_B_TO_A = pred_ba, BASE_A = base_a,
               TOP_R2 = top,
               TOP_R2_PAIR = if (is.na(top)) NA_character_ else paste(rownames(tab)[w[1]], colnames(tab)[w[2]], sep = "-"))
}))
fwrite(summ, paste0(out, ".summary.tsv"), sep = "\t")
message("written: ", out, ".summary.tsv and one .table.tsv per pair")
