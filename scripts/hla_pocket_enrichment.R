# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
#
# hla_pocket_enrichment.R - are the final-model positions in peptide-binding pockets more
# often than positions drawn at random from those tested?
#
# Usage: Rscript hla_pocket_enrichment.R <hits.rds> <tested> [<tested> ...] [--out=<file.tsv>]
#            [--perm[=<n>]] [--min-pool=<m>]
#   <hits.rds>  the --final pocket-plot rds (x$hits: pheno, gene, pos), e.g.
#               plots/cd_uc_eur_finemap_by_pocket_final.rds
#   <tested>    the positions tested, either a round-0 omnibus file (AA_ID column,
#               ${cond}/${ph}_eur_omnibus_all_round0.txt; one per phenotype, named
#               <ph>_...; each phenotype is tested against its own) or the AA
#               dictionary rds (data/HLA_DICTIONARY_AA...rds; every position in the
#               reference, NOT the post-MAF tested set - a provisional stand-in only)
#   --out       also write the results as a table (one row per set)
#   --perm      add the matched permutation below, <n> draws (default 100000); needs the
#               omnibus files (their N_HAPLO column), not the dictionary
#   --min-pool  smallest matched pool a selected position may be drawn from (default 10)
#
# TESTED means a row of the round-0 omnibus with a PVALUE: a position left with a single
# residue class by the MAF filter has N_HAPLO, DOF and PVALUE NA, was never tested, and is
# reported and left out of every test below.
#
# Tests per phenotype - cd and uc are fine-mapped separately, so there is no combined set:
#   pooled     analytic (hypergeometric) P(X >= k) with N tested positions, K of them in a
#              pocket, n selected. Ignores that pocket density differs by gene.
#   per_gene   analytic, the number of selected positions per gene held fixed: the exact
#              convolution of one hypergeometric per gene - the hits sit in DRB1/DQB1/A/B,
#              whose pocket shares differ.
#   pooled     (--perm) also as a PERMUTATION: n positions drawn at random, without
#              replacement, from all tested positions, n_perm times; P = (1 + #draws with
#              >= k in a pocket) / (1 + n_perm). It converges to the analytic pooled P and
#              is there so that the pooled and matched results come from the same method.
#   matched    (--perm) PERMUTATION. The draws are POSITIONS from the same gene with a similar number
#              of residues kept by the MAF filter (N_HAPLO of the round-0 omnibus; its
#              DOF is N_HAPLO - 1): pocket positions are the polymorphic ones, and the
#              omnibus has more power at positions with more common residues, so this
#              asks whether pockets are enriched beyond what polymorphism explains.
#              Per gene, the finest of exact N_HAPLO / 2,3-4,5-6,7+ / 2-3,4+ / any is
#              used at which every pool holding a selected position has >= min-pool
#              positions (the MATCH column). Each draw samples, without replacement, as
#              many positions from each pool as were selected in it; P = (1 + #draws with
#              >= k in a pocket) / (1 + n). The exact P of the same null (P_MATCHED_EXACT,
#              a convolution of one hypergeometric per pool) is given beside it and the
#              two should agree to within the draws' noise. A tested position with no
#              N_HAPLO is left out of the pools (listed); a selected one stops the test.
# Each test also gives a fold enrichment, observed / expected; for the matched test the
# expected is the draws' mean, given with the 2.5-97.5% range of the draws.
# A position counts as "pocket" if it lies in any pocket of its chain. Class I and the
# class II beta-chain lists are those of hla_plot_finemap_by_pocket.R (keep the two in
# step), as is the class II alpha-chain list (P1, P6, P9; P4 and P7 are beta chain
# only), applied to DQA1 and DPA1.

suppressPackageStartupMessages({
    library(dplyr)
    library(purrr)
})

args <- commandArgs(trailingOnly = TRUE)
opt  <- grepl("^--", args)
flag <- function(name, default) {
    a <- grep(paste0("^--", name, "(=|$)"), args[opt], value = TRUE)
    if (length(a) == 0) return(NULL)
    v <- sub(paste0("^--", name, "=?"), "", a[1])
    if (v == "") default else v
}
out      <- flag("out", NULL)
n_perm   <- as.integer(flag("perm", "100000"))
min_pool <- as.integer(if (is.null(flag("min-pool", NULL))) 10 else flag("min-pool", NULL))
args <- args[!opt]
if (length(args) < 2) stop("usage: hla_pocket_enrichment.R <hits.rds> <tested> [<tested> ...] [--out=<file.tsv>] [--perm[=<n>]] [--min-pool=<m>]")

pockets_I <- list(
    A = c(5, 7, 59, 63, 66, 159, 163, 167, 171),
    B = c(7, 9, 24, 34, 45, 63, 66, 67, 70, 99),
    C = c(9, 70, 73, 74, 97),
    D = c(99, 114, 155, 156, 159, 160),
    E = c(97, 114, 147, 152, 156),
    F = c(77, 80, 81, 84, 95, 123, 143, 146, 147)
)
pockets_II <- list(
    P1 = c(85, 86, 89, 90),
    P4 = c(13, 26, 28, 70, 74, 78),
    P6 = c(11, 30),
    P7 = c(28, 47, 61, 67, 71),
    P9 = c(9, 37, 57)
)
pockets_II_alpha <- list(
    P1 = c(7, 9, 24, 31, 32, 43, 52),
    P6 = c(11, 62, 65, 66, 69),
    P9 = c(68, 69, 72, 73, 76)
)
genes_I  <- c("A", "B", "C")
genes_II <- c("DRB1", "DQB1", "DPB1")
genes_II_alpha <- c("DQA1", "DPA1")
in_pocket <- function(gene, pos) {
    (gene %in% genes_I  & pos %in% unlist(pockets_I)) |
    (gene %in% genes_II & pos %in% unlist(pockets_II)) |
    (gene %in% genes_II_alpha & pos %in% unlist(pockets_II_alpha))
}

hits <- as.data.frame(readRDS(args[1])$hits) %>% distinct(pheno, gene, pos)

read_tested <- function(f) {
    if (grepl("\\.rds$", f)) {
        x <- readRDS(f)
        message("NOTE: ", basename(f), " is the reference dictionary, not the post-MAF tested set")
        return(list(all = distinct(x, gene, pos) %>% mutate(n_haplo = NA_integer_)))
    }
    x <- read.delim(f, colClasses = "character")
    if (!"N_HAPLO" %in% names(x)) stop(basename(f), ": no N_HAPLO column")
    x  <- x[grepl("^AA_", x$AA_ID), ]
    na <- is.na(suppressWarnings(as.numeric(x$PVALUE)))
    msg <- sprintf("%s: %d amino acid position(s) in the omnibus, %d tested (with a PVALUE), %d not (NA: %s)",
                   basename(f), length(unique(x$AA_ID)), sum(!na), sum(na),
                   if (any(na)) paste(sub("^AA_([^_]+)_(-?[0-9]+)_.*", "\\1 \\2", x$AA_ID[na]), collapse = ", ") else "-")
    message(msg); cat(msg, "\n")
    x  <- x[!na, ]
    p  <- strsplit(x$AA_ID, "_")
    setNames(list(tibble(gene = map_chr(p, 2), pos = as.integer(map_chr(p, 3)),
                         n_haplo = as.integer(x$N_HAPLO)) %>% distinct(gene, pos, .keep_all = TRUE)),
             sub("_.*", "", basename(f)))
}
tested <- do.call(c, map(args[-1], read_tested))
tested_for <- function(ph) {
    if (ph %in% names(tested)) return(tested[[ph]])
    bind_rows(tested) %>% group_by(gene, pos) %>%
        summarise(n_haplo = suppressWarnings(max(n_haplo, na.rm = TRUE)), .groups = "drop") %>%
        mutate(n_haplo = if_else(is.finite(n_haplo), as.integer(n_haplo), NA_integer_))
}
if (!is.null(n_perm) && all(is.na(bind_rows(tested)$n_haplo))) {
    cat("NOTE: --perm needs N_HAPLO from the omnibus files, not the dictionary; no matched test\n")
    n_perm <- NULL
}

## matching levels, finest first: the pool of a position within its gene
match_levels <- list(
    exact = function(h) as.character(h),
    bins4 = function(h) as.character(cut(h, c(-Inf, 2, 4, 6, Inf), labels = c("2", "3-4", "5-6", "7+"))),
    bins2 = function(h) as.character(cut(h, c(-Inf, 3, Inf), labels = c("2-3", "4+"))),
    any   = function(h) rep("any", length(h))
)

## per gene, the finest level at which every pool holding a selected position has
## >= max(min_pool, number selected in it) positions
assign_pools <- function(tst, sel) {
    map_dfr(unique(sel$gene), function(g) {
        t <- filter(tst, gene == g); s <- filter(sel, gene == g)
        for (lv in names(match_levels)) {
            t$pool <- match_levels[[lv]](t$n_haplo); s$pool <- match_levels[[lv]](s$n_haplo)
            ok <- s %>% count(pool, name = "n") %>% left_join(count(t, pool, name = "N"), by = "pool") %>%
                with(all(N >= pmax(min_pool, n)))
            if (ok) break
        }
        list(t = mutate(t, level = lv), s = mutate(s, level = lv)) %>% (\(x) bind_rows(
            mutate(x$t, role = "tested"), mutate(x$s, role = "selected")))
    })
}

## P(sum of independent hypergeometrics >= k): one (K_g, N_g - K_g, n_g) per gene
p_by_gene <- function(tab, k) {
    d <- 1
    for (i in seq_len(nrow(tab))) {
        g <- with(tab[i, ], dhyper(0:n, K, N - K, n))
        d <- convolve(d, rev(g), type = "open")
    }
    sum(d[(k + 1):length(d)])
}

test_set <- function(label, sel, tst) {
    tst <- mutate(tst, pocket = in_pocket(gene, pos))
    sel <- mutate(sel, pocket = in_pocket(gene, pos))
    miss <- anti_join(sel, tst, by = c("gene", "pos"))
    if (nrow(miss) > 0) stop(label, ": selected but not among the tested: ",
                             paste(miss$gene, miss$pos, collapse = ", "))
    N <- nrow(tst); K <- sum(tst$pocket); n <- nrow(sel); k <- sum(sel$pocket)
    tab <- tst %>% group_by(gene) %>% summarise(N = n(), K = sum(pocket), .groups = "drop") %>%
        inner_join(count(sel, gene), by = "gene")
    cat(sprintf("%-6s %d of %d selected in a pocket; %d of %d tested (%.1f%%, expected %.2f)\n",
                label, k, n, K, N, 100 * K / N, n * K / N))
    p_hyp <- phyper(k - 1, K, N - K, n, lower.tail = FALSE); p_gene <- p_by_gene(tab, k)
    genes <- paste0(tab$gene, " ", tab$n, " of ", tab$N, " [", tab$K, " pocket]", collapse = "; ")
    exp_gene <- sum(tab$n * tab$K / tab$N)
    cat(sprintf("       pooled    (analytic)    P(X >= %d) = %.3g   fold %.2f (expected %.2f)\n", k, p_hyp, k / (n * K / N), n * K / N))
    cat(sprintf("       per_gene  (analytic)    P(X >= %d) = %.3g   fold %.2f (expected %.2f)   (%s)\n", k, p_gene, k / exp_gene, exp_gene, genes))
    row <- tibble(SET = label, N_TESTED = N, K_POCKET = K, N_SELECTED = n, K_SELECTED_POCKET = k,
                  EXPECTED_POOLED = n * K / N, FOLD_POOLED = k / (n * K / N), P_POOLED = p_hyp,
                  EXPECTED_PER_GENE = exp_gene, FOLD_PER_GENE = k / exp_gene, P_PER_GENE = p_gene, GENES = genes,
                  NOT_IN_POCKET = paste(sel$gene[!sel$pocket], sel$pos[!sel$pocket], collapse = ", "))
    if (is.null(n_perm)) return(row)

    set.seed(20261019)
    sims0 <- vapply(seq_len(n_perm), function(r) sum(sample(tst$pocket, n)), integer(1))
    q0 <- quantile(sims0, c(0.025, 0.975), names = FALSE)
    p_pool_perm <- (1 + sum(sims0 >= k)) / (1 + n_perm)
    cat(sprintf("       pooled    (permutation) P(X >= %d) = %.3g from %d draws   fold %.2f (draws' mean %.2f, 95%% of draws %g-%g)\n",
                k, p_pool_perm, n_perm, k / mean(sims0), mean(sims0), q0[1], q0[2]))
    row <- mutate(row, EXPECTED_POOLED_PERM = mean(sims0), DRAWS_POOLED_LO95 = q0[1], DRAWS_POOLED_HI95 = q0[2],
                  FOLD_POOLED_PERM = k / mean(sims0), P_POOLED_PERM = p_pool_perm)

    sel <- left_join(sel, select(tst, gene, pos, n_haplo), by = c("gene", "pos"))
    if (any(is.na(sel$n_haplo))) {
        cat(sprintf("       matched   (permutation) NOT RUN: no N_HAPLO for selected %s\n",
                    paste(sel$gene[is.na(sel$n_haplo)], sel$pos[is.na(sel$n_haplo)], collapse = ", ")))
        return(row)
    }
    no_h <- filter(tst, is.na(n_haplo))
    if (nrow(no_h) > 0) cat(sprintf("       matched   (permutation) NOTE: %d tested position(s) without N_HAPLO left out of the pools: %s\n",
                                    nrow(no_h), paste(no_h$gene, no_h$pos, collapse = ", ")))
    tst <- filter(tst, !is.na(n_haplo))
    pl  <- assign_pools(tst, sel) %>% mutate(key = paste(gene, pool))
    pt  <- filter(pl, role == "tested"); ps <- filter(pl, role == "selected")
    pools <- ps %>% count(key, gene, pool, level, name = "n") %>%
        left_join(pt %>% group_by(key) %>% summarise(N = n(), K = sum(pocket), .groups = "drop"), by = "key")
    p_exact <- p_by_gene(pools, k)
    idx <- split(pt$pocket, pt$key)
    set.seed(20261019)
    sims <- rowSums(vapply(seq_len(nrow(pools)), function(i)
        vapply(seq_len(n_perm), function(r) sum(sample(idx[[pools$key[i]]], pools$n[i])), integer(1)),
        integer(n_perm)) |> matrix(nrow = n_perm))
    p_perm <- (1 + sum(sims >= k)) / (1 + n_perm)
    desc <- paste0(pools$gene, " N_HAPLO ", pools$pool, " (", pools$level, "): ", pools$n, " of ",
                   pools$N, " [", pools$K, " pocket]", collapse = "; ")
    q <- quantile(sims, c(0.025, 0.975), names = FALSE)
    cat(sprintf("       matched   (permutation) P(X >= %d) = %.3g from %d draws   fold %.2f (draws' mean %.2f, 95%% of draws %g-%g; exact P %.3g)\n       %s\n",
                k, p_perm, n_perm, k / mean(sims), mean(sims), q[1], q[2], p_exact, desc))
    mutate(row, EXPECTED_MATCHED = mean(sims), DRAWS_LO95 = q[1], DRAWS_HI95 = q[2],
           FOLD_MATCHED = k / mean(sims), P_MATCHED_PERM = p_perm,
           N_PERM = n_perm, P_MATCHED_EXACT = p_exact, MATCH = desc,
           SELECTED_N_HAPLO = paste0(sel$gene, " ", sel$pos, ":", sel$n_haplo, collapse = ", "))
}

res <- bind_rows(
    map(unique(hits$pheno), ~ test_set(.x, filter(hits, pheno == .x) %>% select(gene, pos), tested_for(.x)))
)
if (length(out) == 1) {
    write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
    message("written: ", out)
}
