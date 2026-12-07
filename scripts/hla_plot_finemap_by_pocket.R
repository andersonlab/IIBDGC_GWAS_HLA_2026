# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)

# # singularity exec iibdgc_postprocess_10_singularity.sif

# for test purposes:
# MEM=10000   # genome-wide African American scans, so ask for more if you run the whole script
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q cpu-interactive R


# Usage: Rscript hla_plot_finemap_by_pocket.R <ph[,ph...]> <anc_sample> [pval_threshold] [round_dir] [--final]
#   e.g. Rscript hla_plot_finemap_by_pocket.R cd,uc eur 5e-8
#        Rscript hla_plot_finemap_by_pocket.R cd,uc eur 5e-8 <condition dir>/own_list --final
#
# --final plots each phenotype's FINAL MODEL instead of its stepwise rounds
# (hla_fine_mapping_README.md, step 6): the positions its own stepwise
# search selected that stay at P_ADD < pval_threshold in the additive
# leave-one-out model of that phenotype's own positions, after backward
# elimination. round_dir is then the directory of those fits, and per
# phenotype the latest ${ph}_${anc_sample}_${ph}_final_p<thr>_it<N> is read
# (or ${ph}_${anc_sample}_${ph}_own_p<thr> if nothing had to be dropped).
# The size is then each position's unique variance explained in that model on
# the LIABILITY scale, as hla_plot_variance_explained_joint_aa_model.R
# --liability: observed-scale R2 = CHISQ_ADD / N, then Lee et al. 2012 with the
# prevalences of step 67 of the GWAS (CD 0.3%, UC 0.4%) and the sample's own
# case fraction - not incremental, so it is comparable across positions. Labels keep the round that selected the
# position. Outputs are named ..._finemap_by_pocket_final.
#
# Plots the fine-mapped amino acid positions of section 2 of hla_fine_mapping_README.md
# along each gene, sized by the variance each round explained and coloured by
# the peptide-binding pocket the position lines, with a reference track of
# every pocket residue along the bottom of each panel.
#
# One ROW per phenotype, in the order given (cd above uc), and one COLUMN per
# class (class I left, class II right). Gene rows, x range and the size scale
# are shared by every panel, so a position lines up vertically between
# phenotypes and equal circles mean equal variance explained. A phenotype with
# no hit in a class still gets that panel, with only the pocket track.
#
# Input, per phenotype, is ${round_dir}/${ph}_${anc_sample}_selected_aa_all_rounds.txt, which is
# one row per (marker x background). Everything plotted here is a property of
# the ROUND - GENE, AA_POS, OMNIBUS_PVALUE, OMNIBUS_PCTEXP are identical on every
# row of a round - so the table is collapsed to one row per round first, and
# only rounds with OMNIBUS_PVALUE < pval_threshold are kept.
#
# OMNIBUS_PCTEXP is the omnibus Nagelkerke pseudo-R2 of the position over that
# round's base model, so it is INCREMENTAL: what the position adds given the
# rounds before it, not its own variance explained. That is why each point is
# labelled with its round as well as its position.
#
# pval_threshold (default 5e-8) is applied to OMNIBUS_PVALUE, the test that
# selected each round. round_dir defaults to ${fm}/condition, as in
# hla_selected_aa_summary_table_condition.sh.
#
# Class I pockets apply to A/B/C (shared structural numbering). Class II
# pockets have a beta-chain list (DRB1, DQB1, DPB1) and an alpha-chain one
# (DQA1, DPA1: P1, P6 and P9 only - P4 and P7 are formed by the beta chain);
# an alpha-chain gene gets a row on the class II panel only when it has a hit,
# and then its own pocket track below the beta-chain one. Any other selected
# gene has no pocket definition here and is reported, not plotted.
# Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC8589423/ (alpha chain: the
# list given by the user, 2026-10-19). hla_pocket_enrichment.R uses the same lists.
#
# Writes, into round_dir, with <phs> the phenotypes joined by "_" (e.g. cd_uc):
#   <phs>_${anc_sample}_finemap_by_pocket.png / .pdf   the plot
#   <phs>_${anc_sample}_finemap_by_pocket.txt          one row per plotted round,
#                                                      with its pocket assignment
#   <phs>_${anc_sample}_finemap_by_pocket.rds          for assembling a main figure:
#       x <- readRDS(...)
#       x$figure                   the whole patchwork, as saved above
#       x$panels$cd$I, $cd$II ...  each panel as a plain ggplot
#       x$hits                     the .txt table
#     (read it back with ggplot2/patchwork loaded, same module as here)
# and a copy of the .png/.pdf/.rds into the repo's plots/ directory (the one
# beside the scripts/ directory this script is run from).

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tibble)
    library(purrr)
    library(ggrepel)
    library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
final <- "--final" %in% args
args <- args[args != "--final"]
if (length(args) < 2) stop("usage: hla_plot_finemap_by_pocket.R <ph[,ph...]> <anc_sample> [pval_threshold] [round_dir] [--final]")

phs        <- strsplit(args[1], ",")[[1]]
anc_sample <- args[2]
pval_threshold <- if (length(args) >= 3 && args[3] != "") as.numeric(args[3]) else 5e-8

# for testing purposes:
# phs<-c("cd","uc")
# anc_sample<-"eur"
# pval_threshold<-5e-8

if (is.na(pval_threshold)) stop("pval_threshold is not a number: ", args[3])
round_dir  <- if (length(args) >= 4) args[4] else
    "/path/to/ibdgwas/IIBDGC/HLA/result/fine_mapping/condition"

thr_str <- if (length(args) >= 3 && args[3] != "") args[3] else "5e-8"   # as in the fits' file names

out_base <- file.path(round_dir, paste0(paste(phs, collapse = "_"), "_", anc_sample, "_finemap_by_pocket",
                                        if (final) "_final"))

## ---------------------------------------------------------------
## 1. Fine-mapped hits: one row per selected round, per phenotype
## ---------------------------------------------------------------
read_hits <- function(ph) {
    in_file <- file.path(round_dir, paste0(ph, "_", anc_sample, "_selected_aa_all_rounds.txt"))
    if (!file.exists(in_file)) stop("no summary table: ", in_file)

    tab <- read.delim(in_file, colClasses = "character", check.names = FALSE)
    need <- c("ROUND", "GENE", "AA_POS", "OMNIBUS_PVALUE", "OMNIBUS_PCTEXP")
    miss <- setdiff(need, names(tab))
    if (length(miss) > 0) stop(ph, ": summary table is missing column(s): ", paste(miss, collapse = ", "))

    rounds <- tab %>%
        distinct(ROUND, GENE, AA_POS, OMNIBUS_PVALUE, OMNIBUS_PCTEXP) %>%
        mutate(ROUND = as.integer(ROUND), OMNIBUS_PVALUE = as.numeric(OMNIBUS_PVALUE))
    if (anyDuplicated(rounds$ROUND)) stop(ph, ": round-level columns differ within a round; the table is not what section 2 writes")

    message(ph, ": keeping ", sum(rounds$OMNIBUS_PVALUE < pval_threshold), " of ", nrow(rounds),
            " round(s) with OMNIBUS_PVALUE < ", pval_threshold)

    hits <- rounds %>%
        filter(OMNIBUS_PVALUE < pval_threshold) %>%
        transmute(
            pheno   = ph,
            round   = ROUND,
            gene    = GENE,
            pos     = as.integer(AA_POS),
            pct_exp = suppressWarnings(as.numeric(OMNIBUS_PCTEXP)),
            pvalue  = OMNIBUS_PVALUE
        ) %>%
        arrange(round)

    no_pct <- filter(hits, is.na(pct_exp))
    if (nrow(no_pct) > 0) {
        message("NOTE: ", ph, ": no OMNIBUS_PCTEXP, not plotted: ",
                paste0("round ", no_pct$round, " ", no_pct$gene, " ", no_pct$pos, collapse = "; "))
        hits <- filter(hits, !is.na(pct_exp))
    }
    hits
}

## liability scale for --final, as hla_plot_variance_explained_joint_aa_model.R --liability:
## Lee, Goddard, Wray & Visscher (2012) Genet Epidemiol 36:214-224 from the observed-scale R2,
## with step 67's EUR prevalence (Lewis et al. 2023) and the sample's case fraction p
r2obs_to_r2_lib <- function(R2obs, k, p) {
    t <- qnorm(1 - k)
    z <- dnorm(t)
    C <- (k * (1 - k))^2 / (z^2 * p * (1 - p))
    theta <- z * (p - k) / (k * (1 - k)) * (z * (p - k) / (k * (1 - k)) - t)
    R2obs * C / (1 + R2obs * C * theta)
}
pop_prevalence <- c(cd = 0.00300, uc = 0.00400)

## the final model of a phenotype (--final): its last backward-elimination fit
read_final <- function(ph) {
    pat <- paste0("^", ph, "_", anc_sample, "_", ph, "_final_p", thr_str, "_it([0-9]+)\\.position\\.txt$")
    its <- list.files(round_dir, pattern = pat)
    pfx <- if (length(its) > 0) {
        n_it <- as.integer(sub(pat, "\\1", its))
        file.path(round_dir, sub("\\.position\\.txt$", "", its[which.max(n_it)]))
    } else file.path(round_dir, paste0(ph, "_", anc_sample, "_", ph, "_own_p", thr_str))
    for (f in paste0(pfx, c(".position.txt", ".model.txt")))
        if (!file.exists(f)) stop(ph, ": no final model: ", f, " (step 6)")

    pt <- read.delim(paste0(pfx, ".position.txt"), check.names = FALSE)
    mod <- read.delim(paste0(pfx, ".model.txt"), check.names = FALSE)
    if (any(pt$P_ADD >= pval_threshold, na.rm = TRUE))
        stop(ph, ": ", basename(pfx), " still has P_ADD >= ", pval_threshold, " - not final, run the elimination step first")
    round_col <- paste0("ROUND_", toupper(ph))
    if (!round_col %in% names(pt)) stop(ph, ": no ", round_col, " column in ", basename(pfx), ".position.txt")

    if (!ph %in% names(pop_prevalence)) stop(ph, ": no population prevalence for the liability scale")
    n  <- mod$N_USED
    q  <- mod$N_CASE / n
    message(ph, ": final model ", basename(pfx), ", ", nrow(pt), " position(s)")
    tibble(
        pheno   = ph,
        round   = as.integer(pt[[round_col]]),
        gene    = pt$GENE,
        pos     = as.integer(pt$AA_POS),
        pct_exp = r2obs_to_r2_lib(pt$CHISQ_ADD / n, pop_prevalence[[ph]], q),   # liability fraction; x100 below
        pvalue  = pt$P_ADD
    ) %>% arrange(round)
}

hits <- map_dfr(phs, if (final) read_final else read_hits)

genes_I  <- c("A", "B", "C")
genes_II <- c("DRB1", "DQB1", "DPB1")
genes_II_alpha <- c("DQA1", "DPA1")

other <- filter(hits, !gene %in% c(genes_I, genes_II, genes_II_alpha))
if (nrow(other) > 0) {
    message("NOTE: no pocket definition for these genes, not plotted: ",
            paste0(other$pheno, " round ", other$round, " ", other$gene, " ", other$pos, collapse = "; "))
}

hits <- hits %>%
    filter(gene %in% c(genes_I, genes_II, genes_II_alpha)) %>%
    mutate(
        class       = if_else(gene %in% genes_I, "I", "II"),
        pct_exp_pct = pct_exp * 100,                       # size channel: % variance explained
        label       = paste0(pos, " (r", round, ")")
    )
if (nrow(hits) == 0) stop("no selected rounds to plot for ", paste(phs, collapse = ", "))

## ---------------------------------------------------------------
## 2. Pocket definitions
## ---------------------------------------------------------------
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

## Long-format reference table: one row per (pocket, position)
pocket_df <- function(pockets) {
    imap_dfr(pockets, ~ tibble(pocket = .y, pos = .x))
}
ticks_I  <- pocket_df(pockets_I)
ticks_II <- pocket_df(pockets_II)
ticks_II_alpha <- pocket_df(pockets_II_alpha)

## ---------------------------------------------------------------
## 3. Assign each hit to its pocket (first match; a position can
##    belong to >1 pocket -- see all_pockets column)
## ---------------------------------------------------------------
match_pockets <- function(pos, pockets_list) {
    names(pockets_list)[map_lgl(pockets_list, ~ pos %in% .x)]
}

hits <- hits %>%
    rowwise() %>%
    mutate(
        all_pockets = {
            m <- match_pockets(pos, if (class == "I") pockets_I else if (gene %in% genes_II_alpha) pockets_II_alpha else pockets_II)
            if (length(m) == 0) NA_character_ else paste(m, collapse = ", ")
        },
        pocket = {
            m <- match_pockets(pos, if (class == "I") pockets_I else if (gene %in% genes_II_alpha) pockets_II_alpha else pockets_II)
            if (length(m) == 0) "none" else m[1]
        }
    ) %>%
    ungroup()

## ---------------------------------------------------------------
## 4. Colors -- every pocket its own hue, never shared between the classes,
##    so a colour in the class I column cannot be read as a class II pocket.
##    Class I is Okabe-Ito (colourblind-safe); class II adds indigo, wine,
##    olive, vermillion and light salmon (P9 was black, too close to the
##    indigo of P1). Closest pair across all 11 is CIEDE2000
##    20.2 (P9 vs P7), everything >= 12 from the grey of "none".
## ---------------------------------------------------------------
pocket_colors_I  <- c(A = "#0072B2", B = "#E69F00", C = "#009E73",
                      D = "#CC79A7", E = "#56B4E9", F = "#F0E442",
                      none = "grey75")
pocket_colors_II <- c(P1 = "#332288", P4 = "#882255", P6 = "#999933",
                      P7 = "#D55E00", P9 = "#F4A582", none = "grey75")

gene_order_I  <- genes_I                                   # bottom -> top
gene_order_II <- c("DRB1", "DQB1", if ("DPB1" %in% hits$gene) "DPB1",
                   intersect(genes_II_alpha, hits$gene))
alpha_II <- any(genes_II_alpha %in% gene_order_II)

## the pocket tracks just above the x axis, below the lowest gene row: one per
## chain on the class II panel when an alpha-chain gene is plotted
ticks_I  <- mutate(ticks_I,  y = 0.35, track = "pockets")
ticks_II <- if (alpha_II) {
    bind_rows(mutate(ticks_II, y = 0.45, track = "beta pockets"),
              mutate(ticks_II_alpha, y = 0.15, track = "alpha pockets"))
} else mutate(ticks_II, y = 0.35, track = "pockets")

## Numeric y position for each gene (so we can place a reference
## track below the lowest row using ordinary continuous space)
hits_I  <- hits %>% filter(class == "I")  %>% mutate(y = match(gene, gene_order_I))
hits_II <- hits %>% filter(class == "II") %>% mutate(y = match(gene, gene_order_II))

## one size scale across every panel, so equal areas mean equal % variance
## explained everywhere and the collected legend is a single key
size_limits <- range(hits$pct_exp_pct)

## ---------------------------------------------------------------
## 5. Panel-building helper
## ---------------------------------------------------------------
build_panel <- function(hits_df, ticks_df, gene_order, pocket_colors, title, xmax, fill_name) {
    # reference track(s) at ticks_df$y, just above the x axis; labelled only
    # when there are two (beta and alpha chain)
    tracks <- distinct(ticks_df, y, track)
    two    <- nrow(tracks) > 1

    ggplot() +
        # reference track: every known pocket residue, colored by pocket
        geom_point(
            data = ticks_df, aes(x = pos, y = y, fill = pocket),
            shape = 22, size = 3, color = "grey40", stroke = 0.2,
            show.legend = c(fill = TRUE, size = FALSE)   # the pocket key comes from this layer alone, every level drawn
        ) +
        # dashed baseline per gene row
        geom_hline(
            yintercept = seq_along(gene_order), color = "grey85", linetype = "dashed", linewidth = 0.3
        ) +
        # the fine-mapped hits -- size is % variance explained for EVERY
        # point (colored or grey), so a "no pocket" hit still reads as
        # important if its variance explained is high.
        geom_point(
            data = hits_df, aes(x = pos, y = y, size = pct_exp_pct, fill = pocket),
            shape = 21, color = "grey20", stroke = 0.5,
            # size key only: the fill key must not depend on which pockets a
            # phenotype happened to hit, or the rows' keys differ and do not merge
            show.legend = c(fill = FALSE, size = TRUE)
        ) +
        geom_text_repel(
            data = hits_df, aes(x = pos, y = y, label = label),
            size = 3, nudge_y = 0.35, segment.size = 0.2, min.segment.length = 0,
            seed = 1
        ) +
        # full set of levels on every panel, so the same class's key is
        # identical in both rows and patchwork collects it once
        scale_fill_manual(values = pocket_colors, limits = names(pocket_colors), name = fill_name,
                          guide = guide_legend(override.aes = list(size = 4))) +
        scale_size_continuous(name = if (final) "% liability\nvariance\nexplained" else "% variance\nexplained",
                              range = c(3, 12), limits = size_limits) +
        scale_x_continuous(limits = c(0, xmax), breaks = seq(0, xmax, by = 10),
                           expand = expansion(mult = 0.02)) +
        scale_y_continuous(
            breaks = c(if (two) tracks$y, seq_along(gene_order)),
            labels = c(if (two) tracks$track, paste0("HLA-", gene_order)),
            limits = c(min(tracks$y) - 0.2, length(gene_order) + 0.6),
            expand = expansion(0)
        ) +
        labs(title = title, x = "Amino acid position", y = NULL) +
        theme_minimal(base_size = 12) +
        theme(
            panel.grid.minor = element_blank(),
            panel.grid.major.x = element_line(color = "grey93", linewidth = 0.3),
            axis.line.x = element_line(color = "grey30", linewidth = 0.3),
            axis.ticks.x = element_line(color = "grey30", linewidth = 0.3),
            axis.ticks.length.x = unit(3, "pt"),
            axis.text.x = element_text(size = 8),
            panel.grid.major.y = element_blank(),
            legend.position = "right"
        )
}

## x range: the pasted defaults, widened if a hit falls beyond them; shared
## by both phenotypes so each column has one x axis
xmax_I  <- max(300, hits_I$pos + 10)
xmax_II <- max(100, hits_II$pos + 10)

title_II <- paste0("HLA-", paste(gene_order_II, collapse = " / "), if (alpha_II) "" else " (beta chain)")

panels <- list()
for (ph in phs) {
    panels[[ph]] <- list(
        I  = build_panel(filter(hits_I, pheno == ph), ticks_I, gene_order_I, pocket_colors_I,
                         paste0(toupper(ph), " - Class I - HLA-A / B / C"),
                         xmax = xmax_I, fill_name = "Class I pocket"),
        II = build_panel(filter(hits_II, pheno == ph), ticks_II, gene_order_II, pocket_colors_II,
                         paste0(toupper(ph), " - Class II - ", title_II),
                         xmax = xmax_II, fill_name = "Class II pocket")
    )
}

## ---------------------------------------------------------------
## 6. Combine and save
## ---------------------------------------------------------------
## rows = phenotypes, columns = class I | class II; class I spans 3x the
## positions of class II, so it gets the wider column (3:2, not 3:1, so class
## II stays readable)
final_plot <- wrap_plots(unlist(panels, recursive = FALSE), ncol = 2, byrow = TRUE) +
    plot_layout(widths = c(3, 2), guides = "collect") +
    plot_annotation(
        title = if (final)
            paste0("Fine-mapped amino acid positions by pocket - ", anc_sample,
                   ", final model (P_ADD < ", pval_threshold, "); size = liability-scale variance explained given the others")
        else
            paste0("Fine-mapped amino acid positions by pocket - ", anc_sample,
                   ", omnibus P < ", pval_threshold)
    )

out <- hits %>%
    select(pheno, round, gene, class, pos, pocket, all_pockets, pct_exp, pvalue)
write.table(out, paste0(out_base, ".txt"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

saveRDS(list(figure = final_plot, panels = panels, hits = out), paste0(out_base, ".rds"))

fig_h <- 1 + 4 * length(phs)
ggsave(paste0(out_base, ".png"), final_plot, width = 16, height = fig_h, dpi = 300, bg = "white")
ggsave(paste0(out_base, ".pdf"), final_plot, width = 16, height = fig_h, bg = "white")

for (ph in phs) {
    message(ph, ": plotted ", sum(hits$pheno == ph), if (final) " position(s): " else " round(s): ",
            sum(hits_I$pheno == ph), " class I, ", sum(hits_II$pheno == ph), " class II")
}
print(as.data.frame(out), row.names = FALSE)
message("wrote ", out_base, ".{png,pdf,txt,rds}")

## copy of the plots into the repo's plots/, found from this script's own path
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
if (length(script_path) == 1) {
    plots_dir <- file.path(dirname(dirname(normalizePath(script_path))), "plots")
    dir.create(plots_dir, showWarnings = FALSE)
    copied <- file.copy(paste0(out_base, c(".png", ".pdf", ".rds")), plots_dir, overwrite = TRUE)
    if (!all(copied)) stop("could not copy the plots into ", plots_dir)
    message("copied ", basename(out_base), ".{png,pdf,rds} to ", plots_dir)
} else {
    message("NOTE: not run through Rscript, so no copy made in the repo's plots/")
}
