# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
#
# hla_plot_variance_explained_joint_aa_model.R - section 4 of hla_fine_mapping_README.md.
#
# Variance explained by each amino acid position of the CD+UC union, after
# accounting for the other positions: one bar per position and phenotype, from
# the additive leave-one-out fits of hla_joint_additive_loo.R.
#
# The quantity is the position's unique share of the deviance,
#
#   100 * CHISQ_ADD / D0
#
# CHISQ_ADD being the deviance the full model loses when the position is dropped
# (.position.txt), and D0 the intercept-only deviance of the samples fitted,
# 2 N H(N_CASE / N), from .model.txt - a partial McFadden pseudo-R2, on the same
# scale for every position and both phenotypes. It is what the position explains
# that the other positions do not; shared variance is in nobody's bar, so the bars
# do not add up to the all-positions total (CHISQ_ALL / D0), given in the
# subtitle. A filled bar has P_ADD below the threshold, an outlined one does not.
#
# The default figure is a scatter, one point per position: CD's share on x, UC's
# on y, on the same scale, with y = x dashed - above it the position adds more to
# UC, below it more to CD. Each point is labelled gene and position; its colour is
# the search that selected it (SELECTED_IN: CD only, UC only, or both), and its
# shape where P_ADD is below the threshold: filled circle in both phenotypes,
# filled square in the first only, filled triangle in the second only, open
# circle in neither. --bars draws the earlier per-position bar chart instead (any number of
# phenotypes); the scatter needs exactly two.
#
# --own (scatter only) encodes instead what decides the final model: every point a circle,
# coloured by the search that selected it, FILLED where P_ADD < threshold in the phenotype(s)
# whose search selected it (both, for a position selected in both) and OPEN where not - such a
# position is not independent in its own disease, which is why backward elimination drops it
# from that disease's final model (step 6: DRB1 26 in cd, DRB1 86 in uc). Open points are
# labelled with that P_ADD. Outputs get an _own suffix, beside the default scatter.
#
# --variance-only (scatter only) shows the variance and the selection, and no p-value: every
# point a circle coloured by the search that selected it, with no shape or legend for P_ADD -
# the variance is CHISQ_ADD-based, the same statistic as P_ADD, so the p-value only repeats it.
# The positions are the omnibus searches' selection; a position that backward elimination
# dropped from its own disease's final model (P_ADD >= threshold there, as in --own: DRB1 26 in
# cd, DRB1 86 in uc, present in the 16-position union) is drawn open and labelled "excluded
# from the final model", without its p-value. In the final union none is. Outputs get a
# _variance_only suffix, beside the default scatter.
#
# Usage: Rscript hla_plot_variance_explained_joint_aa_model.R <dir> [pval_threshold] [phenos] [--marginal] [--bars]
#
#   dir             where ${ph}_eur_union_p<thr>.{position,model}.txt are - the
#                   round directory, or an earlier run's condition/
#   pval_threshold  the <thr> of the union, default 5e-8; also the significance
#                   threshold of the fill
#   phenos          comma-separated, default cd,uc
#   --marginal      bars only: also mark each position's share alone (CHISQ_MARG / D0)
#                   as an open circle - how much of its marginal signal the others absorb
#   --bars          the per-position bar chart instead of the scatter
#   --liability     plot the variance explained on the liability scale instead of the
#                   deviance share (see LIABILITY SCALE below); outputs get a _liability suffix
#   --own           scatter: fill by significance in the selecting phenotype (see above)
#   --variance-only scatter: no p-value encoding, open only where excluded from the final model
#   --tag=<tag>     read ${ph}_eur_<tag>.{position,model}.txt instead of the union's
#                   ${ph}_eur_union_p<thr>, and name the outputs eur_<tag>_variance_explained -
#                   e.g. --tag=final_union_p5e-8 for the joint model of both diseases'
#                   final positions (hla_fine_mapping_README.md, step 7), or, one
#                   phenotype at a time with --bars, --tag=cd_final_p5e-8_it1 for a disease's
#                   own final model (step 6d); the title follows the tag
#
# Writes into dir: eur_<tag>_variance_explained_{scatter,bars}.{png,pdf}
# and eur_<tag>_variance_explained.txt, the plotted table (<tag> union_p<thr> by default). A copy of the .png/.pdf goes into the repo's plots/.
#
# LIABILITY SCALE (--liability). The same transform as the ancestry analysis,
# IIBDGC_GWAS/scripts/qc_imputation_analysis_step_4_onwards/step_67_proportion_of_variance_per_variant_per_ancestry.R:
# Lee, Goddard, Wray & Visscher (2012) Genet Epidemiol 36:214-224 from the observed-scale R2, with
# step 67's EUR prevalence. What differs is where R2obs comes from. Step 67 builds it from each
# index variant's beta and MAF, which is right for independent variants; here the positions are in
# strong LD and their joint betas are large and partly cancel across positions, so a per-position
# Var(sum_j b_j x_j) inflates them several-fold (cd DRB1 37 came out at ~1.5% instead of ~0.1%).
# Instead R2obs is the position's own leave-one-out statistic, CHISQ_ADD / N (a trend-test
# chi-square is N r2), which already accounts for the other positions; CHISQ_MARG / N for
# --marginal and CHISQ_ALL / N for the all-positions total. Shared variance is still in nobody's
# value, so the positions do not add up to the total. p in the transform is the sample's own
# case fraction, as R2obs is measured in this sample.

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

args <- commandArgs(TRUE)
marginal <- "--marginal" %in% args
bars <- "--bars" %in% args
liability <- "--liability" %in% args
own <- "--own" %in% args
variance_only <- "--variance-only" %in% args
if (variance_only && (bars || own)) stop("--variance-only is a scatter on its own: not with --bars or --own")
tag_arg <- sub("^--tag=", "", grep("^--tag=", args, value = TRUE))
args <- args[!args %in% c("--marginal", "--bars", "--liability", "--own", "--variance-only") & !grepl("^--tag=", args)]
if (length(args) < 1) stop("usage: hla_plot_variance_explained_joint_aa_model.R <dir> [pval_threshold] [phenos] [--marginal]")
dir <- args[1]
thr <- if (length(args) >= 2 && args[2] != "") args[2] else "5e-8"
phenos <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("cd", "uc")
alpha <- as.numeric(thr)
anc <- "eur"
tag <- if (length(tag_arg) == 1 && tag_arg != "") tag_arg else paste0("union_p", thr)
# what the positions are, for the titles
set_name <- if (tag == paste0("union_p", thr)) paste0("CD+UC union at ", thr) else
    if (grepl("^final_union", tag)) "joint model of the CD and UC final positions" else
    if (length(phenos) == 1 && grepl("final", tag)) paste0(toupper(phenos), " final model (own positions)") else tag

# categorical slots 1 and 2 of the reference palette, validated as a pair
cols <- setNames(c("#2a78d6", "#eb6834", "#1baf7a")[seq_along(phenos)], toupper(phenos))

binary_entropy <- function(p) -(p * log(p) + (1 - p) * log(1 - p))

# step 67's b_logit_to_r2_lib from the observed-scale R2 on: Lee et al. 2012 (see LIABILITY
# SCALE above). p is this sample's case fraction, which the chi-square-based R2obs depends on.
r2obs_to_r2_lib <- function(R2obs, k, p) {
    t <- qnorm(1 - k)
    z <- dnorm(t)
    C <- (k * (1 - k))^2 / (z^2 * p * (1 - p))
    theta <- z * (p - k) / (k * (1 - k)) * (z * (p - k) / (k * (1 - k)) - t)
    R2obs * C / (1 + R2obs * C * theta)
}
# step 67's pop_prevalence["eur", ] (Lewis et al. 2023, Gastroenterology)
pop_prevalence <- c(cd = 0.00300, uc = 0.00400)
if (liability && !all(phenos %in% names(pop_prevalence)))
    stop("no prevalence for ", paste(setdiff(phenos, names(pop_prevalence)), collapse = ", "))

dat <- rbindlist(lapply(phenos, function(ph) {
    pfx <- file.path(dir, paste0(ph, "_", anc, "_", tag))
    for (f in paste0(pfx, c(".position.txt", ".model.txt")))
        if (!file.exists(f)) stop("missing ", f, " - run its fit (4.1, or step 7) for ", ph, " first")
    pos <- fread(paste0(pfx, ".position.txt"))
    mod <- fread(paste0(pfx, ".model.txt"))
    n <- mod$N_USED; d0 <- 2 * n * binary_entropy(mod$N_CASE / n)
    out <- data.table(pheno = toupper(ph), AA_ID = pos$AA_ID, gene = pos$GENE, aa_pos = as.integer(pos$AA_POS),
               selected_in = pos$SELECTED_IN, dof = pos$DOF_ADD, p_add = pos$P_ADD,
               pct_unique = 100 * pos$CHISQ_ADD / d0, pct_marginal = 100 * pos$CHISQ_MARG / d0,
               pct_all = 100 * mod$CHISQ_ALL / d0, n_used = n, n_case = mod$N_CASE, d0 = d0)
    if (liability) {
        k <- pop_prevalence[[ph]]; p <- mod$N_CASE / n
        out[, `:=`(pct_liab = 100 * r2obs_to_r2_lib(pos$CHISQ_ADD / n, k, p),
                   pct_liab_marg = 100 * r2obs_to_r2_lib(pos$CHISQ_MARG / n, k, p),
                   pct_liab_all = 100 * r2obs_to_r2_lib(mod$CHISQ_ALL / n, k, p))]
    }
    out
}))
# what is plotted: the deviance share, or (--liability) the liability-scale variance
if (liability) {
    dat[, `:=`(value = pct_liab, value_marg = pct_liab_marg, value_all = pct_liab_all)]
    tag_out <- paste0(tag, "_liability")
    value_name <- "variance explained on the liability scale"
    value_caption <- paste0("Liability scale: each position's leave-one-out chi-square / N as the observed-scale R2, then Lee et al. 2012 as in step 67 of the GWAS;\nprevalence ",
                            paste(sprintf("%s %.1f%%", toupper(phenos), 100 * pop_prevalence[phenos]), collapse = ", "), ".")
    total_word <- "on the liability scale"
} else {
    dat[, `:=`(value = pct_unique, value_marg = pct_marginal, value_all = pct_all)]
    tag_out <- tag
    value_name <- "unique deviance explained"
    value_caption <- "Additive leave-one-out (section 4): 100 x deviance lost when the position is dropped / intercept-only deviance."
    total_word <- "of the deviance"
}

# genes: class I, then class II, then anything else; positions in sequence order
gene_order <- c("A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1")
gene_order <- c(intersect(gene_order, dat$gene), sort(setdiff(unique(dat$gene), gene_order)))
dat[, gene := factor(gene, levels = gene_order)]
dat[, pheno := factor(pheno, levels = toupper(phenos))]
dat[, label := factor(aa_pos, levels = rev(sort(unique(aa_pos))))]
dat[, significant := !is.na(p_add) & p_add < alpha]

out <- file.path(dir, paste0(anc, "_", tag_out, "_variance_explained"))
fig <- paste0(out, if (bars) "_bars" else "_scatter", if (own && !bars) "_own", if (variance_only) "_variance_only")
fwrite(dat[order(gene, aa_pos, pheno)][, .(pheno, AA_ID, gene, aa_pos, selected_in, dof, p_add, significant,
                                           pct_unique, pct_marginal, pct_all, n_used, n_case, value, value_all)],
       paste0(out, ".txt"), sep = "\t")

totals <- unique(dat[, .(pheno, value_all, n_used)])
subtitle <- paste0("All ", uniqueN(dat$AA_ID), " positions together: ",
                   paste(sprintf("%s %.2f%%", totals$pheno, totals$value_all), collapse = ", "),
                   " ", total_word, ".\nEach bar is what the position adds given the other ",
                   uniqueN(dat$AA_ID) - 1,
                   "; variance they share is in no bar, so the bars do not add up to it.")

if (!bars) {
    if (length(phenos) != 2) stop("the scatter needs exactly two phenotypes; use --bars for ", length(phenos))
    # labels that keep out of each other's way if ggrepel is installed, plain
    # labels just above the points otherwise
    repel <- suppressPackageStartupMessages(requireNamespace("ggrepel", quietly = TRUE))
    if (!repel) message("NOTE: ggrepel not installed - labels placed above the points, may overlap")
    label_layer <- if (repel)
        # every label tied to its point by a segment (min.segment.length 0), kept clear of all the
        # points, not just its own (point.size matches geom_point's size 3.2) - with a short label a
        # repelled name cannot end up beside another position's point
        ggrepel::geom_text_repel(aes(label = label), size = 3, colour = "#2b2a28", min.segment.length = 0,
                                 segment.colour = "#8f8d87", segment.size = 0.35, box.padding = 0.4,
                                 point.size = 3.2, point.padding = 0.15, force = 2, max.overlaps = Inf, seed = 1)
    else
        geom_text(aes(label = label), size = 3, colour = "#2b2a28", vjust = -1.1)
    ph <- levels(dat$pheno)
    w <- dcast(dat, AA_ID + gene + aa_pos + selected_in ~ pheno, value.var = c("value", "significant"))
    setnames(w, paste0(c("value_", "significant_"), rep(ph, each = 2)), c("x", "sx", "y", "sy"))
    w[, both := sx & sy]
    w <- w[order(gene, aa_pos)]
    w[, label := paste(gene, aa_pos)]
    # colour = the search(es) that selected the position, from SELECTED_IN
    sel_levels <- c(ph[1], ph[2], paste(ph, collapse = " and "))
    w[, selected := factor(ifelse(grepl(",", selected_in), sel_levels[3],
                           ifelse(toupper(selected_in) == ph[1], sel_levels[1], sel_levels[2])), levels = sel_levels)]
    sel_cols <- setNames(c("#2a78d6", "#eb6834", "#1baf7a"), sel_levels)  # slots 1-3, validated all-pairs
    # shape = where P_ADD is below the threshold: both, one phenotype only, neither
    sig_levels <- c(paste(ph, collapse = " and "), paste(ph[1], "only"), paste(ph[2], "only"), "neither")
    w[, sig := factor(ifelse(sx & sy, sig_levels[1], ifelse(sx, sig_levels[2], ifelse(sy, sig_levels[3], sig_levels[4]))),
                      levels = sig_levels)]
    sig_shapes <- setNames(c(21, 22, 24, 21), sig_levels)
    lim <- max(c(w$x, w$y), na.rm = TRUE) * 1.08
    pad <- 0.025 * lim                                        # so points at 0 are not cut by the axes
    # significant in the phenotype(s) whose search selected it - what the final model keeps
    w[, own_sig := fifelse(selected == sel_levels[3], sx & sy, fifelse(selected == sel_levels[1], sx, sy))]
    # one short line: a two-line label is placed as a block, which pulls the gene name away from its
    # point (2026-11-03: DRB1 86 / DRB1 26 read as labels of DRB1 96 / DRB1 47); the caption explains it
    if (variance_only) w[!(own_sig), label := paste0(label, " (excluded)")]
    if (own) {
        pw <- dcast(dat, AA_ID ~ pheno, value.var = "p_add")
        setnames(pw, ph, c("px", "py"))
        w <- merge(w, pw, by = "AA_ID", sort = FALSE)
        w[, own_p := fifelse(selected == sel_levels[1], px, fifelse(selected == sel_levels[2], py, pmax(px, py)))]
        own_levels <- c(paste0("yes - kept in the final model"), paste0("no - not independent: excluded"))
        w[, own_status := factor(fifelse(own_sig, own_levels[1], own_levels[2]), levels = own_levels)]
        w[!(own_sig), label := sprintf("%s\nexcluded: %s P_ADD %.2g", label, as.character(selected), own_p)]
        w <- w[order(gene, aa_pos)]
    }
    p <- ggplot(w, aes(x = x, y = y)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#9a9893", linewidth = 0.4) +
        (if (variance_only)
            geom_point(aes(colour = selected, fill = ifelse(own_sig, as.character(selected), NA)),
                       shape = 21, size = 3.2, stroke = 0.9)
        else if (own)
            geom_point(aes(colour = selected, shape = own_status, fill = ifelse(own_sig, as.character(selected), NA)),
                       size = 3.2, stroke = 0.9)
        else
            geom_point(aes(colour = selected, shape = sig, fill = ifelse(sig == "neither", NA, as.character(selected))),
                       size = 3.2, stroke = 0.9)) +
        label_layer +
        scale_colour_manual(values = sel_cols, name = "Selected by the search for", drop = FALSE,
                            guide = guide_legend(override.aes = list(fill = unname(sel_cols)))) +
        scale_fill_manual(values = sel_cols, na.value = "white", guide = "none") +
        (if (variance_only)
            NULL
        else if (own)
            scale_shape_manual(values = setNames(c(21, 21), own_levels),
                               name = paste0("P_ADD < ", thr, "\nin the disease that selected it"), drop = FALSE,
                               guide = guide_legend(override.aes = list(colour = "#52514e", fill = c("#52514e", "white"))))
        else
            scale_shape_manual(values = sig_shapes, name = paste0("P_ADD < ", thr, " in"), drop = FALSE,
                               guide = guide_legend(override.aes = list(colour = "#52514e",
                                                                        fill = c(rep("#52514e", 3), "white"))))) +
        coord_equal(xlim = c(-pad, lim), ylim = c(-pad, lim), expand = FALSE) +
        labs(x = paste0(ph[1], ": ", value_name, " (%)"),
             y = paste0(ph[2], ": ", value_name, " (%)"),
             title = paste0("HLA amino acid positions, ", set_name),
             subtitle = paste0("Variance each position explains given the other ", nrow(w) - 1, ". ",
                               "All ", nrow(w), " together: ", paste(sprintf("%s %.2f%%", totals$pheno, totals$value_all), collapse = ", "), " ", total_word, ".\n",
                               "Above the dashed line the position adds more to ", ph[2], ", below it more to ", ph[1], "."),
             caption = paste0(value_caption, "\n",
                              "Colour: the phenotype whose stepwise search selected the position. ",
                              if (variance_only) paste0("\nThe value in the other phenotype is the same position's variance in this joint model, not a selection in it.\n",
                                                        if (any(!w$own_sig)) "Open, \"(excluded)\": dropped from its phenotype's final model by backward elimination.\n" else "")
                              else if (own) paste0("\nFilled: P_ADD < ", thr, " in that phenotype (given the other ", nrow(w) - 1, "); open: not, so dropped from its final model by backward elimination.\n")
                              else paste0("Shape: where P_ADD < ", thr, ".\n"),
                              "Samples: ", paste(sprintf("%s %s", totals$pheno, format(totals$n_used, big.mark = ",")), collapse = ", "), ".")) +
        theme_minimal(base_size = 10) +
        theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e5e0", linewidth = 0.3),
              legend.position = "right", plot.title.position = "plot",
              plot.caption = element_text(colour = "#52514e", hjust = 0), plot.subtitle = element_text(colour = "#52514e"))
    ggsave(paste0(fig, ".png"), p, width = 8, height = 7.2, dpi = 300, bg = "white")
    ggsave(paste0(fig, ".pdf"), p, width = 8, height = 7.2)
} else {
    dodge <- position_dodge(width = 0.8)
    # the first phenotype on top within each position, as in the legend: dodge
    # stacks groups bottom-up, so the group order is the reverse of the legend's
    dat[, dodge_group := factor(pheno, levels = rev(levels(pheno)))]
    p <- ggplot(dat, aes(y = label, x = value, group = dodge_group)) +
        geom_col(aes(fill = ifelse(significant, as.character(pheno), NA), colour = pheno),
                 position = dodge, width = 0.66, linewidth = 0.5) +
        scale_fill_manual(values = cols, na.value = "white", guide = "none") +
        scale_colour_manual(values = cols, name = NULL,
                            guide = guide_legend(override.aes = list(fill = unname(cols)))) +
        facet_grid(gene ~ ., scales = "free_y", space = "free_y", switch = "y") +
        scale_x_continuous(expand = expansion(mult = c(0, 0.04))) +
        labs(x = if (liability) "Variance explained on the liability scale (%)" else "Unique deviance explained, % of the intercept-only deviance",
             y = NULL,
             title = paste0("HLA amino acid positions, ", set_name, ": variance explained given the others"),
             subtitle = subtitle,
             caption = paste0(value_caption, "\n",
                              "Filled: P_ADD < ", thr, "; outlined: not. Samples: ",
                              paste(sprintf("%s %s", totals$pheno, format(totals$n_used, big.mark = ",")), collapse = ", "), ".")) +
        theme_minimal(base_size = 10) +
        theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
              panel.grid.major.x = element_line(colour = "#e6e5e0", linewidth = 0.3),
              strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold"),
              axis.text.y = element_text(colour = "#52514e"), legend.position = "top", legend.justification = "left",
              plot.title.position = "plot", plot.caption = element_text(colour = "#52514e", hjust = 0),
              plot.subtitle = element_text(colour = "#52514e"))
    if (marginal)
        p <- p + geom_point(aes(x = value_marg, colour = pheno), position = dodge, shape = 21, fill = "white",
                            size = 2, stroke = 0.6, show.legend = FALSE)

    h <- 1.6 + 0.32 * uniqueN(dat$AA_ID) * max(1, length(phenos) / 2) + 0.25 * uniqueN(dat$gene)
    ggsave(paste0(fig, ".png"), p, width = 8, height = h, dpi = 300, bg = "white")
    ggsave(paste0(fig, ".pdf"), p, width = 8, height = h)
}

# a copy into the repo's plots/, found from this script's own path
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) == 1) {
    plots <- file.path(dirname(dirname(normalizePath(script))), "plots")
    if (dir.exists(plots)) file.copy(paste0(fig, c(".png", ".pdf")), plots, overwrite = TRUE)
}
cat("written:", paste0(fig, c(".png", ".pdf")), paste0(out, ".txt"), "\n")
