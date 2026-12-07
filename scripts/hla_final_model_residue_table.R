# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
#
# hla_final_model_residue_table.R - the per-residue effects of each disease's final model
# (hla_fine_mapping_README.md, step 6e / the final-model block after 4.3).
#
# Reads, per phenotype, the latest backward-elimination fit of hla_joint_additive_loo.R,
# <dir>/${ph}_eur_${ph}_final_p<thr>_it<N>.{residue,position}.txt (the highest N, as 6c), and
# writes one row per tested residue: its effect in the final joint model (log-odds BETA, SE,
# Wald 95% CI, OR and its 95% CI, Wald P), the position's leave-one-out P (P_POSITION = P_ADD,
# the position-level test the results quote), the residue frequencies and AR2. Alongside, the
# MARGINAL effects (columns *_MARG): the same residue with its position fitted alone,
# pheno ~ AA_k + covars, and the position's marginal LRT P (P_POSITION_MARG = P_MARG) - for
# showing which effects the other positions strengthen or weaken. And the joint effects BEFORE
# backward elimination (columns *_OWN), from the fit of all the positions the disease's stepwise
# search selected, <dir>/${ph}_eur_${ph}_own_p<thr> (step 2/6a): the rows of a dropped position
# (IN_FINAL = FALSE) have only these and the marginal columns; for the others they show how much
# the effect moves when the dropped positions go.
#
# BETA is against the position's reference group, REF_GROUP: the reference residue plus any
# residues pooled into it for being below the MAF threshold. Every tested residue is kept, not
# only those below 5e-8 - a residue's effect only reads against the shared baseline. The
# effects are adjusted for the other positions of the same final model; at DRB1 some depend on
# which other DRB1 positions are in it (step 8), which the table legend should say.
#
# Usage: Rscript hla_final_model_residue_table.R <dir> [pval_threshold] [phenos]
#   dir             where the final fits are (${cond}/own_list)
#   pval_threshold  the <thr> in the file names, default 5e-8
#   phenos          comma-separated, default cd,uc
#
# Writes <dir>/final_models_residue_effects.tsv, its column guide final_models_residue_effects.README.md,
# and prints a compact version.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(TRUE)
if (length(args) < 1) stop("usage: hla_final_model_residue_table.R <dir> [pval_threshold] [phenos]")
dir <- args[1]
thr <- if (length(args) >= 2 && args[2] != "") args[2] else "5e-8"
phenos <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("cd", "uc")
anc <- "eur"
z <- qnorm(0.975)

# one row per tested residue of a fit: its joint (Wald) and marginal effects with 95% CIs, the
# position's leave-one-out and marginal P, and its reference group
residues <- function(pfx) {
    for (f in paste0(pfx, c(".residue.txt", ".position.txt")))
        if (!file.exists(f)) stop("missing ", f)
    res <- fread(paste0(pfx, ".residue.txt"))
    pos <- fread(paste0(pfx, ".position.txt"))
    ref <- res[ROLE %in% c("reference", "below_maf"), .(REF_GROUP = paste(RESIDUE, collapse = "/")), by = AA_ID]
    r <- merge(res[ROLE == "tested"], ref, by = "AA_ID", all.x = TRUE)
    r <- merge(r, pos[, .(AA_ID, GENE, AA_POS, P_POSITION = P_ADD, P_POSITION_MARG = P_MARG)], by = "AA_ID")
    r[, `:=`(BETA_L95 = BETA - z * SE, BETA_U95 = BETA + z * SE)]
    r[, `:=`(OR = exp(BETA), OR_L95 = exp(BETA_L95), OR_U95 = exp(BETA_U95))]
    r[, `:=`(BETA_MARG_L95 = BETA_MARG - z * SE_MARG, BETA_MARG_U95 = BETA_MARG + z * SE_MARG)]
    r[, `:=`(OR_MARG = exp(BETA_MARG), OR_MARG_L95 = exp(BETA_MARG_L95), OR_MARG_U95 = exp(BETA_MARG_U95))]
    list(res = r, pos = pos)
}
desc <- c("AA_ID", "GENE", "AA_POS", "RESIDUE", "REF_GROUP", "FREQ_CASE", "FREQ_CTRL", "AR2")
joint <- c("BETA", "SE", "BETA_L95", "BETA_U95", "OR", "OR_L95", "OR_U95", "PVALUE", "P_POSITION")
# the *_OWN names follow the *_MARG ones: BETA_OWN, OR_OWN_L95, PVALUE_OWN, P_POSITION_OWN
own_names <- sub("(_[LU]95)?$", "_OWN\\1", joint)
marg <- c("BETA_MARG", "SE_MARG", "BETA_MARG_L95", "BETA_MARG_U95", "OR_MARG", "OR_MARG_L95", "OR_MARG_U95",
          "PVALUE_MARG", "P_POSITION_MARG")

out <- rbindlist(lapply(phenos, function(ph) {
    pat <- paste0("^", ph, "_", anc, "_", ph, "_final_p", thr, "_it([0-9]+)\\.residue\\.txt$")
    its <- list.files(dir, pattern = pat)
    if (length(its) == 0) stop(ph, ": no final-model .residue.txt in ", dir, " - run the elimination step (step 6b) first")
    pfx <- file.path(dir, sub("\\.residue\\.txt$", "", its[which.max(as.integer(sub(pat, "\\1", its)))]))
    own_pfx <- file.path(dir, paste0(ph, "_", anc, "_", ph, "_own_p", thr))
    fin <- residues(pfx)
    own <- residues(own_pfx)
    if (any(fin$pos$P_ADD >= as.numeric(thr), na.rm = TRUE))
        stop(ph, ": ", basename(pfx), " still has P_ADD >= ", thr, " - not final, run the elimination step first")
    dropped <- setdiff(own$pos$AA_ID, fin$pos$AA_ID)
    message(ph, ": final model ", basename(pfx), ", ", nrow(fin$pos), " position(s); before elimination ",
            basename(own_pfx), ", ", nrow(own$pos), " - dropped: ", if (length(dropped)) paste(dropped, collapse = ", ") else "none")

    # every residue of either model, by marker: the final model's joint effects, the joint
    # effects before elimination (*_OWN), and the marginal ones (the same in both fits)
    f <- fin$res[, c("MARKER", desc, joint, marg), with = FALSE]
    o <- own$res[, c("MARKER", desc, joint, marg), with = FALSE]
    setnames(o, joint, own_names)
    r <- merge(f, o, by = "MARKER", all = TRUE, suffixes = c("", ".own"))
    for (v in c(desc, marg)) r[is.na(get(v)), (v) := get(paste0(v, ".own"))]
    r[, grep("\\.own$", names(r), value = TRUE) := NULL]
    r[, `:=`(PHENO = toupper(ph), IN_FINAL = MARKER %in% fin$res$MARKER, MODEL = basename(pfx), MODEL_OWN = basename(own_pfx))]
    r[order(GENE, AA_POS, PVALUE_OWN), c("PHENO", desc[1:3], "MARKER", desc[4:8], "IN_FINAL", joint, own_names,
                                       marg, "MODEL", "MODEL_OWN"), with = FALSE]
}))

# "OR (lo-hi)" for the printout, "-" where the residue is not in that model
ci <- function(or, lo, hi) ifelse(is.na(or), "-", sprintf("%.2f (%.2f-%.2f)", or, lo, hi))

f_out <- file.path(dir, "final_models_residue_effects.tsv")
fwrite(out, f_out, sep = "\t")
print(out[, .(PHENO, GENE, AA_POS, RESIDUE, REF_GROUP, AR2 = signif(AR2, 2), BETA = signif(BETA, 3), SE = signif(SE, 3),
              OR_95CI = ci(OR, OR_L95, OR_U95), P = signif(PVALUE, 3),
              P_POSITION = signif(P_POSITION, 3),
              IN_FINAL, OR_OWN_95CI = ci(OR_OWN, OR_OWN_L95, OR_OWN_U95), P_OWN = signif(PVALUE_OWN, 3),
              OR_MARG_95CI = ci(OR_MARG, OR_MARG_L95, OR_MARG_U95), P_MARG = signif(PVALUE_MARG, 3))], nrows = 500)
cat("written:", f_out, "\n")

# the column guide, next to the table so the two travel together
readme <- c(
"# final_models_residue_effects.tsv",
"",
paste0("Written by scripts/hla_final_model_residue_table.R (IIBDGC_GWAS_HLA_2026) from ", dir, ", ", format(Sys.time(), "%Y-%m-%d"), "."),
"Source: hla_fine_mapping_README.md, step 6e / the final-model block after section 4.3.",
"",
"One row per tested residue (amino acid) at each HLA position of a disease's final model, or of",
"its model before backward elimination. Three sets of effects per residue, all from additive",
"logistic regressions (residue dosage 0/1/2) on the whole cohort, adjusted for the same",
"covariates as the fine-mapping, fitted by scripts/hla_joint_additive_loo.R:",
"",
"- JOINT, final model (no suffix): all of the disease's final positions fitted together, after",
"  backward elimination at P < 5e-8 (files <ph>_eur_<ph>_final_p5e-8_it<N>). The main result.",
"- JOINT, before elimination (suffix _OWN): all the positions the disease's stepwise search",
"  selected, before backward elimination (files <ph>_eur_<ph>_own_p5e-8).",
"- MARGINAL (suffix _MARG): the residue's position fitted alone, pheno ~ position + covariates.",
"",
"Every effect is relative to the position's reference group (REF_GROUP), and every tested residue",
"is listed - not only the significant ones - because each residue only reads against that shared",
"baseline. Joint effects are adjusted for the other positions of the same model; at HLA-DRB1 some",
"depend on which other DRB1 positions are in it.",
"",
"## Columns",
"",
"| Column | Meaning |",
"|---|---|",
"| PHENO | Disease: CD or UC |",
"| AA_ID | Amino-acid position ID: AA_<gene>_<position>_<bp>, bp on hg19 (the HLA-TAPAS reference, not the GWAS build) |",
"| GENE | HLA gene |",
"| AA_POS | Amino-acid position, HLA-TAPAS (IMGT) numbering of the mature protein; negative = leader peptide |",
"| MARKER | Residue marker ID in the imputed VCF (AA_ID plus the residue) |",
"| RESIDUE | The residue tested (one-letter amino-acid code) |",
"| REF_GROUP | The baseline the effects are against: the position's most frequent residue, plus residues pooled with it for being below the MAF threshold (0.005), separated by '/'. Chromosomes carrying no residue at the position are pooled into it too |",
"| FREQ_CASE | Residue frequency in cases (dosage / 2N) |",
"| FREQ_CTRL | Residue frequency in controls |",
"| AR2 | Imputation dosage r2 of the residue marker (INFO/AR2); below ~0.5 read the effect with caution |",
"| IN_FINAL | TRUE if the residue's position is in the final model; FALSE for a position dropped by backward elimination (only the _OWN and _MARG columns are filled) |",
"| BETA | Log-odds ratio per copy of the residue, final joint model |",
"| SE | Standard error of BETA |",
"| BETA_L95, BETA_U95 | Wald 95% confidence interval of BETA (BETA -/+ 1.96 SE) |",
"| OR | Odds ratio, exp(BETA) |",
"| OR_L95, OR_U95 | 95% confidence interval of OR |",
"| PVALUE | Wald P of the residue, final joint model |",
"| P_POSITION | Likelihood-ratio P of the whole position given the other final positions (leave-one-out: final model vs final model without the position). The position-level P quoted in the text |",
"| BETA_OWN, SE_OWN, BETA_OWN_L95, BETA_OWN_U95, OR_OWN, OR_OWN_L95, OR_OWN_U95, PVALUE_OWN | As above, in the joint model before backward elimination |",
"| P_POSITION_OWN | Leave-one-out likelihood-ratio P of the position in the model before elimination (what elimination was decided on) |",
"| BETA_MARG, SE_MARG, BETA_MARG_L95, BETA_MARG_U95, OR_MARG, OR_MARG_L95, OR_MARG_U95, PVALUE_MARG | As above, with the position fitted alone (plus covariates) |",
"| P_POSITION_MARG | Likelihood-ratio P of the position alone vs covariates only |",
"| MODEL | File prefix of the final-model fit the joint columns come from |",
"| MODEL_OWN | File prefix of the pre-elimination fit the _OWN columns come from |",
"",
"Rows are ordered by PHENO, GENE, AA_POS, then PVALUE_OWN. A P value below ~1e-308 can show as 0 (double-precision limit).")
writeLines(readme, sub("\\.tsv$", ".README.md", f_out))
cat("written:", sub("\\.tsv$", ".README.md", f_out), "\n")
