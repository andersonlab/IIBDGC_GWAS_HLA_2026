# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
#
# hla_haplotype_results_table.R - the results table of step 13b (hla_fine_mapping_README.md,
# Result 13b): the final models' joint haplotypes, one row per haplotype, with their classical
# alleles named by Result 13's rule.
#
# Reads, per phenotype, <dir>/${ph}_final_haplotype_alleles.tsv (hla_haplotypes_to_alleles.R: one
# row per haplotype x gene) and <dir>/${ph}_eur_joint_haplo_${ph}_final.omnibus.txt (the joint
# haplotype fit: samples used and dropped, DOF, omnibus P), and writes
#
#   <out>.tsv           one row per haplotype, cd and uc: PHENO, HAPLOTYPE (every final-model
#                       position with its residue, e.g. "A 163T | B 80N 116F | DRB1 37S 70Q 85A 96E |
#                       DQB1 37Y"; "<pos>-" = the position's all-absent class), ROLE (reference / haplotype), FREQ, OR and its Wald 95% CI, P, GW_SIG
#                       (P < 5e-8), LABEL (the haplotype as the text names it), then per gene
#                       <GENE>_RESIDUES, <GENE>_ALLELE, <GENE>_ALLELE_BASIS, NOTES, BETA, SE and
#                       HAPLO_ID (the haplotype's number in the 13b read-out and .haplo.txt)
#   <out>.footnote.txt  the fit per phenotype and the caveats the table needs beside it
#
# Allele naming, per haplotype x gene, from its compatible alleles (ALLELES, ranked by cohort
# frequency; FREQ_ALLELES their summed frequency) - Result 13's rule as a threshold:
#   one allele, or the top one >= --dominant (0.9) of the set's frequency   -> the allele      (basis "single" / "dominant")
#   the top two >= --dominant together                                      -> "<a> or <b>"    (basis "two")
#   the top one >= --mostly (0.5)                                           -> "mostly <allele>" (basis "mostly")
#   otherwise                                                               -> residues only   (basis "broad")
# and no allele at all (residues only) where the residue has no allele (NO_MATCH, the x rows:
# basis "no_allele") or where the compatible alleles are rarer in sum than the haplotype (the
# NOTE rows: basis "note_rarer"). Positions the haplotype leaves unconstrained (MISSING_POS)
# are noted. The frequencies are marginal - each allele's in the cohort, not on the haplotype.
#
# Usage: Rscript hla_haplotype_results_table.R <dir> <phenos> <out_prefix> [--dominant=0.9] [--mostly=0.5] [--gw=5e-8]
#   dir        the 13b output directory (${pcond}/own_list)
#   phenos     comma-separated, e.g. cd,uc
#   out_prefix e.g. ${own}/final_haplotype_results_table

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(name, default) {
    a <- grep(paste0("^--", name, "="), args, value = TRUE)
    if (length(a)) as.numeric(sub(".*=", "", a[1])) else default
}
dominant <- opt("dominant", 0.9)
mostly   <- opt("mostly", 0.5)
gw       <- opt("gw", 5e-8)
args <- args[!grepl("^--", args)]
if (length(args) != 3) stop("usage: hla_haplotype_results_table.R <dir> <phenos> <out_prefix> [--dominant=0.9] [--mostly=0.5] [--gw=5e-8]")
dir    <- args[1]
phenos <- strsplit(args[2], ",")[[1]]
out    <- args[3]
if (!(mostly > 0 && mostly <= dominant && dominant <= 1)) stop("need 0 < --mostly <= --dominant <= 1")

gene_order <- c("A", "C", "B", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1")   # along chromosome 6

# "DRB1*15:01 (0.143), DRB1*15:02 (0.008)" -> data.table(allele, af)
parse_alleles <- function(s) {
    if (is.na(s) || !nzchar(s)) return(data.table(allele = character(0), af = numeric(0)))
    p <- trimws(strsplit(s, ",")[[1]])
    m <- regmatches(p, regexec("^(\\S+\\*[0-9:]+) *\\(([0-9.eE-]+)\\)", p))
    ok <- lengths(m) == 3
    data.table(allele = vapply(m[ok], `[`, "", 2), af = as.numeric(vapply(m[ok], `[`, "", 3)))
}

name_allele <- function(r) {
    if (nzchar(r$NO_MATCH)) return(list(ALLELE = "", BASIS = "no_allele"))
    if (r$N_ALLELES == 0)   return(list(ALLELE = "", BASIS = "no_allele"))
    if (!is.na(r$FREQ_ALLELES) && !is.na(r$FREQ) && r$FREQ_ALLELES + 1e-6 < r$FREQ)
        return(list(ALLELE = "", BASIS = "note_rarer"))
    a <- parse_alleles(r$ALLELES)
    if (!nrow(a)) return(list(ALLELE = "", BASIS = "broad"))         # none listed (all below --min-af)
    tot <- if (!is.na(r$FREQ_ALLELES) && r$FREQ_ALLELES > 0) r$FREQ_ALLELES else sum(a$af)
    sh1 <- a$af[1] / tot
    sh2 <- if (nrow(a) > 1) sum(a$af[1:2]) / tot else sh1
    if (r$N_ALLELES == 1)  return(list(ALLELE = a$allele[1], BASIS = "single"))
    if (sh1 >= dominant)   return(list(ALLELE = a$allele[1], BASIS = "dominant"))
    if (sh2 >= dominant)   return(list(ALLELE = paste(a$allele[1], "or", sub(".*\\*", "*", a$allele[2])), BASIS = "two"))
    if (sh1 >= mostly)     return(list(ALLELE = paste("mostly", a$allele[1]), BASIS = "mostly"))
    list(ALLELE = "", BASIS = "broad")
}

fmt <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, digits = d, format = "fg", flag = "#"))
fmtp <- function(x) ifelse(is.na(x), "", formatC(x, digits = 2, format = "e"))

tables <- list(); foot <- character(0)
for (ph in phenos) {
    f <- file.path(dir, paste0(ph, "_final_haplotype_alleles.tsv"))
    if (!file.exists(f)) stop(ph, ": ", f, " is missing - run step 13b first")
    d <- fread(f, colClasses = list(character = c("MISSING_POS", "NO_MATCH", "ALLELES", "RESIDUES")))
    for (col in c("MISSING_POS", "NO_MATCH", "ALLELES")) d[is.na(get(col)), (col) := ""]
    nm <- rbindlist(lapply(seq_len(nrow(d)), function(i) as.data.table(name_allele(d[i]))))
    d[, c("ALLELE", "BASIS") := nm]

    # per haplotype: the fit (identical on each of its gene rows) and the per-gene columns
    h <- d[, .(FREQ = FREQ[1], BETA = BETA[1], SE = SE[1], PVALUE = PVALUE[1]), by = HAPLO_ROW]
    h[, ROLE := ifelse(is.na(BETA), "reference", "haplotype")]
    h[, `:=`(OR = exp(BETA), OR_L95 = exp(BETA - 1.96 * SE), OR_U95 = exp(BETA + 1.96 * SE))]
    h[ROLE == "reference", OR := 1]
    genes <- intersect(gene_order, unique(d$GENE)); genes <- c(genes, setdiff(sort(unique(d$GENE)), genes))
    for (g in genes) {
        dg <- d[GENE == g, .(HAPLO_ROW, RES = RESIDUES, AL = ALLELE, BA = BASIS)]
        setnames(dg, c("RES", "AL", "BA"), paste0(g, c("_RESIDUES", "_ALLELE", "_ALLELE_BASIS")))
        h <- merge(h, dg, by = "HAPLO_ROW", all.x = TRUE)
    }
    # the label: the allele where one is named, else the residues; class II first, as the text
    lab_order <- c(intersect(c("DRB1", "DQA1", "DQB1", "DPA1", "DPB1"), genes), setdiff(genes, c("DRB1", "DQA1", "DQB1", "DPA1", "DPB1")))
    h[, LABEL := apply(.SD, 1, function(x) {
        parts <- vapply(lab_order, function(g) {
            al <- x[[paste0(g, "_ALLELE")]]; rs <- x[[paste0(g, "_RESIDUES")]]
            if (!is.na(al) && nzchar(al)) al else if (!is.na(rs) && nzchar(rs)) paste(g, rs) else ""
        }, "")
        paste(parts[nzchar(parts)], collapse = " ; ")
    }), .SDcols = names(h)]
    notes <- d[, .(NOTES = paste(c(
        if (any(BASIS == "note_rarer")) paste0(paste(GENE[BASIS == "note_rarer"], collapse = ","), ": compatible alleles rarer in sum than the haplotype - by residues"),
        if (any(BASIS == "no_allele"))  paste0(paste(GENE[BASIS == "no_allele"], collapse = ","), ": a residue no allele has (", paste(NO_MATCH[BASIS == "no_allele"], collapse = ","), ") - by residues"),
        if (any(nzchar(MISSING_POS)))   paste0(paste(GENE[nzchar(MISSING_POS)], collapse = ","), ": position(s) ", paste(MISSING_POS[nzchar(MISSING_POS)], collapse = ","), " unconstrained (all-absent class)")
        ), collapse = "; ")), by = HAPLO_ROW]
    h <- merge(h, notes, by = "HAPLO_ROW", all.x = TRUE)
    h[, GW_SIG := ifelse(ROLE == "reference", "", ifelse(!is.na(PVALUE) & PVALUE < gw, "yes", "no"))]
    h[, PHENO := toupper(ph)]
    # the haplotype itself: every final-model position with its residue, gene by gene along
    # chromosome 6; a position in its all-absent class (none of its tested residues) as "<pos>-"
    hap <- d[, {
        tok <- c(if (nzchar(RESIDUES)) strsplit(RESIDUES, " ")[[1]] else character(0),
                 if (nzchar(MISSING_POS)) paste0(strsplit(MISSING_POS, " ")[[1]], "-") else character(0))
        tok <- tok[order(as.integer(sub("[^0-9].*$", "", tok)))]
        .(GTOK = paste(GENE, paste(tok, collapse = " ")))
    }, by = .(HAPLO_ROW, GENE)]
    hap[, GORD := match(GENE, c(gene_order, setdiff(sort(unique(GENE)), gene_order)))]
    setorder(hap, HAPLO_ROW, GORD)
    h <- merge(h, hap[, .(HAPLOTYPE = paste(GTOK, collapse = " | ")), by = HAPLO_ROW], by = "HAPLO_ROW", all.x = TRUE)
    setorder(h, PVALUE, na.last = FALSE)                        # reference (no P) first, then by P
    h[ROLE == "reference", PVALUE := NA]
    tables[[ph]] <- h

    # the fit, for the footnote
    om <- file.path(dir, paste0(ph, "_eur_joint_haplo_", ph, "_final.omnibus.txt"))
    if (file.exists(om)) {
        o <- fread(om)
        foot <- c(foot, sprintf("%s: %d joint haplotypes (DOF %d), omnibus P %s; %d of %d samples fitted (%d cases, %d controls), %d (%.1f%%) dropped by the haplotype MAF filter; reference haplotype frequency %.3f.",
            toupper(ph), o$N_HAPLO[1], o$DOF[1], if (o$PVALUE[1] < 1e-300) "< 1e-300" else fmtp(o$PVALUE[1]),
            o$N_USED[1], o$N_SAMPLES[1], o$N_CASE[1], o$N_CTRL[1], o$N_DROPPED_MAF[1],
            100 * o$N_DROPPED_MAF[1] / o$N_SAMPLES[1], o$REF_FREQ[1]))
    } else foot <- c(foot, paste0(toupper(ph), ": no omnibus file (", om, ") - fit numbers not written"))
    message(sprintf("%s: %d haplotypes (%d at P < %g), alleles named: %s", ph, nrow(h), sum(h$GW_SIG == "yes"), gw,
                    paste(names(table(d$BASIS)), table(d$BASIS), sep = " ", collapse = ", ")))
}

res <- rbindlist(tables, fill = TRUE)
lead <- c("PHENO", "HAPLOTYPE", "ROLE", "FREQ", "OR", "OR_L95", "OR_U95", "PVALUE", "GW_SIG", "LABEL")
gcols <- unlist(lapply(c(intersect(gene_order, sub("_RESIDUES$", "", grep("_RESIDUES$", names(res), value = TRUE))),
                         setdiff(sub("_RESIDUES$", "", grep("_RESIDUES$", names(res), value = TRUE)), gene_order)),
                       function(g) paste0(g, c("_RESIDUES", "_ALLELE", "_ALLELE_BASIS"))))
res[, HAPLO_ID := HAPLO_ROW]                                   # the haplotype's number in the 13b read-out / .haplo.txt
res <- res[, c(lead, gcols, "NOTES", "BETA", "SE", "HAPLO_ID"), with = FALSE]
for (col in gcols) res[is.na(get(col)), (col) := ""]
fwrite(res, paste0(out, ".tsv"), sep = "\t", na = "", quote = FALSE)   # no field holds a tab; empty cells stay empty, not ""

foot <- c(foot, "",
    "Joint haplotypes of each disease's final model (HLA-TAPAS omnibus_test_haplo, covariates only); OR and Wald 95% CI against the reference haplotype; GW_SIG = P < 5e-8.",
    sprintf("Alleles from HLA-TAPAS' amino acid dictionary: per gene, the 2-field alleles carrying the haplotype's residue at every one of that gene's positions, ranked by cohort frequency. Named where one allele, or one with >= %.0f%% of the set's frequency (ALLELE_BASIS single/dominant); two named where the top two have >= %.0f%%; 'mostly' where the top one has >= %.0f%%; otherwise residues only (broad).", 100 * dominant, 100 * dominant, 100 * mostly),
    "Allele and amino acid markers were imputed separately; allele frequencies are marginal (cohort), not on the haplotype; a haplotype without a consistent allele call is reported by its residues (note_rarer, no_allele).",
    "Samples whose haplotypes fall below the MAF filter are dropped from the fit, so the ORs describe the samples kept (see the per-disease line above).")
writeLines(foot, paste0(out, ".footnote.txt"))
message("written: ", out, ".tsv ", out, ".footnote.txt")
