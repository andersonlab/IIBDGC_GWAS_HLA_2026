#!/usr/bin/env Rscript
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_joint_haplotype_assoc.R - section 3 of hla_fine_mapping_README.md.
#
# One logistic model for the joint haplotype across a list of amino acid
# positions, possibly from different genes:
#
#   pheno ~ joint_haplotype_counts + covars
#
# with a Wald p-value per haplotype against a reference haplotype, and one
# omnibus LRT for the whole joint haplotype against pheno ~ covars. The
# covariates are the fixed ${ph}_${anc_sample}_with_array.covars and nothing
# else: no --condition, no AA dosages.
#
# THE MODEL IS HLA-TAPAS' OWN, NOT A COPY OF IT. The functions are loaded from
# run_omnibus_test_LOGISTIC.R inside the container by parsing the file and
# evaluating only its library()/options() calls and function definitions -
# the file cannot be source()d, it ends by parsing argv and running main(). The
# list of positions then goes through omnibus_test_haplo() as a single
# "position" whose markers are all of theirs, which is what --exhaustive does
# for combinations within one gene. So haplotype building (get_haplo), the MAF
# filter, the sample dropping, the reference choice (^A+$ if it survives the
# filter, else the most frequent) and the fit are exactly the ones the rounds
# used.
#
# INPUT is not the phased VCF but the listed positions' markers pulled out of it
# by the wrapper (hla_joint_haplotype_assoc.sh), composites included - they are
# dropped here, as the rounds dropped them:
#
#   bcftools view -i 'ID~"^AA_DRB1_70_32551952_"||...' $vcf -Ou \
#     | bcftools query -H -f '%ID\t%REF\t%ALT[\t%GT]\n'
#
# That is a few dozen rows, not the whole VCF the omnibus loads, which is the
# difference between minutes and the 400 GB / half-day of a round. The rows are
# rewritten here as a Beagle-layout file so that HLA-TAPAS' own read_data()
# reads them - and with them the .fam, .pheno and .covars - unchanged.
#
# Outputs, <out> being --out:
#
#   <out>.haplo.txt    one row per haplotype that cleared the MAF filter,
#                      the reference included (ROLE=reference, no fit), with
#                      case/control counts over the samples actually fitted
#   <out>.omnibus.txt  one row: the omnibus LRT, the reference, the sample
#                      accounting, and any warning glm raised
#
# Exits non-zero, with nothing written, if the rebuild here disagrees with what
# omnibus_test_haplo() fitted - the counts would then describe other haplotypes.

suppressPackageStartupMessages(library(argparse))

parser <- ArgumentParser(description = "Joint-haplotype association over a list of AA positions, through HLA-TAPAS omnibus_test_haplo()")
parser$add_argument("--gt", required = TRUE,
                    help = "bcftools query -H output (ID, REF, ALT, then one GT column per sample) over the listed positions' markers")
parser$add_argument("--aa-ids", required = TRUE,
                    help = "file with one AA_ID per line (AA_<GENE>_<AA_POS>_<POS>), in the order they should be reported")
parser$add_argument("--fam", required = TRUE)
parser$add_argument("--pheno", required = TRUE)
parser$add_argument("--covars", required = TRUE)
parser$add_argument("--out", required = TRUE, help = "output prefix")
parser$add_argument("--maf-threshold", type = "double", default = 0.005,
                    help = "must match the --maf-threshold of the rounds (0.005)")
parser$add_argument("--tapas-script", default = "/opt/HLA-TAPAS/HLAassoc/src/run_omnibus_test_LOGISTIC.R",
                    help = "HLA-TAPAS R script whose functions are loaded")

main <- function(args) {

    ############################################################################
    # HLA-TAPAS functions
    ############################################################################

    # into their own environment, so nothing in the file can shadow ours; its
    # parent is the global one, so the functions still find each other and the
    # packages the file attaches (rcompanion for nagelkerke, stringr, dplyr...)
    tapas <- new.env()
    for (e in parse(args$tapas_script, keep.source = FALSE)) {
        if (!is.call(e)) next
        op <- as.character(e[[1]])[1]
        is_fun <- op %in% c("<-", "=") && length(e) == 3 &&
                  is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))
        if (op %in% c("library", "options") || is_fun) suppressPackageStartupMessages(eval(e, tapas))
    }

    needed <- c("read_data", "logit", "get_haplo", "haplo_to_aa", "get_covs",
                "glm_obj_base_haplo", "omnibus_test_haplo")
    absent <- needed[!vapply(needed, exists, logical(1), envir = tapas, inherits = FALSE)]
    if (length(absent) > 0)
        stop("not defined by ", args$tapas_script, ": ", paste(absent, collapse = ", "))

    ############################################################################
    # Positions and markers
    ############################################################################

    aa_ids <- trimws(readLines(args$aa_ids))
    aa_ids <- aa_ids[aa_ids != ""]
    if (length(aa_ids) == 0) stop("no AA_ID in ", args$aa_ids)
    if (anyDuplicated(aa_ids)) stop("repeated AA_ID in ", args$aa_ids, ": ", paste(unique(aa_ids[duplicated(aa_ids)]), collapse = " "))
    bad <- aa_ids[!grepl("^AA_[^_]+_-?[0-9]+_[0-9]+$", aa_ids)]
    if (length(bad) > 0) stop("not an AA_ID (AA_<GENE>_<AA_POS>_<POS>): ", paste(bad, collapse = " "))

    gt <- as.data.frame(fread(args$gt, sep = "\t", header = TRUE, colClasses = "character"))
    # bcftools -H names the columns "# [1]ID", "[2]REF", ..., "[4]<sample>:GT"
    colnames(gt) <- sub(":GT$", "", sub("^#? *\\[[0-9]+\\]", "", colnames(gt)))
    if (!identical(colnames(gt)[1:3], c("ID", "REF", "ALT")))
        stop(args$gt, " does not start ID, REF, ALT - was it written with bcftools query -H -f '%ID\\t%REF\\t%ALT[\\t%GT]\\n'?")

    # the AA_ID of a marker is its first four underscore-separated fields, as
    # main() builds it; order the markers by the list so HAPLO reads in list order
    gt_aa_id <- vapply(strsplit(gt$ID, "_", fixed = TRUE),
                       function(p) paste(p[1:4], collapse = "_"), character(1))
    gt <- gt[gt_aa_id %in% aa_ids, , drop = FALSE]
    gt_aa_id <- gt_aa_id[gt_aa_id %in% aa_ids]

    # composites (AA_DRB1_70_32551952_exon2_DQ, ...) out, with main()'s own
    # --exclude-composites pattern: the rounds were fitted without them - cd
    # round 2's AA column lists DRB1 85/70 and DQB1 37's 13 single residues and
    # none of the VCF's composites. They are imputed separately, so their phased
    # calls need not agree with the single residues', and kept they would add
    # haplotypes the rounds never had
    composite <- str_detect(gt$ID, "^AA_.*_[A-Zx]{2,}$")
    cat(sprintf("%d composite marker(s) dropped, as the rounds dropped them\n", sum(composite)))
    gt <- gt[!composite, , drop = FALSE]
    gt_aa_id <- gt_aa_id[!composite]
    ord <- order(match(gt_aa_id, aa_ids))
    gt <- gt[ord, , drop = FALSE]
    gt_aa_id <- gt_aa_id[ord]

    n_markers <- table(factor(gt_aa_id, levels = aa_ids))
    # main() drops a position with a single marker from the omnibus
    # (filter(n() > 1)), and one marker is also exactly what an extract that
    # missed most of a position looks like - so either way it stops here
    if (any(n_markers < 2))
        stop("fewer than 2 single-residue markers in ", args$gt, " for: ",
             paste(sprintf("%s (%d)", aa_ids[n_markers < 2], n_markers[n_markers < 2]), collapse = " "))
    cat(sprintf("%d position(s), %d marker(s):\n", length(aa_ids), nrow(gt)))
    for (a in aa_ids) cat(sprintf("    %-24s %d marker(s)\n", a, n_markers[[a]]))

    ############################################################################
    # Phased calls -> Beagle layout, in .fam order
    ############################################################################

    # read_data() takes the phased columns to be the .fam's samples in the
    # .fam's order - it never matches IDs - so the order is fixed here
    fam_raw <- read.table(args$fam, as.is = TRUE, colClasses = "character")
    iid <- fam_raw[, 2]
    if (anyDuplicated(iid)) stop("duplicated IID in ", args$fam)
    col <- match(iid, colnames(gt)[-(1:3)])
    if (anyNA(col))
        stop(sum(is.na(col)), " sample(s) of ", args$fam, " are not in ", args$gt, ", e.g. ", iid[is.na(col)][1])

    g <- as.matrix(gt[, 3 + col, drop = FALSE])

    # decode from the GT index, not the allele letter: 0 is REF and absent, 1 is
    # ALT and present (A/T in these files). written as HLA-TAPAS' A/T, T present,
    # which is what haplo_to_aa() looks for and what ^A+$ is tested against
    ok <- nchar(g) == 3 & substr(g, 2, 2) == "|" &
          substr(g, 1, 1) %in% c("0", "1") & substr(g, 3, 3) %in% c("0", "1")
    if (!all(ok)) {
        w <- which(!ok, arr.ind = TRUE)[1, ]
        stop(sum(!ok), " genotype(s) not phased 0/1 calls, e.g. '", g[w[1], w[2]], "' at ", gt$ID[w[1]])
    }

    n <- length(iid)
    al <- matrix("A", nrow(g), 2 * n)
    al[, seq(1, 2 * n, 2)][substr(g, 1, 1) == "1"] <- "T"
    al[, seq(2, 2 * n, 2)][substr(g, 3, 3) == "1"] <- "T"
    rm(g)

    rep2 <- function(v) rep(v, each = 2)
    bgl <- tempfile(pattern = paste0(basename(args$out), "."), tmpdir = dirname(args$out), fileext = ".bgl")
    on.exit(unlink(bgl), add = TRUE)
    writeLines(c(paste(c("P", "pedigree", rep2(fam_raw[, 1])), collapse = " "),
                 paste(c("I", "id",       rep2(iid)),          collapse = " "),
                 paste(c("fID", "father", rep2(fam_raw[, 3])), collapse = " "),
                 paste(c("mID", "mother", rep2(fam_raw[, 4])), collapse = " "),
                 paste(c("C", "gender",   rep2(fam_raw[, 5])), collapse = " "),
                 apply(cbind("M", gt$ID, al), 1, paste, collapse = " ")),
               bgl)
    rm(al)

    ############################################################################
    # HLA-TAPAS' read_data() and x, as main() builds them
    ############################################################################

    d <- tapas$read_data(bgl, args$fam, args$pheno, args$covars)
    if (is.null(d$covs)) stop("read_data() read no covariates from ", args$covars)
    n_sample <- d$n_sample
    covs <- tapas$get_covs(d$fam, list(d$covs))
    pheno <- d$fam$PHENO
    if (!all(pheno %in% c(0, 1))) stop("phenotype is not coded 0/1 after read_data(): ", paste(head(unique(pheno)), collapse = " "))
    cat(sprintf("%d sample(s) after read_data() (%d in the .fam), %d covariate column(s)\n", n_sample, n, ncol(covs)))

    x <- d$phased
    sp <- str_split_fixed(x$SNP, "_", 5)
    x$AA_ID  <- apply(sp[, 1:4, drop = FALSE], 1, str_c, collapse = "_")
    x$GENE   <- sp[, 2]
    x$AA_POS <- sp[, 3]
    x$POS    <- sp[, 4]
    x <- x[x$AA_ID %in% aa_ids, , drop = FALSE]

    per_id <- x[!duplicated(x$AA_ID), c("AA_ID", "GENE", "AA_POS", "POS")]
    per_id <- per_id[match(aa_ids, per_id$AA_ID), ]
    x$AA_ID  <- str_c(aa_ids, collapse = ",")
    x$GENE   <- str_c(per_id$GENE, collapse = ",")
    x$AA_POS <- str_c(per_id$AA_POS, collapse = ",")
    x$POS    <- str_c(per_id$POS, collapse = ",")

    ############################################################################
    # The fit
    ############################################################################

    # glm's own warnings are the non-convergence signal - "did not converge",
    # "fitted probabilities numerically 0 or 1" - so they are kept, not lost
    warns <- character()
    om <- withCallingHandlers(
        tapas$omnibus_test_haplo(x, pheno, NULL, covars = covs,
                                 maf_threshold = args$maf_threshold, regfun = tapas$logit),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    warns <- unique(warns)

    if (is.na(om$PVALUE))
        stop("omnibus_test_haplo() found the joint haplotype untestable (a single haplotype, ",
             "a sample without two haplotypes, or at most one haplotype at MAF >= ", args$maf_threshold, ")")

    ############################################################################
    # Rebuild the haplotypes to count them, and check it is the same set
    ############################################################################

    # one string per chromosome, sample i's two at 2i-1 and 2i, exactly as
    # get_haplo() pairs them; vectorised rather than its per-sample loop
    pm <- t(as.matrix(x[, 2:(n_sample * 2 + 1)]))
    hap <- do.call(paste0, as.data.frame(pm, stringsAsFactors = FALSE))
    rm(pm)
    h1 <- hap[seq(1, 2 * n_sample, 2)]
    h2 <- hap[seq(2, 2 * n_sample, 2)]

    freq_all <- table(hap) / (2 * n_sample)
    kept <- names(freq_all)[freq_all >= args$maf_threshold]
    if (length(kept) != om$N_HAPLO)
        stop("rebuilt ", length(kept), " haplotype(s) at MAF >= ", args$maf_threshold, " but omnibus_test_haplo() fitted N_HAPLO=", om$N_HAPLO)

    ref <- if (any(grepl("^A+$", kept))) kept[grepl("^A+$", kept)] else kept[which.max(freq_all[kept])]

    lab <- tapas$haplo_to_aa(kept, x$SNP, FALSE)
    lab[is.na(lab)] <- "none"
    if (anyDuplicated(lab)) stop("two haplotypes share the label ", lab[duplicated(lab)][1], "; the counts cannot be matched to the fit")
    ref_lab <- lab[kept == ref]

    fit <- as.data.frame(om$perHaplo[[1]])
    fit$HAPLO[is.na(fit$HAPLO)] <- "none"
    if (!setequal(fit$HAPLO, lab[kept != ref]))
        stop("the fitted haplotypes are not the rebuilt ones less the reference ", ref_lab)
    if (!isTRUE(all.equal(as.numeric(fit$FREQ), as.numeric(freq_all[kept][match(fit$HAPLO, lab)]), tolerance = 1e-8)))
        stop("the rebuilt haplotype frequencies disagree with omnibus_test_haplo()'s FREQ")

    # the samples fitted: omnibus_test_haplo() sets pheno to NA for anyone
    # carrying a haplotype below the MAF threshold, and glm drops NA covariates
    two_kept <- h1 %in% kept & h2 %in% kept
    used <- two_kept & !is.na(pheno) & complete.cases(covs)
    case <- used & pheno == 1
    ctrl <- used & pheno == 0

    counts <- do.call(rbind, lapply(kept, function(k) {
        a <- h1 == k; b <- h2 == k
        data.frame(key = k,
                   N_CHR_CASE = sum(a[case]) + sum(b[case]),
                   N_CHR_CTRL = sum(a[ctrl]) + sum(b[ctrl]),
                   N_CARRIER_CASE = sum((a | b)[case]),
                   N_CARRIER_CTRL = sum((a | b)[ctrl]))
    }))
    counts$HAPLO <- lab
    counts$FREQ_CASE <- counts$N_CHR_CASE / (2 * sum(case))
    counts$FREQ_CTRL <- counts$N_CHR_CTRL / (2 * sum(ctrl))

    ############################################################################
    # Outputs
    ############################################################################

    ref_row <- data.frame(HAPLO = ref_lab, ROLE = "reference", FREQ = as.numeric(freq_all[ref]),
                          BETA = NA, OR = NA, SE = NA, PVALUE = NA)
    tested <- data.frame(HAPLO = fit$HAPLO, ROLE = "tested", FREQ = fit$FREQ,
                         BETA = fit$BETA, OR = exp(fit$BETA), SE = fit$SE, PVALUE = fit$PVALUE)
    tested <- tested[order(tested$PVALUE), ]
    haplo_out <- rbind(ref_row, tested)
    haplo_out <- cbind(haplo_out,
                       counts[match(haplo_out$HAPLO, counts$HAPLO),
                              c("N_CHR_CASE", "N_CHR_CTRL", "FREQ_CASE", "FREQ_CTRL", "N_CARRIER_CASE", "N_CARRIER_CTRL")])

    omnibus_out <- data.frame(
        AA_IDS = om$AA_ID, GENE = om$GENE, AA_POS = om$AA_POS,
        N_POS = length(aa_ids), N_MARKERS = nrow(x),
        DOF = om$DOF, Deviance = om$Deviance, PVALUE = om$PVALUE, PctExp = om$PctExp,
        N_HAPLO = om$N_HAPLO, REF_HAPLO = ref_lab, REF_FREQ = as.numeric(freq_all[ref]),
        N_SAMPLES = n_sample, N_DROPPED_MAF = sum(!two_kept), N_USED = sum(used),
        N_CASE = sum(case), N_CTRL = sum(ctrl),
        GLM_WARNINGS = if (length(warns) > 0) paste(warns, collapse = " | ") else "none")

    write.table(haplo_out, paste0(args$out, ".haplo.txt"), row.names = FALSE, quote = FALSE, sep = "\t")
    write.table(omnibus_out, paste0(args$out, ".omnibus.txt"), row.names = FALSE, quote = FALSE, sep = "\t")

    cat(sprintf("omnibus: DOF=%s Deviance=%s P=%s PctExp=%s\n", om$DOF, om$Deviance, om$PVALUE, om$PctExp))
    cat(sprintf("%d haplotype(s) at MAF >= %s, reference %s at %.6f\n", om$N_HAPLO, args$maf_threshold, ref_lab, as.numeric(freq_all[ref])))
    cat(sprintf("samples: %d read, %d dropped by the MAF filter, %d fitted (%d cases, %d controls)\n",
                n_sample, sum(!two_kept), sum(used), sum(case), sum(ctrl)))
    if (length(warns) > 0) cat("glm warnings:", paste(warns, collapse = " | "), "\n")
    cat("written:", paste0(args$out, ".haplo.txt"), paste0(args$out, ".omnibus.txt"), "\n")
}

main(parser$parse_args())
