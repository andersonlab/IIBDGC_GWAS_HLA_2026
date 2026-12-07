#!/usr/bin/env Rscript
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_joint_additive_loo.R - section 4 of hla_fine_mapping_README.md.
#
# The effect of each amino acid position of a list, given every other position
# of the list. Run by hla_joint_additive_loo.sh on the union of the positions
# selected for cd and uc, so a position selected for one phenotype only is
# still fitted, and adjusted for, in the other.
#
# ADDITIVE MODEL (the main result). Each position is coded as its residues'
# dosages (0/1/2), one column per residue at frequency >= --maf-threshold except
# the most frequent one, which is the position's reference:
#
#   full:      pheno ~ AA_1 + ... + AA_K + covars
#   drop k:    pheno ~ AA_1 + ... (no AA_k) ... + AA_K + covars      -> LRT, P_ADD
#   marginal:  pheno ~ AA_k + covars   vs   pheno ~ covars           -> LRT, P_MARG
#
# P_ADD is position k given the additive effects of all the others; P_MARG is
# the same position with covariates only, for comparison. Every fit runs on the
# same samples - those with a phenotype and complete covariates - and no sample
# is dropped for carrying a rare residue: a residue below the MAF threshold has
# no column and is pooled with the reference, as are the chromosomes that carry
# no residue at the position (the ~1% "absent" class of section 2). Each
# residue's OR is therefore relative to that pooled group, and REF_GROUP_FREQ in
# the .position.txt says how much of the position it is.
#
# PAIRWISE CIS INTERACTIONS (skipped with --skip-pairs). For each pair of
# positions j, k: the full additive model plus one term per pair of fitted
# residues (r at j, s at k) counting the chromosomes that carry both - the
# two-position haplotype - at frequency >= --maf-threshold:
#
#   pheno ~ AA_1 + ... + AA_K + cis(j, k) + covars   vs   full   -> P_PAIR
#
# On the same samples as the additive fits, nobody dropped, so every pair is
# testable even when the K-position haplotype below is not. The terms are
# phased, so this is interaction on the same chromosome (what the haplotype
# models of sections 1 and 3 capture), not between the two chromosomes of a
# sample. K(K-1)/2 tests: read them against 0.05 / N_PAIRS (.model.txt).
#
# HAPLOTYPE MODEL (off by default, --haplo). The joint haplotype
# over all K positions, with HLA-TAPAS' MAF filter: a sample carrying a joint
# haplotype below --maf-threshold is dropped. On the samples left, S:
#
#   haplo full vs additive full         -> P_INTERACTION (model row): do the
#                                          positions act beyond additively?
#   haplo full vs haplo without k       -> P_HAPLO: position k's main effect
#                                          plus all its interactions
#   additive full vs additive without k -> P_ADD_HAPLO_SAMPLES: P_ADD on S, so
#                                          P_ADD vs P_HAPLO splits into the
#                                          samples (P_ADD vs P_ADD_HAPLO_SAMPLES)
#                                          and the model (P_ADD_HAPLO_SAMPLES
#                                          vs P_HAPLO)
#
# Both reduced models are refitted on S, never on their own MAF-filtered
# samples: a K-1 haplotype has fewer rare forms than a K one, so it would keep
# samples the full model dropped, and the deviances would not be comparable.
# The additive model is nested in the haplotype one on S (each residue dosage is
# a sum of haplotype dosages), and the K-1 haplotype in the K one. With many
# positions the joint haplotypes spread out and N_DROPPED_MAF can be a large
# part of the cohort - the model row reports it, and the haplotype p-values are
# only as representative as the samples left.
#
# Pheno and covariates are read by HLA-TAPAS' own read_data()/get_covs(),
# loaded from run_omnibus_test_LOGISTIC.R inside the container exactly as
# hla_joint_haplotype_assoc.R loads them, so the samples and the coding are the
# rounds'. Input is the wrapper's bcftools extract of the listed positions'
# markers; composites are dropped here, as the rounds dropped them.
#
# Outputs, <out> being --out:
#
#   <out>.position.txt  one row per position: the --positions columns carried
#                       through, the coding, and the three LRTs
#   <out>.residue.txt   one row per residue: frequencies, and the residue's
#                       BETA/OR/SE/P in the full additive model and in its
#                       position's marginal model
#   <out>.pair.txt      one row per pair of positions: the cis-interaction LRT
#   <out>.model.txt     one row: sample accounting, the overall LRT of all
#                       positions, the haplotype model and P_INTERACTION, and
#                       any warning glm raised

suppressPackageStartupMessages(library(argparse))

parser <- ArgumentParser(description = "Leave-one-out per-position LRTs over a list of AA positions, additive and haplotype codings")
parser$add_argument("--gt", required = TRUE,
                    help = "bcftools query -H output (ID, REF, ALT, AR2, then one GT column per sample) over the listed positions' markers")
parser$add_argument("--positions", required = TRUE,
                    help = "tab-separated, with header, a column AA_ID (AA_<GENE>_<AA_POS>_<POS>); the other columns are carried into .position.txt")
parser$add_argument("--fam", required = TRUE)
parser$add_argument("--pheno", required = TRUE)
parser$add_argument("--covars", required = TRUE)
parser$add_argument("--out", required = TRUE, help = "output prefix")
parser$add_argument("--maf-threshold", type = "double", default = 0.005,
                    help = "residues below it get no column; joint haplotypes below it drop their samples from the haplotype model")
parser$add_argument("--haplo", action = "store_true", default = FALSE,
                    help = "also fit the K-position joint haplotype model (P_HAPLO, P_INTERACTION)")
parser$add_argument("--skip-pairs", action = "store_true", default = FALSE,
                    help = "do not fit the pairwise cis-interaction models")
parser$add_argument("--tapas-script", default = "/opt/HLA-TAPAS/HLAassoc/src/run_omnibus_test_LOGISTIC.R",
                    help = "HLA-TAPAS R script whose read_data()/get_covs() are loaded")

main <- function(args) {

    ############################################################################
    # HLA-TAPAS functions - as hla_joint_haplotype_assoc.R loads them
    ############################################################################

    tapas <- new.env()
    for (e in parse(args$tapas_script, keep.source = FALSE)) {
        if (!is.call(e)) next
        op <- as.character(e[[1]])[1]
        is_fun <- op %in% c("<-", "=") && length(e) == 3 &&
                  is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))
        if (op %in% c("library", "options") || is_fun) suppressPackageStartupMessages(eval(e, tapas))
    }
    needed <- c("read_data", "get_covs")
    absent <- needed[!vapply(needed, exists, logical(1), envir = tapas, inherits = FALSE)]
    if (length(absent) > 0)
        stop("not defined by ", args$tapas_script, ": ", paste(absent, collapse = ", "))
    suppressPackageStartupMessages(library(data.table))

    ############################################################################
    # Positions and markers
    ############################################################################

    positions <- as.data.frame(fread(args$positions, sep = "\t", header = TRUE, colClasses = "character"))
    if (!"AA_ID" %in% colnames(positions)) stop(args$positions, " has no AA_ID column")
    aa_ids <- trimws(positions$AA_ID)
    if (length(aa_ids) == 0) stop("no AA_ID in ", args$positions)
    if (anyDuplicated(aa_ids)) stop("repeated AA_ID in ", args$positions, ": ", paste(unique(aa_ids[duplicated(aa_ids)]), collapse = " "))
    bad <- aa_ids[!grepl("^AA_[^_]+_-?[0-9]+_[0-9]+$", aa_ids)]
    if (length(bad) > 0) stop("not an AA_ID (AA_<GENE>_<AA_POS>_<POS>): ", paste(bad, collapse = " "))
    K <- length(aa_ids)

    gt <- as.data.frame(fread(args$gt, sep = "\t", header = TRUE, colClasses = "character"))
    colnames(gt) <- sub(":GT$", "", sub("^#? *\\[[0-9]+\\]", "", colnames(gt)))
    if (!identical(colnames(gt)[1:4], c("ID", "REF", "ALT", "AR2")))
        stop(args$gt, " does not start ID, REF, ALT, AR2 - was it written with bcftools query -H -f '%ID\\t%REF\\t%ALT\\t%INFO/AR2[\\t%GT]\\n'?")

    gt_aa_id <- vapply(strsplit(gt$ID, "_", fixed = TRUE),
                       function(p) paste(p[1:4], collapse = "_"), character(1))
    keep <- gt_aa_id %in% aa_ids
    gt <- gt[keep, , drop = FALSE]
    gt_aa_id <- gt_aa_id[keep]

    # composites out, with main()'s own --exclude-composites pattern - see
    # hla_joint_haplotype_assoc.R: the rounds were fitted without them
    composite <- grepl("^AA_.*_[A-Zx]{2,}$", gt$ID)
    cat(sprintf("%d composite marker(s) dropped, as the rounds dropped them\n", sum(composite)))
    gt <- gt[!composite, , drop = FALSE]
    gt_aa_id <- gt_aa_id[!composite]
    ord <- order(match(gt_aa_id, aa_ids))
    gt <- gt[ord, , drop = FALSE]
    gt_aa_id <- gt_aa_id[ord]

    # a selected position has at least two residues (main() drops single-marker
    # positions from the omnibus); one marker is what a seek instead of a scan
    # extracts, so it stops here rather than fitting "carries it or not"
    n_markers <- table(factor(gt_aa_id, levels = aa_ids))
    if (any(n_markers < 2))
        stop("fewer than 2 single-residue markers in ", args$gt, " for: ",
             paste(sprintf("%s (%d)", aa_ids[n_markers < 2], n_markers[n_markers < 2]), collapse = " "))
    cat(sprintf("%d position(s), %d marker(s)\n", K, nrow(gt)))

    ############################################################################
    # Phased calls -> Beagle layout, in .fam order, through read_data()
    ############################################################################

    fam_raw <- read.table(args$fam, as.is = TRUE, colClasses = "character")
    iid <- fam_raw[, 2]
    if (anyDuplicated(iid)) stop("duplicated IID in ", args$fam)
    col <- match(iid, colnames(gt)[-(1:4)])
    if (anyNA(col))
        stop(sum(is.na(col)), " sample(s) of ", args$fam, " are not in ", args$gt, ", e.g. ", iid[is.na(col)][1])

    g <- as.matrix(gt[, 4 + col, drop = FALSE])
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

    d <- tapas$read_data(bgl, args$fam, args$pheno, args$covars)
    if (is.null(d$covs)) stop("read_data() read no covariates from ", args$covars)
    n_sample <- d$n_sample
    pheno <- d$fam$PHENO
    covs <- tapas$get_covs(d$fam, list(d$covs))

    # covariates as a numeric design: whatever get_covs() returns, a character
    # or factor column (the array) becomes its dummies, NA rows kept as NA
    cv <- as.data.frame(covs, stringsAsFactors = TRUE)
    for (j in seq_along(cv)) if (is.character(cv[[j]])) cv[[j]] <- factor(cv[[j]])
    cmf <- model.frame(~ ., data = cv, na.action = na.pass)
    C <- model.matrix(~ ., data = cmf)[, -1, drop = FALSE]
    colnames(C) <- make.names(paste0("cov_", colnames(C)), unique = TRUE)
    rm(cv, cmf)

    # x as main() reads it: SNP, then sample i's two chromosomes at 2i, 2i+1
    x <- d$phased
    x <- x[match(gt$ID, x$SNP), , drop = FALSE]
    if (anyNA(x$SNP)) stop("read_data() lost markers of ", args$gt)
    P <- t(as.matrix(x[, 2:(n_sample * 2 + 1)]) == "T")   # chromosomes x markers, TRUE = present
    colnames(P) <- gt$ID
    rm(x)
    P1 <- P[seq(1, 2 * n_sample, 2), , drop = FALSE]
    P2 <- P[seq(2, 2 * n_sample, 2), , drop = FALSE]

    base <- !is.na(pheno) & pheno %in% c(0, 1) & complete.cases(C)
    if (!all(pheno[!is.na(pheno)] %in% c(0, 1)))
        stop("phenotype is not coded 0/1 after read_data(): ", paste(head(unique(pheno)), collapse = " "))
    y <- pheno
    cat(sprintf("%d sample(s) after read_data() (%d in the .fam), %d with phenotype and complete covariates, %d covariate column(s)\n",
                n_sample, n, sum(base), ncol(C)))

    ############################################################################
    # Additive coding
    ############################################################################

    residue <- sub("^.*_", "", gt$ID)
    ar2 <- setNames(suppressWarnings(as.numeric(gt$AR2)), gt$ID)
    D <- (P1 + 0L) + (P2 + 0L)                   # samples x markers, dosage 0/1/2
    colnames(D) <- gt$ID
    freq <- colSums(D[base, , drop = FALSE]) / (2 * sum(base))
    case <- base & y == 1
    ctrl <- base & y == 0
    freq_case <- colSums(D[case, , drop = FALSE]) / (2 * sum(case))
    freq_ctrl <- colSums(D[ctrl, , drop = FALSE]) / (2 * sum(ctrl))

    cols <- list(); pos_info <- list(); role <- setNames(rep(NA_character_, nrow(gt)), gt$ID)
    for (a in aa_ids) {
        m <- gt$ID[gt_aa_id == a]
        ref <- m[which.max(freq[m])]
        fitted <- setdiff(m[freq[m] >= args$maf_threshold], ref)
        role[m] <- ifelse(m == ref, "reference", ifelse(m %in% fitted, "tested", "below_maf"))
        # chromosomes at this position with no residue, and with more than one
        n_on <- rowSums(P[base[rep2(seq_len(n_sample))], m, drop = FALSE])
        pos_info[[a]] <- data.frame(
            AA_ID = a, N_MARKERS = length(m), N_RESIDUES_FITTED = length(fitted),
            REF_RESIDUE = residue[gt$ID == ref], REF_FREQ = freq[[ref]],
            REF_GROUP_FREQ = 1 - sum(freq[fitted]),
            MIN_AR2 = if (length(fitted) > 0) min(ar2[c(ref, fitted)]) else NA,
            FREQ_ABSENT = mean(n_on == 0), FREQ_MULTI = mean(n_on > 1),
            BELOW_MAF = if (any(role[m] == "below_maf")) paste(residue[gt$ID %in% m[role[m] == "below_maf"]], collapse = ",") else "none",
            stringsAsFactors = FALSE)
        cols[[a]] <- fitted
    }
    pos_info <- do.call(rbind, pos_info)
    if (any(lengths(cols) == 0))
        stop("no residue at MAF >= ", args$maf_threshold, " besides the reference at: ", paste(aa_ids[lengths(cols) == 0], collapse = " "))

    ############################################################################
    # Fits
    ############################################################################

    warns <- character()
    fit <- function(X, keep, what) {
        withCallingHandlers(
            glm.fit(cbind(1, C[keep, , drop = FALSE], X[keep, , drop = FALSE]), y[keep], family = binomial()),
            warning = function(w) {
                warns <<- c(warns, paste0(what, ": ", conditionMessage(w)))
                invokeRestart("muffleWarning")
            })
    }
    lrt <- function(full, red) {
        dof <- full$rank - red$rank
        chisq <- red$deviance - full$deviance
        c(DOF = dof, CHISQ = chisq, P = if (dof > 0) pchisq(chisq, dof, lower.tail = FALSE) else NA)
    }
    # Wald statistics of the named columns, from glm.fit's pivoted QR; an
    # aliased column (not in the first rank pivots) gets NA, never another's
    wald <- function(f, names_x) {
        p <- f$rank
        piv <- f$qr$pivot[seq_len(p)]
        V <- chol2inv(f$qr$qr[seq_len(p), seq_len(p), drop = FALSE])
        all_names <- names(f$coefficients)
        se <- setNames(rep(NA_real_, length(all_names)), all_names)
        se[piv] <- sqrt(diag(V))
        b <- f$coefficients[names_x]; s <- se[names_x]
        data.frame(BETA = b, SE = s, PVALUE = 2 * pnorm(-abs(b / s)), row.names = names_x)
    }
    empty <- matrix(0, n_sample, 0)

    all_cols <- unlist(cols, use.names = FALSE)
    A <- D[, all_cols, drop = FALSE]
    cat(sprintf("additive: %d residue column(s) over %d position(s), %d sample(s)\n", ncol(A), K, sum(base)))

    null <- fit(empty, base, "null")
    full <- fit(A, base, "additive full")
    overall <- lrt(full, null)
    joint <- wald(full, all_cols)

    pos_out <- list(); res_marg <- list()
    for (a in aa_ids) {
        red <- fit(A[, setdiff(all_cols, cols[[a]]), drop = FALSE], base, paste("additive without", a))
        marg <- fit(A[, cols[[a]], drop = FALSE], base, paste("marginal", a))
        l_add <- lrt(full, red); l_marg <- lrt(marg, null)
        res_marg[[a]] <- wald(marg, cols[[a]])
        pos_out[[a]] <- data.frame(AA_ID = a,
                                   DOF_ADD = l_add[["DOF"]], CHISQ_ADD = l_add[["CHISQ"]], P_ADD = l_add[["P"]],
                                   DOF_MARG = l_marg[["DOF"]], CHISQ_MARG = l_marg[["CHISQ"]], P_MARG = l_marg[["P"]])
        cat(sprintf("    %-24s %d col(s)  P_ADD=%-12.4g P_MARG=%.4g\n", a, length(cols[[a]]), l_add[["P"]], l_marg[["P"]]))
    }
    pos_out <- do.call(rbind, pos_out)
    # unnamed, or rbind prefixes each row name with its position's
    res_marg <- do.call(rbind, unname(res_marg))

    ############################################################################
    # Pairwise cis interactions, on the additive samples
    ############################################################################

    pair_out <- data.frame(AA_ID_1 = character(), AA_ID_2 = character(), N_TERMS = integer(),
                           DOF = numeric(), CHISQ = numeric(), P = numeric(), stringsAsFactors = FALSE)
    if (!args$skip_pairs && K > 1) {
        cat(sprintf("pairs: %d pair(s) of positions\n", K * (K - 1) / 2))
        rows <- list()
        for (j in seq_len(K - 1)) for (k in (j + 1):K) {
            a <- aa_ids[j]; b <- aa_ids[k]
            terms <- list()
            for (r in cols[[a]]) for (q in cols[[b]]) {
                # chromosomes carrying r and q together, 0/1/2 per sample
                v <- (P1[, r] & P1[, q]) + (P2[, r] & P2[, q])
                if (sum(v[base]) / (2 * sum(base)) >= args$maf_threshold) terms[[paste0(r, ":", q)]] <- v
            }
            l <- c(DOF = 0, CHISQ = NA, P = NA)
            if (length(terms) > 0) {
                X <- cbind(A, do.call(cbind, terms))
                l <- lrt(fit(X, base, paste("pair", a, b)), full)
            }
            rows[[length(rows) + 1]] <- data.frame(AA_ID_1 = a, AA_ID_2 = b, N_TERMS = length(terms),
                                                   DOF = l[["DOF"]], CHISQ = l[["CHISQ"]], P = l[["P"]],
                                                   stringsAsFactors = FALSE)
        }
        pair_out <- do.call(rbind, rows)
        pair_out <- pair_out[order(pair_out$P), ]
        n_pairs <- sum(!is.na(pair_out$P))
        cat(sprintf("pairs: %d tested, %d below 0.05/%d\n", n_pairs,
                    sum(pair_out$P < 0.05 / max(n_pairs, 1), na.rm = TRUE), n_pairs))
    }

    ############################################################################
    # Haplotype model, on the samples its MAF filter keeps
    ############################################################################

    pos_out$DOF_HAPLO <- NA; pos_out$CHISQ_HAPLO <- NA; pos_out$P_HAPLO <- NA
    pos_out$DOF_ADD_HAPLO_SAMPLES <- NA; pos_out$CHISQ_ADD_HAPLO_SAMPLES <- NA; pos_out$P_ADD_HAPLO_SAMPLES <- NA
    haplo <- list(N_HAPLO = NA, N_DROPPED_MAF = NA, N_USED_HAPLO = NA,
                  DOF_INTERACTION = NA, CHISQ_INTERACTION = NA, P_INTERACTION = NA)

    hcode <- function(m) {
        # one integer per chromosome for the joint haplotype over markers m
        s1 <- do.call(paste0, as.data.frame(ifelse(P1[, m, drop = FALSE], "T", "A"), stringsAsFactors = FALSE))
        s2 <- do.call(paste0, as.data.frame(ifelse(P2[, m, drop = FALSE], "T", "A"), stringsAsFactors = FALSE))
        lv <- unique(c(s1, s2))
        list(h1 = match(s1, lv), h2 = match(s2, lv), n = length(lv))
    }
    hdesign <- function(h, keep) {
        # haplotype dosages over the samples kept, the most frequent left out
        cnt <- tabulate(h$h1[keep], h$n) + tabulate(h$h2[keep], h$n)
        lv <- which(cnt > 0)
        lv <- setdiff(lv, which.max(cnt))
        H <- matrix(0, n_sample, length(lv))
        idx <- match(h$h1, lv); r <- which(!is.na(idx)); H[cbind(r, idx[r])] <- H[cbind(r, idx[r])] + 1
        idx <- match(h$h2, lv); r <- which(!is.na(idx)); H[cbind(r, idx[r])] <- H[cbind(r, idx[r])] + 1
        colnames(H) <- paste0("h", lv)
        H
    }

    if (args$haplo) {
        hf <- hcode(gt$ID)
        # frequencies over every sample read, as omnibus_test_haplo() computes them
        hfreq <- (tabulate(hf$h1, hf$n) + tabulate(hf$h2, hf$n)) / (2 * n_sample)
        common <- hfreq >= args$maf_threshold
        S <- base & common[hf$h1] & common[hf$h2]
        haplo$N_HAPLO <- sum(common)
        haplo$N_DROPPED_MAF <- sum(base & !S)
        haplo$N_USED_HAPLO <- sum(S)
        cat(sprintf("haplotype: %d joint haplotype(s) at MAF >= %s; %d of %d sample(s) carry a rarer one and are left out (%.1f%%)\n",
                    sum(common), args$maf_threshold, sum(base & !S), sum(base), 100 * sum(base & !S) / sum(base)))

        if (sum(S) == 0 || sum(common) < 2) {
            cat("haplotype: nothing left to fit, skipped\n")
        } else {
            hfull <- fit(hdesign(hf, S), S, "haplo full")
            hadd <- fit(A, S, "additive on haplo samples")
            l_int <- lrt(hfull, hadd)
            haplo$DOF_INTERACTION <- l_int[["DOF"]]; haplo$CHISQ_INTERACTION <- l_int[["CHISQ"]]; haplo$P_INTERACTION <- l_int[["P"]]
            cat(sprintf("haplotype vs additive: DOF=%s CHISQ=%.4g P=%.4g\n", l_int[["DOF"]], l_int[["CHISQ"]], l_int[["P"]]))
            for (a in aa_ids) {
                if (K == 1) break
                hr <- fit(hdesign(hcode(gt$ID[gt_aa_id != a]), S), S, paste("haplo without", a))
                l <- lrt(hfull, hr)
                i <- pos_out$AA_ID == a
                pos_out$DOF_HAPLO[i] <- l[["DOF"]]; pos_out$CHISQ_HAPLO[i] <- l[["CHISQ"]]; pos_out$P_HAPLO[i] <- l[["P"]]
                # the additive drop-one on the same samples
                l <- lrt(hadd, fit(A[, setdiff(all_cols, cols[[a]]), drop = FALSE], S, paste("additive on haplo samples without", a)))
                pos_out$DOF_ADD_HAPLO_SAMPLES[i] <- l[["DOF"]]; pos_out$CHISQ_ADD_HAPLO_SAMPLES[i] <- l[["CHISQ"]]
                pos_out$P_ADD_HAPLO_SAMPLES[i] <- l[["P"]]
                cat(sprintf("    %-24s P_ADD_HAPLO_SAMPLES=%-12.4g P_HAPLO=%.4g\n", a, pos_out$P_ADD_HAPLO_SAMPLES[i], pos_out$P_HAPLO[i]))
            }
        }
    }

    ############################################################################
    # Outputs
    ############################################################################

    position_out <- merge(positions, merge(pos_info, pos_out, by = "AA_ID", sort = FALSE), by = "AA_ID", sort = FALSE)
    position_out <- position_out[match(aa_ids, position_out$AA_ID), ]

    residue_out <- data.frame(
        AA_ID = gt_aa_id, MARKER = gt$ID, RESIDUE = residue, ROLE = unname(role[gt$ID]),
        AR2 = ar2[gt$ID], FREQ = freq[gt$ID], FREQ_CASE = freq_case[gt$ID], FREQ_CTRL = freq_ctrl[gt$ID],
        BETA = joint[gt$ID, "BETA"], SE = joint[gt$ID, "SE"], PVALUE = joint[gt$ID, "PVALUE"],
        BETA_MARG = res_marg[gt$ID, "BETA"], SE_MARG = res_marg[gt$ID, "SE"], PVALUE_MARG = res_marg[gt$ID, "PVALUE"],
        stringsAsFactors = FALSE)
    residue_out$OR <- exp(residue_out$BETA)
    residue_out$OR_MARG <- exp(residue_out$BETA_MARG)
    residue_out <- residue_out[, c("AA_ID", "MARKER", "RESIDUE", "ROLE", "AR2", "FREQ", "FREQ_CASE", "FREQ_CTRL",
                                   "BETA", "OR", "SE", "PVALUE", "BETA_MARG", "OR_MARG", "SE_MARG", "PVALUE_MARG")]

    warns <- unique(warns)
    model_out <- data.frame(
        N_POS = K, N_MARKERS = nrow(gt), N_COLUMNS = ncol(A),
        N_SAMPLES = n_sample, N_USED = sum(base), N_CASE = sum(case), N_CTRL = sum(ctrl),
        DOF_ALL = overall[["DOF"]], CHISQ_ALL = overall[["CHISQ"]], P_ALL = overall[["P"]],
        N_PAIRS = sum(!is.na(pair_out$P)),
        MIN_P_PAIR = if (any(!is.na(pair_out$P))) min(pair_out$P, na.rm = TRUE) else NA,
        haplo,
        GLM_WARNINGS = if (length(warns) > 0) paste(warns, collapse = " | ") else "none")

    write.table(position_out, paste0(args$out, ".position.txt"), row.names = FALSE, quote = FALSE, sep = "\t")
    write.table(residue_out, paste0(args$out, ".residue.txt"), row.names = FALSE, quote = FALSE, sep = "\t")
    write.table(pair_out, paste0(args$out, ".pair.txt"), row.names = FALSE, quote = FALSE, sep = "\t")
    write.table(model_out, paste0(args$out, ".model.txt"), row.names = FALSE, quote = FALSE, sep = "\t")

    cat(sprintf("all positions vs covariates: DOF=%s CHISQ=%.4g P=%.4g\n", overall[["DOF"]], overall[["CHISQ"]], overall[["P"]]))
    if (length(warns) > 0) cat("glm warnings:", paste(warns, collapse = " | "), "\n")
    cat("written:", paste0(args$out, c(".position.txt", ".residue.txt", ".pair.txt", ".model.txt")), "\n")
}

main(parser$parse_args())
