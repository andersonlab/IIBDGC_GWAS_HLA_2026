# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
#
# hla_haplotypes_to_alleles.R - steps 13 and 13b of hla_fine_mapping_README.md.
#
# The joint haplotypes of a round of section 1 - one .haplo.txt row each, HAPLO the
# comma-separated residue markers of every conditioned position plus the tested one,
# with FREQ, BETA, SE, PVALUE - translated into the classical HLA alleles they are
# compatible with, using HLA-TAPAS' amino acid dictionary (one row per 2-field allele
# of the reference panel and position: gene, hla, pos, AA). The .haplo.txt of
# hla_joint_haplotype_assoc.R (section 3.2, a list of positions such as a final model)
# is read the same way: it has no AA_ID column, so every row is read, its reference
# haplotype included (no BETA).
#
# Per haplotype and per gene, the compatible alleles are those carrying the haplotype's
# residue at EVERY one of that gene's positions in it. A joint haplotype is therefore a
# combination of per-gene allele sets (e.g. DRB1 {03:01} on DQB1 {02:01, 02:02}). Gene
# positions are only those the haplotype names: a position the haplotype has no field
# for (its all-absent class, README 2) leaves the gene unconstrained there - listed in
# MISSING_POS. A residue the dictionary does not have (x: indel/unknown) matches no
# allele and is listed in NO_MATCH.
#
# With the phased VCF (optional), each compatible allele is given its frequency over the
# VCF's samples (+fill-tags AF) and the alleles are ranked by it; FREQ_ALLELES is the
# summed frequency of a gene's compatible alleles, which can be no smaller than the
# haplotype's FREQ if the mapping is right (a haplotype is carried only by chromosomes
# carrying one of them). The VCF holds each allele at its own resolution only (DRB1*04:01
# is HLA_DRB1*04:01:01:01, DRB1*01:23 is HLA_DRB1*01:23), so a 2-field allele's frequency
# is the sum of every marker of 2 or more fields that starts with it. That sum is checked
# against the 1-field markers (HLA_DRB1*04 = the sum of its 2-field alleles if no marker
# is nested in another), and any 2-field allele with both its own marker and longer ones
# - possibly nested, counted twice - is reported.
#
# Usage: Rscript hla_haplotypes_to_alleles.R <haplo.txt> <AA_ID> <dictionary.rds> <out_prefix> [<vcf>] [--min-af=0.005]
#   haplo.txt  ${pcond}/${ph}_eur_omnibus_all_round<R>.haplo.txt of the last selected round,
#              or a <prefix>.haplo.txt of hla_joint_haplotype_assoc.R
#   AA_ID      that round's selected position (top_aa field 8): only its rows are read;
#              ignored (pass -) for a joint haplotype file
#   out_prefix writes <out_prefix>.tsv (one row per haplotype x gene)
#   --min-af   alleles below this frequency are counted but not listed (VCF given only)

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
min_af <- as.numeric(sub("^--min-af=", "", grep("^--min-af=", args, value = TRUE)))
if (length(min_af) == 0) min_af <- 0.005
args <- grep("^--", args, value = TRUE, invert = TRUE)
if (length(args) < 4) stop("usage: hla_haplotypes_to_alleles.R <haplo.txt> <AA_ID> <dictionary.rds> <out_prefix> [<vcf>] [--min-af=0.005]")
haplo_f <- args[1]; aa_id <- args[2]; dict_f <- args[3]; out <- args[4]
vcf <- if (length(args) >= 5) args[5] else NA

dict <- as.data.table(readRDS(dict_f))
need <- c("gene", "hla", "pos", "AA")
if (!all(need %in% names(dict))) stop("dictionary lacks ", paste(setdiff(need, names(dict)), collapse = ", "))
dict[, allele := sub("^HLA_[^_]+_", "", hla)][, allele := sub("_", ":", allele)]   # 03_01 -> 03:01

h <- fread(haplo_f)
if (!all(c("HAPLO", "FREQ", "BETA", "SE", "PVALUE") %in% names(h))) stop(haplo_f, ": not a .haplo.txt")
if ("AA_ID" %in% names(h)) {
    h <- h[AA_ID == aa_id]
    if (nrow(h) == 0) stop("no rows for ", aa_id, " in ", haplo_f)
    message(nrow(h), " haplotype(s) of ", aa_id)
} else {
    message(nrow(h), " haplotype(s) of the joint haplotype file (no AA_ID column: every row read)")
}

# the positions of the round: every position named in any of its haplotypes
parse_marker <- function(m) {
    f <- strsplit(m, "_", fixed = TRUE)[[1]]                  # AA GENE POS BP EXON RES
    list(gene = f[2], pos = as.integer(f[3]), res = f[length(f)])
}
# residue markers only: the all-absent haplotype is labelled "none"
markers_of <- function(x) grep("^AA_", strsplit(x, ",", fixed = TRUE)[[1]], value = TRUE)
all_pos <- unique(rbindlist(lapply(unlist(lapply(h$HAPLO, markers_of)), function(m) as.data.table(parse_marker(m))))[, .(gene, pos)])

# allele frequencies from the VCF (optional)
af <- NULL
if (!is.na(vcf)) {
    if (Sys.which("bcftools") == "") stop("bcftools not on PATH (needed for the VCF)")
    cmd <- sprintf("bcftools view -i 'ID~\"^HLA\"' %s -Ou | bcftools +fill-tags -Ou -- -t AF | bcftools query -f '%%ID\\t%%INFO/AF\\n'", shQuote(vcf))
    af <- fread(cmd = cmd, header = FALSE, col.names = c("ID", "AF"))
    # allele markers of any resolution, spelled HLA_A_01_01, HLA_A*01:01:01 or HLA-4D-A*01:01;
    # an expression suffix (24:09N) stays on its field
    af[, key := sub("^HLA_[0-9]D_", "HLA_", gsub("[^A-Za-z0-9]", "_", ID))]
    af <- af[grepl("^HLA_[A-Z0-9]+(_[0-9]+[A-Z]?)+$", key)]
    af[, nf := lengths(strsplit(key, "_", fixed = TRUE)) - 2L]
    af[, key2 := sub("^(HLA_[A-Z0-9]+_[0-9]+_[0-9]+[A-Z]?).*$", "\\1", key)]
    af[, key1 := sub("^(HLA_[A-Z0-9]+_[0-9]+).*$", "\\1", key)]
    one <- af[nf == 1, .(key1, AF1 = AF)]
    af <- af[nf >= 2, .(AF = sum(AF), N_MARKERS = .N, NESTED = any(nf == 2) & any(nf > 2)), by = .(key = key2, key1)]
    message(sum(af$N_MARKERS), " allele marker(s) of 2+ fields in the VCF, summed into ", nrow(af), " 2-field allele(s)")
    if (any(af$NESTED)) message("NOTE: ", sum(af$NESTED), " 2-field allele(s) with their own marker and longer ones, possibly counted twice: ",
                                paste(head(af[NESTED == TRUE, key], 20), collapse = " "))
    chk <- merge(one, af[, .(AF2 = sum(AF)), by = key1], by = "key1")
    if (nrow(chk)) message(sprintf("1-field check: %d group(s), max |1-field AF - sum of its 2-field alleles| %.4f (%s)",
                                   nrow(chk), max(abs(chk$AF1 - chk$AF2)), chk$key1[which.max(abs(chk$AF1 - chk$AF2))]))
}

rows <- list()
for (i in seq_len(nrow(h))) {
    ms <- lapply(markers_of(h$HAPLO[i]), parse_marker)
    m <- if (length(ms)) rbindlist(lapply(ms, as.data.table)) else data.table(gene = character(0), pos = integer(0), res = character(0))
    for (g in unique(all_pos$gene)) {
        gp <- all_pos[gene == g, pos]
        mg <- m[gene == g]
        missing <- setdiff(gp, mg$pos)
        cand <- unique(dict[gene == g, allele])
        nomatch <- character(0)
        for (k in seq_len(nrow(mg))) {
            ok <- dict[gene == g & pos == mg$pos[k] & AA == mg$res[k], allele]
            if (length(ok) == 0) nomatch <- c(nomatch, paste0(mg$pos[k], mg$res[k]))
            cand <- intersect(cand, ok)
        }
        cf <- if (!is.null(af) && length(cand)) {
            k2 <- paste0("HLA_", g, "_", sub(":", "_", cand))
            setNames(af$AF[match(k2, af$key)], cand)
        } else setNames(rep(NA_real_, length(cand)), cand)
        cf <- sort(cf, decreasing = TRUE, na.last = TRUE)
        has_af <- !is.null(af) && any(!is.na(cf))              # none found: the VCF names this gene's alleles differently
        shown <- if (has_af) cf[!is.na(cf) & cf >= min_af] else head(cf, 10)
        rows[[length(rows) + 1]] <- data.table(
            HAPLO_ROW = i, HAPLO = h$HAPLO[i], FREQ = h$FREQ[i], BETA = h$BETA[i], SE = h$SE[i],
            PVALUE = h$PVALUE[i], OR = exp(h$BETA[i]), GENE = g,
            RESIDUES = paste0(mg$pos, mg$res, collapse = " "),
            MISSING_POS = paste(missing, collapse = " "), NO_MATCH = paste(nomatch, collapse = " "),
            N_ALLELES = length(cand),
            FREQ_ALLELES = if (has_af) sum(cf, na.rm = TRUE) else NA_real_,
            ALLELES = if (length(shown)) paste0(paste0(g, "*", names(shown),
                                                 if (has_af) sprintf(" (%.3f)", shown) else "", collapse = ", "),
                                                 if (!has_af && length(cf) > 10) ", ..." else "",
                                                 if (!is.null(af) && !has_af) " [not in the VCF]" else "") else "")
    }
}
res <- rbindlist(rows)
fwrite(res, paste0(out, ".tsv"), sep = "\t")

# readable: one block per haplotype, strongest effect first
ord <- unique(res[order(PVALUE)]$HAPLO_ROW)
for (i in ord) {
    r <- res[HAPLO_ROW == i]
    cat(sprintf("haplotype %d: FREQ %.4f  OR %.3f  P %.3g\n", i, r$FREQ[1], r$OR[1], r$PVALUE[1]))
    for (j in seq_len(nrow(r)))
        cat(sprintf("  %-5s %-28s %s%s%s%s\n", r$GENE[j], r$RESIDUES[j],
                    if (r$N_ALLELES[j] == 0) "NO compatible allele" else r$ALLELES[j],
                    if (!is.na(r$FREQ_ALLELES[j]) && r$N_ALLELES[j] > 0) sprintf("  [%d compatible, summed freq %.3f]", r$N_ALLELES[j], r$FREQ_ALLELES[j]) else
                        if (r$N_ALLELES[j] > 0) sprintf("  [%d compatible]", r$N_ALLELES[j]) else "",
                    if (nzchar(r$MISSING_POS[j])) paste0("  missing ", r$MISSING_POS[j]) else "",
                    if (nzchar(r$NO_MATCH[j])) paste0("  no allele with ", r$NO_MATCH[j]) else ""))
    cat("\n")
}
if (!is.null(af)) {
    bad <- res[N_ALLELES > 0 & !is.na(FREQ_ALLELES) & FREQ_ALLELES + 1e-6 < FREQ]
    if (nrow(bad)) message("NOTE: ", nrow(bad), " haplotype x gene row(s) with compatible alleles rarer in sum than the haplotype - check them")
}
message("written: ", out, ".tsv")
