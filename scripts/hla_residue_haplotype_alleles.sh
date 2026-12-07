#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_residue_haplotype_alleles.sh - step 13 of hla_fine_mapping_README.md (its NOTE rows).
#
# Which classical alleles the phased chromosomes carrying a set of residues of one
# gene actually carry. hla_haplotypes_to_alleles.R maps a haplotype's residues to
# alleles through the dictionary; when its NOTE says the compatible alleles are rarer
# in sum than the haplotype (uc round 7, row 53: DRB1 11S 47Y 70Q 86V, FREQ 0.0055,
# only DRB1*14:06 compatible, at 0.0006), this looks at the chromosomes themselves:
# those carrying every listed residue, and the gene's allele markers present on each,
# merged to 2 fields as hla_haplotypes_to_alleles.R does (DRB1*03:01:01:01 -> 03:01),
# and its 1-field markers (HLA_DRB1*03): the two are imputed separately, so a chromosome
# can carry a 1-field allele and no 2-field one (uc row 53: 1405 of 1429 had no 2-field).
#
# Residue markers are AA_<GENE>_<POS>_<BP>_..._<RES> with a one-letter residue
# (composites such as ..._DQ are not used, as the rounds did not use them); allele
# markers are HLA_<GENE>*<F1>:<F2>[...]. GT 1 = present (ALT T). A chromosome with
# no allele marker present is counted as "none", one with several as "A+B". The log
# also gives how many of ALL chromosomes have no 2-field marker, for comparison.
#
# Usage:
#
#   bsub ... bash -l .../hla_residue_haplotype_alleles.sh <vcf> <GENE> "<POS><RES> ..." <out_prefix>
#   e.g. ... ${fm}/data/hla_all_datasets_hg19_uc_eur.bgl.phased.vcf.gz DRB1 "11S 47Y 70Q 86V" ${own}/uc_row53
#
# Outputs:
#
#   <out_prefix>.alleles.txt  N  FREQ (share of the carrying chromosomes)  ALLELES (2-field)
#                             GROUPS (1-field), most frequent first
#   the log: the residue markers used, all chromosomes, those carrying every residue

set -u
set -o pipefail

MOD_POSTPROC=your_postprocess_module   # or run inside iibdgc_postprocess_10_singularity.sif

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
die() { log "ERROR: $*"; exit 1; }

[ $# -eq 4 ] || die "usage: hla_residue_haplotype_alleles.sh <vcf> <GENE> \"<POS><RES> ...\" <out_prefix>"
vcf=$1
gene=$2
want=$3
out=$4

[ -s "$vcf" ] || die "no phased VCF: $vcf"
for r in $want; do
    [[ $r =~ ^-?[0-9]+[A-Za-z]$ ]] || die "not a residue (<POS><RES>, e.g. 47Y): $r"
done
mkdir -p "$(dirname "$out")" || die "cannot create $(dirname "$out")"
log "inputs: ${vcf}; ${gene} ${want}; output ${out}.alleles.txt"

if ! command -v bcftools >/dev/null; then
    log "bcftools not on PATH, loading ${MOD_POSTPROC}"
    module load "$MOD_POSTPROC" \
        || die "bcftools is not on PATH and 'module load ${MOD_POSTPROC}' failed - submit with bash -l so the module command exists"
fi
command -v bcftools >/dev/null || die "bcftools still not on PATH after loading ${MOD_POSTPROC}"

bcftools query -i "ID~\"^AA_${gene}_\" || ID~\"^HLA_${gene}\"" -f '%ID[\t%GT]\n' "$vcf" \
    | awk -F'\t' -v OFS='\t' -v gene="$gene" -v want="$want" -v outf="${out}.alleles.txt" '
        BEGIN { nw = split(want, w, " "); for (i = 1; i <= nw; i++) need[w[i]] = 1
                re1 = "^HLA_" gene "\\*[0-9]+:"; re2 = "^HLA_" gene "\\*[0-9]+:[0-9]+[A-Z]?"; re0 = "^HLA_" gene "\\*[0-9]+$" }
        $1 ~ /^AA_/ {
            n = split($1, p, "_"); k = p[3] p[n]
            if (p[2] != gene || length(p[n]) != 1 || !(k in need)) next
            found[k]++; print "residue marker " $1 > "/dev/stderr"
            for (i = 2; i <= NF; i++) { split($i, g, "|"); h[k, 2*i-1] = g[1]+0; h[k, 2*i] = g[2]+0 }
        }
        $1 ~ re1 {
            match($1, re2); a2 = substr($1, 5, RLENGTH - 4)
            for (i = 2; i <= NF; i++) { split($i, g, "|")
                if (g[1] == 1 && index(al[2*i-1] "+", "+" a2 "+") == 0) al[2*i-1] = al[2*i-1] "+" a2
                if (g[2] == 1 && index(al[2*i] "+", "+" a2 "+") == 0) al[2*i] = al[2*i] "+" a2 }
        }
        $1 ~ re0 {
            a1 = substr($1, 5)
            for (i = 2; i <= NF; i++) { split($i, g, "|")
                if (g[1] == 1) gr[2*i-1] = gr[2*i-1] "+" a1
                if (g[2] == 1) gr[2*i] = gr[2*i] "+" a1 }
        }
        { last = 2*NF }
        END {
            for (k in need) if (found[k] != 1) { print "ERROR: residue " k " has " found[k]+0 " marker(s) in the VCF, not 1" > "/dev/stderr"; bad = 1 }
            if (bad) exit 2
            for (j = 3; j <= last; j++) {
                ok = 1; for (k in need) if (!h[k, j]) { ok = 0; break }
                if (al[j] == "") none++
                if (ok) { nc++; c = ((al[j] == "") ? "none" : substr(al[j], 2)) "\t" ((gr[j] == "") ? "none" : substr(gr[j], 2)); t[c]++ }
            }
            printf "%d chromosomes, %d (%.4f) with no %s 2-field allele marker\n", last - 2, none, none / (last - 2), gene > "/dev/stderr"
            printf "%d chromosomes, %d (%.4f) carry %s %s\n", last - 2, nc, nc / (last - 2), gene, want > "/dev/stderr"
            print "N", "FREQ", "ALLELES", "GROUPS" > outf; close(outf)
            for (c in t) printf "%d\t%.4f\t%s\n", t[c], t[c] / nc, c | "sort -k1,1nr >> \"" outf "\""
        }' \
    || die "bcftools or awk failed on $vcf (see the ERROR above)"

log "written: ${out}.alleles.txt"
head -16 "${out}.alleles.txt"
