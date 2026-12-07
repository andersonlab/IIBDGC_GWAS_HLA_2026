#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_round0_residue_count.sh - step 11d of hla_fine_mapping_README.md.
#
# How many amino acid positions, and residues at each, the round-0 omnibus of
# section 1 ran through after its MAF filter (--maf-threshold 0.005). The
# omnibus output lists every residue of a position (AA, N_AA), including those
# below the threshold, so the residue frequencies are recomputed over this
# phenotype's samples from the phased VCF, as hla_selected_aa_summary_table_condition.sh
# does (+fill-tags AF; ALT = residue present), and counted at AF >= threshold.
#
# Cross-check: at round 0, N_HAPLO is the residues passing the filter plus one
# for the all-absent class when there is one (DRB1 70: D, Q, R + none = 4), so
# every position should have kept = N_HAPLO or N_HAPLO - 1. A position left with
# a single residue is not tested by the omnibus (N_HAPLO, DOF, PVALUE NA) and is
# labelled untested. Any other is listed as CHECK in the log and flagged in the table.
#
# Usage:
#
#   bsub ... bash -l .../hla_round0_residue_count.sh cd eur
#
# Arguments: <ph> <anc_sample> [maf_threshold]   (default 0.005, the driver's)
#
# Environment:
#   FM=<dir>       read data/ and condition/ from <dir> instead of
#                  .../HLA/result/fine_mapping, e.g. an earlier run
#   OUT_DIR=<dir>  write the outputs there instead of ${FM}/condition
#
# Outputs, in ${FM}/condition (or OUT_DIR):
#
#   ${ph}_${anc_sample}_round0_residue_count.position.txt  one row per position:
#       AA_ID GENE AA_POS N_AA N_KEPT N_HAPLO DOF CHECK (ok / all_absent / untested / CHECK)
#   ${ph}_${anc_sample}_round0_residue_count.gene.txt      per gene and total:
#       GENE N_POSITIONS N_RESIDUES_LISTED N_RESIDUES_KEPT N_TESTED N_RESIDUES_TESTED
#       (the last two: positions the omnibus tested, and the residues kept at them)

set -u
set -o pipefail

MOD_POSTPROC=your_postprocess_module   # or run inside iibdgc_postprocess_10_singularity.sif

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }
die() { log "ERROR: $*"; exit 1; }

[ $# -ge 2 ] || die "usage: hla_round0_residue_count.sh <ph> <anc_sample> [maf_threshold]"
ph=$1
anc_sample=$2
MAF=${3:-0.005}

FM=${FM:-/path/to/ibdgwas/IIBDGC/HLA/result/fine_mapping}
OUT_DIR=${OUT_DIR:-${FM}/condition}
om=${FM}/condition/${ph}_${anc_sample}_omnibus_all_round0.txt
vcf=${FM}/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz
out=${OUT_DIR}/${ph}_${anc_sample}_round0_residue_count

log "inputs: ${om} and ${vcf}; maf-threshold ${MAF}; outputs to ${out}.{position,gene}.txt"
[ -s "$om" ]  || die "no round-0 omnibus: $om"
[ -s "$vcf" ] || die "no phased VCF: $vcf"
mkdir -p "$OUT_DIR" || die "cannot create $OUT_DIR"

if ! command -v bcftools >/dev/null; then
    log "bcftools not on PATH, loading ${MOD_POSTPROC}"
    module load "$MOD_POSTPROC" \
        || die "bcftools is not on PATH and 'module load ${MOD_POSTPROC}' failed - submit with bash -l so the module command exists"
fi
command -v bcftools >/dev/null || die "bcftools still not on PATH after loading ${MOD_POSTPROC}"

# the columns by name, so a reordered header cannot shift them
read -r c_aa c_nhaplo < <(head -1 "$om" | awk -F'\t' '{for (i=1;i<=NF;i++) c[$i]=i; print c["AA"]+0, c["N_HAPLO"]+0}')
[ "$c_aa" -gt 0 ] && [ "$c_nhaplo" -gt 0 ] || die "no AA or N_HAPLO column in $om"

work=$(mktemp -d "${OUT_DIR}/.round0_residue_count_${ph}.XXXXXX") || die "cannot create a work directory"
trap 'rm -rf "$work"' EXIT

awk -F'\t' -v c=$c_aa 'NR>1 && $1 ~ /^AA_/ {n=split($c,a,","); for (i=1;i<=n;i++) print a[i]}' "$om" \
    | sort -u > "${work}/ids"
[ -s "${work}/ids" ] || die "no residues listed in the AA column of $om"

bcftools view -i "ID=@${work}/ids" "$vcf" -Ou \
    | bcftools +fill-tags -Ou -- -t AF \
    | bcftools query -f '%ID\t%INFO/AF\n' > "${work}/af" \
    || die "bcftools could not extract the residue records from $vcf"
log "$(wc -l < "${work}/ids") residues listed, $(wc -l < "${work}/af") found in the VCF"

awk -F'\t' -v OFS='\t' -v maf=$MAF -v ca=$c_aa -v ch=$c_nhaplo -v pos_out="${out}.position.txt" '
    FNR==NR {af[$1]=$2; next}
    FNR==1  {print "AA_ID", "GENE", "AA_POS", "N_AA", "N_KEPT", "N_HAPLO", "DOF", "CHECK" > pos_out; next}
    $1 ~ /^AA_/ {
        split($1, g, "_"); n = split($ca, a, ","); k = 0
        for (i = 1; i <= n; i++) { if (!(a[i] in af)) miss++; else if (af[a[i]] >= maf) k++ }
        chk = ($ch == "NA" && k <= 1) ? "untested" : (k == $ch) ? "ok" : (k == $ch - 1) ? "all_absent" : "CHECK"
        if (chk == "CHECK") print "  CHECK " $1 ": " k " residues >= " maf ", N_HAPLO " $ch > "/dev/stderr"
        print $1, g[2], g[3], n, k, $ch, ($ch == "NA" ? "NA" : $ch - 1), chk > pos_out
        P[g[2]]++; R[g[2]] += n; K[g[2]] += k; TP++; TR += n; TK += k; C[chk]++
        if (chk != "untested") { T[g[2]]++; TT++; KT[g[2]] += k; TKT += k }
    }
    END {
        print "GENE", "N_POSITIONS", "N_RESIDUES_LISTED", "N_RESIDUES_KEPT", "N_TESTED", "N_RESIDUES_TESTED"
        for (x in P) print x, P[x], R[x], K[x], T[x] + 0, KT[x] + 0 | "sort"
        close("sort")
        print "total", TP, TR, TK, TT, TKT
        printf "kept = N_HAPLO at %d, N_HAPLO - 1 (all-absent class) at %d, untested (one residue) at %d, neither at %d; residues not in the VCF %d\n",
               C["ok"], C["all_absent"], C["untested"] + 0, C["CHECK"] + 0, miss + 0 > "/dev/stderr"
    }' "${work}/af" "$om" > "${out}.gene.txt" \
    || die "could not count the residues"

cat "${out}.gene.txt"
log "written: ${out}.position.txt ${out}.gene.txt"
