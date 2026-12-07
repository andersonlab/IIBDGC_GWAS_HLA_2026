#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_joint_additive_loo.sh - section 4 of hla_fine_mapping_README.md.
#
# Driver for hla_joint_additive_loo.R: the effect of each selected amino acid
# position given every other one, fitted on the UNION of the positions selected
# for every phenotype in PHENOS (cd and uc by default). A position selected for
# uc only is still fitted, and adjusted for, in cd, and the other way round.
#
#   additive:  pheno ~ AA_1 + ... + AA_K + covars, and one LRT per position
#              for dropping it (P_ADD), plus its marginal LRT (P_MARG)
#   pairs:     for each pair of positions, the additive model plus their
#              two-position cis haplotype terms (P in .pair.txt)
#   haplotype: off unless HAPLO=1 - the joint haplotype over all K, one LRT
#              per position for dropping it (P_HAPLO), and haplotype vs
#              additive (P_INTERACTION). Over a union of ~16 positions its MAF
#              filter drops most samples, which is why it is opt-in
#
# See the R script's header for the models; the covariates are
# ${ph}_${anc_sample}_with_array.covars, as everywhere else.
#
# WHICH POSITIONS. For each phenotype, the list section 3 would fit at
# pval_threshold - the same reading of the section 2 table, rounds 0, 1, 2, ...
# stopping at the first OMNIBUS_PVALUE at or above the threshold, or earlier at
# the first round 2.3 calls separated (|BETA| > BETA_MAX, SE > SE_MAX or P == 0
# on a tested row; every later round conditioned on it) - and then the
# union of those lists. The union is written once, shared by every phenotype's
# run, with one ROUND_<PH>/P_<PH> pair per phenotype (NA where that phenotype
# did not select the position) and SELECTED_IN, and those columns are carried
# into every .position.txt, so each row says where it came from.
#
# Usage:
#
#   bsub ... bash -l .../hla_joint_additive_loo.sh cd eur 5e-8
#
# Arguments: <ph> <anc_sample> [pval_threshold] [round_dir]
#
# pval_threshold defaults to 5e-8 and names the outputs; round_dir is as in
# hla_joint_haplotype_assoc.sh, default ${fm}/condition.
#
# Environment:
#   PHENOS="cd uc"        the phenotypes whose selections are unioned
#   POSITIONS_FILE=<f>    bypass the tables: a tab-separated file with header
#                         and an AA_ID column, fitted as given; outputs are
#                         named after the file
#   HAPLO=1               also fit the K-position joint haplotype model
#   SKIP_PAIRS=1          skip the pairwise cis-interaction fits
#   BETA_MAX=10 SE_MAX=10 the 2.3 separation bounds the lists are cut at
#   KEEP_WORK=1           leave the extracted genotypes (.gt.txt)
#   FM=<dir>              read the inputs and the round directory from <dir>
#                         instead of .../HLA/result/fine_mapping, e.g. a
#                         copy of an earlier run
#   OUT_DIR=<dir>         write the union and the outputs there instead of
#                         into round_dir, so an earlier run stays untouched
#
# Outputs, in round_dir (or OUT_DIR), <tag> being p<pval_threshold>:
#
#   ${anc_sample}_union_<tag>.positions.txt              the union, shared
#   ${ph}_${anc_sample}_union_<tag>.position.txt         one row per position
#   ${ph}_${anc_sample}_union_<tag>.residue.txt          one row per residue
#   ${ph}_${anc_sample}_union_<tag>.pair.txt             one row per pair
#   ${ph}_${anc_sample}_union_<tag>.model.txt            one row

set -u
set -o pipefail

ph=${1:?usage: hla_joint_additive_loo.sh <ph> <anc_sample> [pval_threshold] [round_dir]}
anc_sample=${2:?usage: hla_joint_additive_loo.sh <ph> <anc_sample> [pval_threshold] [round_dir]}
PVAL_THRESH=${3:-5e-8}
ROUND_DIR_ARG=${4:-}
PHENOS=${PHENOS:-cd uc}
POSITIONS_FILE=${POSITIONS_FILE:-}
HAPLO=${HAPLO:-0}
SKIP_PAIRS=${SKIP_PAIRS:-0}
KEEP_WORK=${KEEP_WORK:-0}
FM=${FM:-}
OUT_DIR=${OUT_DIR:-}
# the separation bounds of 2.3
BETA_MAX=${BETA_MAX:-10}
SE_MAX=${SE_MAX:-10}

################################################################################
# Configuration - keep in step with hla_fine_mapping_README.md
################################################################################

path_gwas=/path/to/ibdgwas/IIBDGC/
fm=${FM:-${path_gwas}HLA/result/fine_mapping}

# the same --maf-threshold the rounds passed to OMNIBUS_LOGISTIC
MAF_THRESHOLD=0.005

MOD_POSTPROC=your_postprocess_module   # or run inside iibdgc_postprocess_10_singularity.sif
MOD_SINGULARITY=your_singularity_module
SIF=/path/to/hla-tapas.sif
TAPAS_R=/opt/HLA-TAPAS/HLAassoc/src/run_omnibus_test_LOGISTIC.R

case ${ROUND_DIR_ARG} in
    '')  round_dir=${fm}/condition ;;
    /*)  round_dir=$ROUND_DIR_ARG ;;
    *)   round_dir=${fm}/${ROUND_DIR_ARG} ;;
esac

vcf=${fm}/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz
fam=${fm}/data/${ph}_${anc_sample}.fam
pheno=${fm}/phenotypes/${ph}_${anc_sample}.pheno
covars=${fm}/phenotypes/${ph}_${anc_sample}_with_array.covars

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
loo_r=${script_dir}/hla_joint_additive_loo.R

################################################################################
# Helpers
################################################################################

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

die() { log "ERROR: $*"; exit 1; }

################################################################################
# Preflight
################################################################################

for f in "$vcf" "$fam" "$pheno" "$covars" "$loo_r"; do
    [ -s "$f" ] || die "missing or empty input: $f"
done
[ -d "$round_dir" ] || die "no such round directory: $round_dir"
out_dir=${OUT_DIR:-$round_dir}
mkdir -p "$out_dir" || die "cannot create output directory: $out_dir"

if [ -n "$POSITIONS_FILE" ]; then
    [ -s "$POSITIONS_FILE" ] || die "POSITIONS_FILE is set but missing or empty: $POSITIONS_FILE"
    tag=$(basename "$POSITIONS_FILE"); tag=${tag%.*}
    positions=$POSITIONS_FILE
else
    case $PVAL_THRESH in
        ''|*[!0-9eE.+-]*) die "pval_threshold is not a number: '${PVAL_THRESH}'" ;;
    esac
    awk -v t="$PVAL_THRESH" 'BEGIN{exit !(t+0 > 0 && t+0 <= 1)}' \
        || die "pval_threshold must be in (0,1]: '${PVAL_THRESH}'"
    tag=union_p${PVAL_THRESH}
    positions=${out_dir}/${anc_sample}_union_p${PVAL_THRESH}.positions.txt
    for p in $PHENOS; do
        [ -s "${round_dir}/${p}_${anc_sample}_selected_aa_all_rounds.txt" ] \
            || die "missing or empty section 2 table for ${p}: ${round_dir}/${p}_${anc_sample}_selected_aa_all_rounds.txt (run 2.1 first)"
    done
fi

prefix=${out_dir}/${ph}_${anc_sample}_${tag}
gt=${prefix}.gt.txt

if ! command -v bcftools >/dev/null; then
    log "bcftools not on PATH, loading ${MOD_POSTPROC}"
    module load "$MOD_POSTPROC" \
        || die "bcftools is not on PATH and 'module load ${MOD_POSTPROC}' failed - submit with bash -l so the module command exists"
fi
command -v bcftools >/dev/null || die "bcftools still not on PATH after loading ${MOD_POSTPROC}"

log "=== ${ph}_${anc_sample} per-position leave-one-out (${tag}) ==="
log "inputs from ${fm}, rounds from ${round_dir}, outputs to ${out_dir}"

################################################################################
# 1. The positions: each phenotype's list, then their union
################################################################################

if [ -n "$POSITIONS_FILE" ]; then
    head -n1 "$positions" | tr '\t' '\n' | grep -qx AA_ID || die "no AA_ID column in ${positions}"
    log "1. positions from ${positions}, as given"
else
    work=$(mktemp -d "${out_dir}/.union_${ph}_${anc_sample}.XXXXXX") || die "cannot create a work directory in ${out_dir}"
    trap 'rm -rf "$work"' EXIT

    for p in $PHENOS; do
        table=${round_dir}/${p}_${anc_sample}_selected_aa_all_rounds.txt

        # as hla_joint_haplotype_assoc.sh reads it: columns checked by name,
        # one AA_ID per round, built from GENE/AA_POS/POS and checked against
        # the MARKER prefix
        hdr=$(head -n1 "$table" | cut -f3,4,5,6,9,11,13,14,15,18 | tr '\t' ' ')
        [ "$hdr" = "ROUND GENE AA_POS POS MARKER BETA SE PVALUE OMNIBUS_PVALUE HAPLO_ROW" ] \
            || die "unexpected columns in ${table##*/}: 3,4,5,6,9,11,13,14,15,18 are '${hdr}', expected ROUND GENE AA_POS POS MARKER BETA SE PVALUE OMNIBUS_PVALUE HAPLO_ROW"

        # the earliest separated round, by the rule of 2.3: a tested row with
        # |BETA| or SE above the bounds, or P of exactly 0. every round from it
        # on conditioned on a separated fit, so none of their positions is taken
        sep=$(awk -F'\t' -v bmax="$BETA_MAX" -v smax="$SE_MAX" '
            NR > 1 && $18 == "yes" {
                b = $11 + 0; s = $13 + 0
                if (b > bmax || b < -bmax || s > smax || $14 + 0 == 0)
                    if (first == "" || $3 + 0 < first + 0) first = $3 + 0
            }
            END { print first }' "$table")
        [ -n "$sep" ] && log "1. WARNING: ${p}: round ${sep} separated (2.3); rounds ${sep} onwards are not taken"

        awk -F'\t' '
            NR == 1 { next }
            {
                r = $3; id = "AA_" $4 "_" $5 "_" $6
                if ($9 != "NA" && index($9, id "_") != 1) {
                    printf "ERROR: round %s: MARKER %s is not at %s\n", r, $9, id > "/dev/stderr"; bad = 1
                }
                if (r in aa) {
                    if (aa[r] != id || p[r] != $15) {
                        printf "ERROR: round %s has rows at %s/P=%s and %s/P=%s\n", r, aa[r], p[r], id, $15 > "/dev/stderr"; bad = 1
                    }
                } else { aa[r] = id; p[r] = $15; if (r + 0 > max) max = r + 0 }
            }
            END {
                if (bad) exit 1
                for (r = 0; r <= max; r++) {
                    if (!(r in aa)) { printf "ERROR: round %d is not in the table\n", r > "/dev/stderr"; exit 1 }
                    print r "\t" aa[r] "\t" p[r]
                }
            }' "$table" > "${work}/${p}.rounds" \
            || die "could not read one position per round out of ${table##*/}"

        # stop at the first round at or above the threshold, as section 3 does,
        # or at the first separated round, whichever comes first
        awk -F'\t' -v t="$PVAL_THRESH" -v ph="$p" -v sep="$sep" '
            !stop && sep != "" && $1 + 0 >= sep + 0 { stop = 1; printf "%s: round %s %s separated: stopping, rounds 0-%d taken\n", ph, $1, $2, $1 - 1 > "/dev/stderr"; next }
            !stop && $3 != "NA" && $3 + 0 < t + 0 { print; next }
            !stop { stop = 1; printf "%s: round %s %s P=%s >= %s: stopping, rounds 0-%d taken\n", ph, $1, $2, $3, t, $1 - 1 > "/dev/stderr"; next }
            $3 != "NA" && $3 + 0 < t + 0 { printf "NOTE: %s round %s %s P=%s is below %s but follows the stop, left out\n", ph, $1, $2, $3, t > "/dev/stderr" }
            ' "${work}/${p}.rounds" > "${work}/${p}.sel" 2> "${work}/${p}.msg"
        while IFS= read -r line; do log "1. ${line}"; done < "${work}/${p}.msg"
        log "1. ${p}: $(wc -l < "${work}/${p}.sel") position(s)"
    done

    # the union, sorted by gene and amino acid position, with each phenotype's
    # round and p-value. written to a temporary name and moved, so the jobs of
    # the other phenotypes - which write the identical file - never read half
    awk -F'\t' -v phenos="$PHENOS" -v dir="$work" '
        BEGIN {
            np = split(phenos, P, " ")
            for (i = 1; i <= np; i++) {
                f = dir "/" P[i] ".sel"
                while ((getline line < f) > 0) {
                    split(line, x, "\t")
                    if (!(x[2] in seen)) { seen[x[2]] = 1; ids[++n] = x[2] }
                    rd[x[2], i] = x[1]; pv[x[2], i] = x[3]
                }
                close(f)
            }
            printf "AA_ID\tGENE\tAA_POS\tPOS"
            for (i = 1; i <= np; i++) printf "\tROUND_%s\tP_%s", toupper(P[i]), toupper(P[i])
            printf "\tSELECTED_IN\n"
            for (j = 1; j <= n; j++) {
                id = ids[j]; split(id, s, "_")
                printf "%s\t%s\t%s\t%s", id, s[2], s[3], s[4]
                sel = ""; k = 0
                for (i = 1; i <= np; i++) {
                    if ((id, i) in rd) { printf "\t%s\t%s", rd[id, i], pv[id, i]; sel = sel (k++ ? "," : "") P[i] }
                    else printf "\tNA\tNA"
                }
                printf "\t%s\n", sel
            }
        }' > "${work}/union.unsorted" \
        || die "could not build the union"
    { head -n1 "${work}/union.unsorted"; tail -n +2 "${work}/union.unsorted" | sort -t$'\t' -k2,2 -k3,3n; } \
        > "${work}/union.txt" || die "could not sort the union"
    mv -f "${work}/union.txt" "$positions" || die "cannot write ${positions}"
fi

N_POS=$(( $(wc -l < "$positions") - 1 ))
[ "$N_POS" -gt 0 ] || die "no position in ${positions}; nothing to fit"
log "1. ${N_POS} position(s) in ${positions##*/}:"
while IFS= read -r line; do log "    ${line}"; done < <(column -t -s$'\t' "$positions" 2>/dev/null || cat "$positions")

################################################################################
# 2. Their markers, from this phenotype's phased VCF
################################################################################

# a full scan, deliberately - see hla_joint_haplotype_assoc.sh: the markers of
# a position are spread over several coordinates
col=$(head -n1 "$positions" | tr '\t' '\n' | grep -nx AA_ID | cut -d: -f1)
expr=$(tail -n +2 "$positions" | cut -f"$col" | awk '{printf "%sID~\"^%s_\"", (NR > 1 ? " || " : ""), $0}')

bcftools view -i "$expr" "$vcf" -Ou \
    | bcftools query -H -f '%ID\t%REF\t%ALT\t%INFO/AR2[\t%GT]\n' > "$gt" \
    || die "2. bcftools extract failed"

N_MARKERS=$(( $(wc -l < "$gt") - 1 ))
[ "$N_MARKERS" -gt 0 ] || die "2. no marker extracted for the listed positions"
log "2. ${N_MARKERS} marker(s) extracted to ${gt##*/}"

################################################################################
# 3. The fits, inside the HLA-TAPAS container
################################################################################

module load "$MOD_SINGULARITY" || die "module load ${MOD_SINGULARITY} failed"

skip=()
[ "$HAPLO" = 1 ] && skip+=(--haplo)
[ "$SKIP_PAIRS" = 1 ] && skip+=(--skip-pairs)

singularity exec -B /lustre -B "$script_dir" "$SIF" \
    Rscript "$loo_r" \
        --gt "$gt" \
        --positions "$positions" \
        --fam "$fam" \
        --pheno "$pheno" \
        --covars "$covars" \
        --out "$prefix" \
        --maf-threshold "$MAF_THRESHOLD" \
        --tapas-script "$TAPAS_R" \
        ${skip[@]+"${skip[@]}"} \
    || die "3. hla_joint_additive_loo.R failed"

for s in position residue pair model; do
    [ -s "${prefix}.${s}.txt" ] || die "3. the R script exited 0 but ${prefix##*/}.${s}.txt is missing"
done

if [ "$KEEP_WORK" = 1 ]; then
    log "KEEP_WORK=1, leaving ${gt##*/}"
else
    rm -f "$gt"
fi

log "=== done: ${prefix}.{position,residue,pair,model}.txt ==="
