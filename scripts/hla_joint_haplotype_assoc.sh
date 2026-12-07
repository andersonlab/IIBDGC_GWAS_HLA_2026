#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_joint_haplotype_assoc.sh - section 3 of hla_fine_mapping_README.md.
#
# Driver for hla_joint_haplotype_assoc.R: the association of the joint
# haplotype across the amino acid positions selected by the stepwise search,
#
#   pheno ~ joint_haplotype_counts + covars
#
# with a p-value per haplotype and one omnibus LRT against pheno ~ covars. The
# covariates are ${ph}_${anc_sample}_with_array.covars and nothing else - the
# positions enter the model once, as the joint haplotype, and there is no
# --condition anywhere.
#
# WHICH POSITIONS. Read off the section 2 table,
# ${round_dir}/${ph}_${anc_sample}_selected_aa_all_rounds.txt, one AA_ID per
# round: rounds 0, 1, 2, ... in order, stopping at the first round whose
# OMNIBUS_PVALUE (column 15) is at or above pval_threshold. That is the set the
# driver would have selected had it been run at that threshold: each round's
# p-value is conditional on every round before it, so a later round that dips
# back below the threshold is reported with a NOTE and left out. Nothing is
# selected here and no fit is gated - a haplotype that did not converge is
# visible in the output (BETA, SE, PVALUE, GLM_WARNINGS) rather than filtered.
#
# THE WORK. One bcftools pass pulls every marker at the listed positions out of
# the phased VCF; the R script drops the composites (the rounds were fitted
# without them) and runs inside the HLA-TAPAS container, because it loads
# HLA-TAPAS' own functions from run_omnibus_test_LOGISTIC.R there rather than a
# copy of them.
#
# The pass is a full scan, not a seek. The markers of a position do NOT share a
# coordinate - the bp in the AA_ID is only the first one's: DRB1 70's sit at
# 32551952-32551978, and DRB1 85's L is at 32552611 while its A is at 32551907.
# A seek to the AA_ID's bp returns one marker per position, and the fit then
# runs on "carries that residue or not" without failing.
#
# Usage:
#
#   path_gwas=/path/to/ibdgwas/IIBDGC/
#   MEM=16000
#   bsub -J"hla_joint_haplo_cd_eur" -q normal \
#        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
#        -o ${path_gwas}HLA/result/log/hla_joint_haplo_cd_eur_p5e-8.stdout \
#        -e ${path_gwas}HLA/result/log/hla_joint_haplo_cd_eur_p5e-8.stderr \
#        bash -l .../hla_joint_haplotype_assoc.sh cd eur 5e-8
#
# Arguments: <ph> <anc_sample> [pval_threshold] [round_dir]
#
# pval_threshold defaults to 5e-8. round_dir is where the section 2 table is,
# absolute or relative to the fine_mapping directory, and defaults to
# ${fm}/condition - the table hla_fine_mapping_README.md builds. Pointing it at ${fm}
# reads the --covars search's table instead; the model is the same either way,
# only the list of positions differs.
#
# AA_IDS_FILE=<file> in the environment, one AA_ID per line, bypasses the table
# and fits that list as given; pval_threshold is then unused, and the outputs
# are named after the file instead of the threshold.
#
# FM=<dir> in the environment reads everything - the .fam, .pheno, covariates,
# phased VCF and the round directory - from <dir> instead of
# .../HLA/result/fine_mapping, e.g. a copy of an earlier run.
# OUT_DIR=<dir> writes the outputs there instead of into round_dir, which keeps
# an earlier run untouched; it is created if missing.
#
# Outputs, in round_dir (or OUT_DIR):
#
#   ${ph}_${anc_sample}_joint_haplo_<tag>.aa_ids        the positions fitted
#   ${ph}_${anc_sample}_joint_haplo_<tag>.haplo.txt     one row per haplotype
#   ${ph}_${anc_sample}_joint_haplo_<tag>.omnibus.txt   the omnibus row
#
# <tag> is p<pval_threshold>, so runs at 5e-8 and 1e-5 sit side by side.
# KEEP_WORK=1 leaves the extracted genotypes (.gt.txt) beside them.

set -u
set -o pipefail

ph=${1:?usage: hla_joint_haplotype_assoc.sh <ph> <anc_sample> [pval_threshold] [round_dir]}
anc_sample=${2:?usage: hla_joint_haplotype_assoc.sh <ph> <anc_sample> [pval_threshold] [round_dir]}
PVAL_THRESH=${3:-5e-8}
ROUND_DIR_ARG=${4:-}
AA_IDS_FILE=${AA_IDS_FILE:-}
KEEP_WORK=${KEEP_WORK:-0}
FM=${FM:-}
OUT_DIR=${OUT_DIR:-}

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
table=${round_dir}/${ph}_${anc_sample}_selected_aa_all_rounds.txt

# the R script sits beside this one; bound into the container explicitly, since
# a home directory on /nfs is not guaranteed to be mounted there
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
assoc_r=${script_dir}/hla_joint_haplotype_assoc.R

################################################################################
# Helpers
################################################################################

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

die() { log "ERROR: $*"; exit 1; }

################################################################################
# Preflight
################################################################################

for f in "$vcf" "$fam" "$pheno" "$covars" "$assoc_r"; do
    [ -s "$f" ] || die "missing or empty input: $f"
done
[ -d "$round_dir" ] || die "no such round directory: $round_dir"
out_dir=${OUT_DIR:-$round_dir}
mkdir -p "$out_dir" || die "cannot create output directory: $out_dir"

if [ -n "$AA_IDS_FILE" ]; then
    [ -s "$AA_IDS_FILE" ] || die "AA_IDS_FILE is set but missing or empty: $AA_IDS_FILE"
    tag=$(basename "$AA_IDS_FILE"); tag=${tag%.*}
else
    [ -s "$table" ] || die "missing or empty section 2 table: $table (run 2.1 first)"
    case $PVAL_THRESH in
        ''|*[!0-9eE.+-]*) die "pval_threshold is not a number: '${PVAL_THRESH}'" ;;
    esac
    awk -v t="$PVAL_THRESH" 'BEGIN{exit !(t+0 > 0 && t+0 <= 1)}' \
        || die "pval_threshold must be in (0,1]: '${PVAL_THRESH}'"
    tag=p${PVAL_THRESH}
fi

prefix=${out_dir}/${ph}_${anc_sample}_joint_haplo_${tag}
aa_ids=${prefix}.aa_ids
gt=${prefix}.gt.txt

# `bsub ... bash -l` loads no softpack module, so it has to come from here
if ! command -v bcftools >/dev/null; then
    log "bcftools not on PATH, loading ${MOD_POSTPROC}"
    module load "$MOD_POSTPROC" \
        || die "bcftools is not on PATH and 'module load ${MOD_POSTPROC}' failed - submit with bash -l so the module command exists"
fi
command -v bcftools >/dev/null || die "bcftools still not on PATH after loading ${MOD_POSTPROC}"

log "=== ${ph}_${anc_sample} joint haplotype (${tag}) ==="
log "inputs from ${fm}, rounds from ${round_dir}, outputs to ${out_dir}"

################################################################################
# 1. The positions
################################################################################

if [ -n "$AA_IDS_FILE" ]; then
    grep -v '^[[:space:]]*$' "$AA_IDS_FILE" > "$aa_ids" || die "cannot write $aa_ids"
    log "1. positions from ${AA_IDS_FILE}, as given"
else
    # table columns: 3 ROUND 4 GENE 5 AA_POS 6 POS 9 MARKER 15 OMNIBUS_PVALUE.
    # read by name-checked position, the way section 2 reads it: a table built
    # by an older script with other columns must stop this, not be misread
    hdr=$(head -n1 "$table" | cut -f3,4,5,6,9,15 | tr '\t' ' ')
    [ "$hdr" = "ROUND GENE AA_POS POS MARKER OMNIBUS_PVALUE" ] \
        || die "unexpected columns in ${table##*/}: 3,4,5,6,9,15 are '${hdr}', expected ROUND GENE AA_POS POS MARKER OMNIBUS_PVALUE"

    # one line per round: ROUND, AA_ID, OMNIBUS_PVALUE. the AA_ID is built from
    # GENE/AA_POS/POS and checked against the MARKER prefix on every row that
    # names one, and every row of a round must agree on both
    awk -F'\t' -v t="$PVAL_THRESH" '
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
        }' "$table" > "${prefix}.rounds.tmp" \
        || die "could not read one position per round out of ${table##*/}"

    # stop at the first round at or above the threshold, or without a p-value
    awk -F'\t' -v t="$PVAL_THRESH" '
        !stop && $3 != "NA" && $3 + 0 < t + 0 { print $2; n++; next }
        !stop { stop = 1; printf "round %s %s P=%s >= %s: stopping, rounds 0-%d taken\n", $1, $2, $3, t, $1 - 1 > "/dev/stderr"; next }
        $3 != "NA" && $3 + 0 < t + 0 { printf "NOTE: round %s %s P=%s is below %s but follows the stop, left out\n", $1, $2, $3, t > "/dev/stderr" }
        ' "${prefix}.rounds.tmp" > "$aa_ids" 2> "${prefix}.select.tmp"
    # into the stdout log with everything else, not left in .stderr
    while IFS= read -r line; do log "1. ${line}"; done < "${prefix}.select.tmp"
    rm -f "${prefix}.rounds.tmp" "${prefix}.select.tmp"
fi

N_POS=$(grep -c . "$aa_ids")
[ "$N_POS" -gt 0 ] || die "no position passes P < ${PVAL_THRESH} at round 0; nothing to fit"
[ "$N_POS" -gt 1 ] || log "NOTE: a single position - this is round 0's own unconditional omnibus, refitted"
log "1. ${N_POS} position(s): $(tr '\n' ' ' < "$aa_ids")"

################################################################################
# 2. Their markers, from the phased VCF
################################################################################

# a full scan, deliberately - see the header: no -r, the markers of a position
# are spread over several coordinates. ID~"^<AA_ID>_" for each: the trailing
# underscore keeps AA_DRB1_7_ from matching AA_DRB1_70_
expr=$(awk '{printf "%sID~\"^%s_\"", (NR > 1 ? " || " : ""), $0}' "$aa_ids")

bcftools view -i "$expr" "$vcf" -Ou \
    | bcftools query -H -f '%ID\t%REF\t%ALT[\t%GT]\n' > "$gt" \
    || die "2. bcftools extract failed"

N_MARKERS=$(( $(wc -l < "$gt") - 1 ))
[ "$N_MARKERS" -gt 0 ] || die "2. no marker extracted for the listed positions"
log "2. ${N_MARKERS} marker(s) extracted to ${gt##*/}"

################################################################################
# 3. The fit, inside the HLA-TAPAS container
################################################################################

module load "$MOD_SINGULARITY" || die "module load ${MOD_SINGULARITY} failed"

singularity exec -B /lustre -B "$script_dir" "$SIF" \
    Rscript "$assoc_r" \
        --gt "$gt" \
        --aa-ids "$aa_ids" \
        --fam "$fam" \
        --pheno "$pheno" \
        --covars "$covars" \
        --out "$prefix" \
        --maf-threshold "$MAF_THRESHOLD" \
        --tapas-script "$TAPAS_R" \
    || die "3. hla_joint_haplotype_assoc.R failed"

[ -s "${prefix}.haplo.txt" ] && [ -s "${prefix}.omnibus.txt" ] \
    || die "3. the R script exited 0 but ${prefix##*/}.haplo.txt / .omnibus.txt are missing"

if [ "$KEEP_WORK" = 1 ]; then
    log "KEEP_WORK=1, leaving ${gt##*/}"
else
    rm -f "$gt"
fi

log "=== done: ${prefix}.haplo.txt, ${prefix}.omnibus.txt ==="
