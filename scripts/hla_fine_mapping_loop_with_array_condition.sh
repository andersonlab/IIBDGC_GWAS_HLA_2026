#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_fine_mapping_loop_with_array_condition.sh - automated driver for the
# stepwise conditional rounds of scripts/hla_fine_mapping_v2_condition.md.
#
# Same search as hla_fine_mapping_loop_with_array.sh - same rounds, same
# stopping rule, same QC gates - but the amino acids selected in earlier rounds
# are conditioned on through OMNIBUS_LOGISTIC's --condition rather than by
# appending their dosages to the covariate file.
#
# WHAT THAT CHANGES, concretely:
#
#   --covars is FIXED at ${ph}_${anc_sample}_with_array.covars for every round.
#   There are no per-round .covars files, hla_next_covars.R is not called, and
#   the residue dosages are never extracted - so the 1.5 bcftools/plink2 steps
#   of the --covars driver are gone too.
#
#   Round R instead passes --condition with the AA_IDs selected in rounds
#   0..R-1. --condition takes POSITIONS, not residue markers: the R code
#   subsets on aa_phased$AA_ID %in% AA_ID, so it is one AA_ID per round
#   (AA_DRB1_70_32551952), and every one-hot marker at that position comes with
#   it. The python wrapper's --help calls that argument a file name; it is not
#   one for this subcommand - HLAassoc.py pastes the value straight into the
#   Rscript command line - so the AA_IDs go in as one space-separated argument.
#   Each round still writes ${ph}_${anc_sample}_round${R}.condition, one AA_ID
#   per line: it is the record of what the round conditioned on, and the mtime
#   the omnibus reuse check compares against.
#
#   The model is not the same model. next_covars_haplo()/get_haplo() build the
#   joint haplotype across the conditioned positions and it enters the base
#   model as haplotype counts (pheno ~ haplo + covars), and the tested
#   position's markers are column-bound onto the conditioned ones before the
#   haplotypes are built. So each round tests "the joint haplotype including
#   this position" against "the conditioned haplotype alone", where the
#   --covars driver tested a position against additive per-residue dosages.
#   N_HAPLO_ADD stops equalling N_HAPLO (that is the evidence the conditioning
#   arrived), the ^A+$ reference test now spans the conditioned markers too, and
#   the .haplo.txt HAPLO column becomes a multi-position haplotype rather than a
#   single residue name.
#
# Everything this driver writes goes under ${fm}/condition/, including the round
# counter, so it cannot collide with the --covars run in ${fm}/ and the two can
# be compared round by round afterwards. That directory name is also what
# hla_selected_aa_summary_table.sh would take as its round_dir argument, if and
# when the section 2 scripts are adapted to multi-position haplotypes - they are
# NOT adapted today and will mark every selected marker HAPLO_ROW=no if pointed
# at these outputs.
#
# Usage (submit the driver itself to a long queue, it mostly just waits):
#
#   path_gwas=/path/to/ibdgwas/IIBDGC/
#   MEM=2000
#   bsub -J"hla_fm_cond_cd_eur" -q week \
#        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
#        -o ${path_gwas}HLA/result/log/hla_fm_cond_cd_eur_round0.stdout \
#        -e ${path_gwas}HLA/result/log/hla_fm_cond_cd_eur_round0.stderr \
#        bash -l .../hla_fine_mapping_loop_with_array_condition.sh cd eur 30
#
# Arguments: <ph> <anc_sample> [max_rounds] [pval_threshold]
#
# Rounds keep going for as long as the omnibus test finds an amino acid position
# below pval_threshold, and stop the first time the top remaining hit is at or
# above it. max_rounds is only a safety stop for a loop that is not converging;
# hitting it is an error, not a normal finish.
#
# RESUMING AT A LOOSER THRESHOLD works exactly as in the --covars driver: the
# round counter still holds the round 1.4 stopped on, and the conditioning set
# is rebuilt from the per-round top_aa files rather than carried in a file that
# has to stay in step, so relaunching with a larger pval_threshold picks up
# where it stopped. See 1.1b of scripts/hla_fine_mapping_v2_condition.md.

set -u
set -o pipefail

ph=${1:?usage: hla_fine_mapping_loop_with_array_condition.sh <ph> <anc_sample> [max_rounds] [pval_threshold]}
anc_sample=${2:?usage: hla_fine_mapping_loop_with_array_condition.sh <ph> <anc_sample> [max_rounds] [pval_threshold]}
MAX_ROUNDS=${3:-20}   # safety cap only; convergence at P >= PVAL_THRESH is the real stop

################################################################################
# Configuration - keep in step with scripts/hla_fine_mapping_v2_condition.md
################################################################################

path_gwas=/path/to/ibdgwas/IIBDGC/
fm=${path_gwas}HLA/result/fine_mapping
cond=${fm}/condition
logdir=${path_gwas}HLA/result/log

# The stopping rule, and the only one: the search ends the first time the top
# remaining converged position is at or above this. 5e-8 is the genome-wide
# threshold the primary run uses; pass a larger one as the fourth argument to
# extend a converged run into the rounds it stopped short of.
# Anything selected above 5e-8 is exploratory - say so wherever it is reported.
PVAL_THRESH=${4:-5e-8}

case $PVAL_THRESH in
    ''|*[!0-9eE.+-]*) echo "ERROR: pval_threshold is not a number: '${PVAL_THRESH}'" >&2; exit 1 ;;
esac
awk -v t="$PVAL_THRESH" 'BEGIN{exit !(t+0 > 0 && t+0 <= 1)}' \
    || { echo "ERROR: pval_threshold must be in (0,1]: '${PVAL_THRESH}'" >&2; exit 1; }

# HLA-TAPAS' own default, and the same value the --covars run used, so the two
# searches differ only in how they condition. Anything rarer is where the
# omnibus fits fall over.
MAF_THRESHOLD=0.005

# Bounds for the per-residue separation gate below. Past these a fit has not
# converged, it has separated. The gate reads the .haplo.txt rows, which under
# --condition are joint haplotypes rather than single residues; the numbers it
# tests (BETA, SE, a Wald p-value of exactly 0) mean the same thing either way,
# so the gate still does its job, but a flagged row now names a haplotype.
BETA_MAX=10
SE_MAX=10

# The omnibus step is the expensive one and --condition makes it more so: the
# haplotype space at round R spans R+1 positions, so both the number of distinct
# haplotypes and the length of the strings get_haplo() matches on grow with
# depth. If a deep round is killed for memory, that is the reason, and the fix is
# to raise this, not to lower --maf-threshold.
#
# In practice that growth has shown up as time rather than resident memory: the
# footprint is dominated by loading the phased VCF and was flat to within ~100 MB
# across cd rounds 0-8 (peak 324,415 MB) and uc rounds 0-7 (peak 300,951 MB).
# 400 GB rather than the 340 GB the --covars run used is headroom, not a response
# to observed growth - at 340 GB the cd peak was 95% of the allocation, and a
# TERM_MEMLIMIT this deep costs the same half-day a runlimit kill does.
# MEM_OMNIBUS in the environment overrides it, e.g. 340000 for cd and 320000 for
# uc - 5% above the measured peaks, which the flat profile makes safe.
MEM_OMNIBUS=${MEM_OMNIBUS:-400000}

# ...and the growth that is real is in wall clock. Measured omnibus runtimes:
#
#   round     0    1    2    3    4     5     6     7     8
#   cd (h)  3.0  3.3  3.8  3.2  4.2   5.5   6.6   8.9   >12 (killed)
#   uc (h)  2.9  3.9  4.4  3.7  4.2   9.5  10.3   >12 (killed)
#
# ~1.3x per round from round 4 on: round 10 at ~20 h, round 12 at ~33 h, round 15
# at ~72 h, round 18 at ~159 h. `normal` is 12 h and killed cd round 8 and uc
# round 7 with TERM_RUNLIMIT (SIGUSR2, so the step exits 140 and run_step dies on
# it); `long` at 48 h would only push the same failure to about round 14. `week`
# at 168 h covers the extrapolation to round 18, well past where the 1e-5 search
# in 1.1 of the .md should converge, and it dispatches sooner than basement.
#
# The driver that submits this is itself on `basement` (30 days), and that
# pairing must not be inverted. run_step blocks on the round through `bsub -K`,
# so the parent's run limit has to be at least the child's. Were the parent the
# shorter of the two, a round starting near its expiry would be orphaned: the
# 400 GB omnibus carrying on unsupervised after the driver died, with a relaunch
# racing it on the same output prefix.
#
# Rounds 0-6 go to long (48 h) and rounds 7 on to week. In Oct 2026 week's only
# hosts with the memory (hpc-node, hpc-node, ~730 GB) were closed by the
# admins, and round 0 sat pending with "no suitable hosts"; long runs on
# standard_hosts, which has open big-memory hosts, and its 48 h covers the
# measured runtimes through round 6 (10.3 h at most) with room to spare. Each
# can be overridden from the environment; QUEUE_OMNIBUS_EARLY= (empty) sends
# every round to QUEUE_OMNIBUS. basement for the driver still outlives both.
QUEUE_OMNIBUS_EARLY=${QUEUE_OMNIBUS_EARLY-long}
QUEUE_SWITCH_ROUND=${QUEUE_SWITCH_ROUND:-7}
QUEUE_OMNIBUS=${QUEUE_OMNIBUS:-week}

# The omnibus is the only step that runs on a farm node now: without the dosage
# extraction there is no bcftools or plink2 call left in a round, so the
# postprocess module the --covars driver loaded for them is not needed here.
SIF=/path/to/hla-tapas.sif
MOD_SINGULARITY=your_singularity_module

vcf=${fm}/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz
bim=${path_gwas}HLA/HLA_TAPAS/HLA-TAPAS/resources/1000G.bglv4.bim
fam=${fm}/data/${ph}_${anc_sample}.fam
pheno=${fm}/phenotypes/${ph}_${anc_sample}.pheno

# The covariates, for every round: PCs + array/dataset, and nothing else ever.
# No AA dosage is added to this file at any point - that is the whole difference
# between this driver and hla_fine_mapping_loop_with_array.sh.
covars=${fm}/phenotypes/${ph}_${anc_sample}_with_array.covars

round_file=${cond}/${ph}_${anc_sample}_round.txt
stepdir=${cond}/.driver_steps/${ph}_${anc_sample}

################################################################################
# Helpers
################################################################################

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

die() { log "ERROR: $*"; exit 1; }

# run_step <jobname> <mem> <logbase> <command> [queue]
# Blocks until the job finishes; propagates its exit status.
#
# The command is written to a file and the file is what gets submitted, rather
# than passing it inline. bsub re-joins its argv into a single command string on
# the execution host, which mangles nested quoting. The step files double as a
# record of exactly what each round ran - including the --condition list, which
# is the one argument worth being able to read back.
run_step() {
    local jobname=$1 mem=$2 logbase=$3 cmd=$4 queue=${5:-$QUEUE_OMNIBUS}
    local stepfile=${stepdir}/${jobname}.sh

    {
        echo '#!/bin/bash'
        echo 'set -e -o pipefail'
        echo "$cmd"
    } > "$stepfile"
    chmod +x "$stepfile"

    log "submitting ${jobname} to ${queue}, ${mem} MB (${stepfile})"
    bsub -K -J"$jobname" -q "$queue" \
        -M"$mem" -R"select[mem>$mem] rusage[mem=$mem] span[hosts=1]" \
        -o "${logbase}.stdout" -e "${logbase}.stderr" \
        bash -l "$stepfile"
    local rc=$?
    [ $rc -eq 0 ] || die "${jobname} failed with status ${rc}; see ${logbase}.stderr"
    log "finished ${jobname}"
}

# aa_id_of_round <round>
# The AA_ID selected in that round, read from its top_aa file.
#
# Field 8 is the AA_ID, appended by 1.3 below. A top_aa file written by the
# --covars driver has only seven fields, so fall back to deriving the AA_ID from
# the first marker in field 3: AA_DQB1_37_32632741_exon2_D -> AA_DQB1_37_32632741,
# which is how the omnibus builds AA_ID in the first place (the first four
# underscore-separated fields of the marker name).
aa_id_of_round() {
    local r=$1 f=${cond}/${ph}_${anc_sample}_top_aa_round$1.txt
    [ -s "$f" ] || die "cannot rebuild the conditioning set: no top_aa file for round ${r} (${f})"

    local id
    id=$(awk -F'\t' 'NR==1 {
             if (NF >= 8 && $8 != "") { print $8; exit }
             split($3, m, ","); n = split(m[1], p, "_")
             if (n >= 4) print p[1]"_"p[2]"_"p[3]"_"p[4]
         }' "$f")

    case $id in
        AA_*_*_*) printf '%s\n' "$id" ;;
        *) die "round ${r}'s top_aa file does not yield an AA_ID: '${id}' (${f})" ;;
    esac
}

################################################################################
# Preflight
################################################################################

for f in "$vcf" "$bim" "$fam" "$pheno" "$covars"; do
    [ -s "$f" ] || die "missing or empty input: $f"
done

mkdir -p "$stepdir" || die "cannot create $stepdir"

# No round file means nothing has been run for this ph/anc_sample yet: start at 0
if [ -s "$round_file" ]; then
    START_ROUND=$(cat "$round_file")
    case $START_ROUND in
        ''|*[!0-9]*) die "$round_file does not hold a round number: '${START_ROUND}'" ;;
    esac
else
    START_ROUND=0
    echo 0 > "$round_file" || die "cannot write $round_file"
    log "no round file, starting from round 0 (wrote ${round_file})"
fi

# Upper bound on any legitimate deviance difference: a nested model comparison
# cannot reduce deviance by more than the null model contains. 2*N*H(p) with
# H the binary entropy of the case fraction. Used as the QC gate below.
NULL_DEV=$(awk '{n++; if ($3+0 == 1) k++} END {p=k/n; printf "%.0f", 2*n*(-(p*log(p)+(1-p)*log(1-p)))}' "$pheno")
[ -n "$NULL_DEV" ] || die "could not compute null deviance from $pheno"

log "=== ${ph}_${anc_sample} (conditioning through --condition) ==="
log "starting from round ${START_ROUND}, max ${MAX_ROUNDS} rounds"
log "maf-threshold=${MAF_THRESHOLD}  pval-threshold=${PVAL_THRESH}  null deviance=${NULL_DEV}"
log "covariates (fixed for every round): ${covars}"

################################################################################
# Round loop: conditioning set -> 1.2 -> 1.3 -> QC -> 1.4 -> 1.5
################################################################################

while :; do

    ROUND=$(cat "$round_file")

    # The loop's real exit is convergence in 1.4 below. This is only here to stop
    # a runaway if something keeps clearing the threshold that should not.
    if [ "$ROUND" -ge "$MAX_ROUNDS" ]; then
        log "STOPPED: round counter reached the max_rounds safety cap (${MAX_ROUNDS}) without converging."
        log "That is not a normal finish. Check why rounds are still significant at this depth before raising the cap with the third argument."
        exit 1
    fi

    log "---------- round ${ROUND} ----------"

    if [ -n "$QUEUE_OMNIBUS_EARLY" ] && [ "$ROUND" -lt "$QUEUE_SWITCH_ROUND" ]; then
        queue_round=$QUEUE_OMNIBUS_EARLY
    else
        queue_round=$QUEUE_OMNIBUS
    fi

    ## ---- 1.1 the conditioning set for this round ---------------------------
    # Rebuilt from the per-round top_aa files every time rather than appended to,
    # so it cannot drift out of step with the round counter and a resumed run
    # needs nothing reset. Round 0's list is empty and the round is
    # unconditional, exactly as in the --covars run.
    cond_list=${cond}/${ph}_${anc_sample}_round${ROUND}.condition
    tmp_list=${stepdir}/round${ROUND}.condition.tmp
    : > "$tmp_list"

    r=0
    while [ "$r" -lt "$ROUND" ]; do
        aa_id_of_round "$r" >> "$tmp_list"
        r=$((r+1))
    done

    n_dup=$(sort "$tmp_list" | uniq -d | wc -l)
    [ "$n_dup" -eq 0 ] || die "the conditioning set for round ${ROUND} repeats a position; a selected position should never be selected again: $(sort "$tmp_list" | uniq -d | tr '\n' ' ')"

    # Only replace the file when the content actually changed, so its mtime keeps
    # meaning "when this conditioning set was last different" - which is what the
    # omnibus reuse check below compares against.
    if [ -e "$cond_list" ] && cmp -s "$tmp_list" "$cond_list"; then
        rm -f "$tmp_list"
    else
        mv "$tmp_list" "$cond_list" || die "cannot write $cond_list"
    fi

    # The wrapper does NOT read a file, whatever its --help says ("File name for
    # conditioning" is copied from the plink-based subcommands). HLAassoc.py
    # pastes the value straight into the Rscript command line:
    #
    #     optional = optional + " --condition {}".format(_condition)
    #
    # and the R parser declares nargs="+". So --condition has to be given ONE
    # argument containing the AA_IDs separated by spaces, and the shell that runs
    # the R command splits them back into the vector R expects. Handing it the
    # path of the .condition file instead would reach R as a single string,
    # match no AA_ID, and run the round unconditionally - which is what the
    # N_HAPLO_ADD check below is there to catch.
    COND_ARG=""
    if [ -s "$cond_list" ]; then
        COND_IDS=$(tr '\n' ' ' < "$cond_list" | sed 's/ *$//')
        COND_ARG="--condition \"${COND_IDS}\""
        log "1.1 conditioning on $(wc -l < "$cond_list") position(s): ${COND_IDS}"
    else
        log "1.1 round 0 is unconditional (no --condition)"
    fi

    ## ---- 1.2 omnibus test for the current round ----------------------------
    out_prefix=${cond}/${ph}_${anc_sample}_omnibus_all_round${ROUND}

    # An existing output is only reusable if it was produced from the inputs this
    # round is actually using. Under --condition the covariate file never changes,
    # so the thing that has to be newer is the conditioning set - and the fixed
    # covariate file too, in case it is ever rewritten upstream.
    if [ -s "${out_prefix}.txt" ] && [ "${out_prefix}.txt" -nt "$cond_list" ] && [ "${out_prefix}.txt" -nt "$covars" ]; then
        log "1.2 omnibus output already present and newer than ${cond_list}, reusing ${out_prefix}.txt"
    else
        if [ -s "${out_prefix}.txt" ]; then
            log "1.2 ${out_prefix}.txt predates ${cond_list} or ${covars}, recomputing"
        fi

        run_step "hla_omnibus_cond_${ph}_${anc_sample}_round${ROUND}" \
            "$MEM_OMNIBUS" \
            "${logdir}/hla_plink_omnibus_all_cond_${ph}_${anc_sample}_round${ROUND}" \
            "module load ${MOD_SINGULARITY} && \
             singularity exec --pwd /opt/HLA-TAPAS -B /lustre ${SIF} \
             python3.7 -m HLAassoc OMNIBUS_LOGISTIC \
             --vcf ${vcf} \
             --bim ${bim} \
             --fam ${fam} \
             --covars ${covars} \
             --pheno ${pheno} \
             --out ${out_prefix} \
             --maf-threshold ${MAF_THRESHOLD} ${COND_ARG}" \
            "$queue_round"

        # The wrapper does not fail loudly. HLAassoc.py catches
        # subprocess.CalledProcessError from the Rscript call, prints "Omnibus
        # Test failed", and returns - so the step exits 0 whatever R did, and R's
        # own output is in ${out_prefix}.OMlog rather than in the step log.
        # Existence is therefore not enough: a .txt left by an earlier attempt at
        # this same round would pass -s while this attempt produced nothing. It
        # has to be newer than the conditioning set written at the top of the
        # round, which only a run that actually rewrote it can be.
        [ -s "${out_prefix}.txt" ] || die "1.2 produced no ${out_prefix}.txt; see ${out_prefix}.OMlog"
        [ "${out_prefix}.txt" -nt "$cond_list" ] \
            || die "1.2 did not rewrite ${out_prefix}.txt (it predates ${cond_list}); the omnibus failed without a non-zero exit, see ${out_prefix}.OMlog"
    fi

    # The conditioning either arrived or it did not, and N_HAPLO_ADD is where it
    # shows: with covars_aa in play the tested position's haplotypes are counted
    # on top of the conditioned ones, so N_HAPLO_ADD < N_HAPLO on essentially
    # every row. If they are still equal at round >= 1 the --condition argument
    # did not reach the R script - silently, since an unrecognised option would
    # more likely have been an error - and every round after this one would be
    # unconditional. Stop rather than produce a plausible-looking wrong answer.
    if [ "$ROUND" -gt 0 ]; then
        n_cond_rows=$(awk -F'\t' 'NR>1 && $10 != "NA" && $11 != "NA" && $11+0 < $10+0' "${out_prefix}.txt" | wc -l)
        [ "$n_cond_rows" -gt 0 ] || die "1.2 round ${ROUND} conditioned on $(wc -l < "$cond_list") position(s) but no row of ${out_prefix}.txt has N_HAPLO_ADD < N_HAPLO; --condition did not reach the omnibus (see 1.0 of the .md)"
        log "1.2 conditioning confirmed: ${n_cond_rows} position(s) report N_HAPLO_ADD < N_HAPLO"
    fi

    ## ---- 1.3 top amino acid position for the current round -----------------
    # omnibus .txt columns: 1 AA_ID 2 GENE 3 AA_POS 4 POS 5 DOF 6 Deviance
    #                       7 PVALUE 8 AA 9 N_AA 10 N_HAPLO 11 N_HAPLO_ADD
    #                       12 PctExp 13 SS
    # rows with PVALUE=NA were not testable and must never be selected
    #
    # Neither may a row whose fit did not converge. Separation blows the deviance
    # up past anything the null model contains and the reported PVALUE collapses
    # to 0, so such a row would otherwise win the round on an artefact and
    # contaminate every later round's conditioning set. Those rows are skipped
    # and the round takes the next best position that did converge.
    top=${cond}/${ph}_${anc_sample}_top_aa_round${ROUND}.txt
    haplo=${out_prefix}.haplo.txt

    ## ---- QC 1: report and skip numerically impossible omnibus fits ---------
    # A nested comparison cannot reduce deviance by more than the null deviance.
    nonconv='NR>1 && $7 != "NA" && ($7+0 == 0 || ($6 != "NA" && $6+0 > nd))'

    n_bad=$(awk -F'\t' -v nd="$NULL_DEV" "$nonconv" "${out_prefix}.txt" | wc -l)

    if [ "$n_bad" -gt 0 ]; then
        log "QC: ${n_bad} position(s) in round ${ROUND} did not converge (PVALUE=0, or Deviance > null deviance ${NULL_DEV}); skipping them:"
        awk -F'\t' -v nd="$NULL_DEV" \
            "$nonconv"' {print "        " $2, $3, "DOF="$5, "Deviance="$6, "P="$7}' \
            "${out_prefix}.txt"
    fi

    ## ---- QC 2: report and skip positions whose per-haplotype fit separated -
    # QC 1 only catches a fit that blew up far enough to exceed the null
    # deviance or to underflow its own PVALUE to 0. It does not catch the
    # commoner failure at depth: once enough correlated positions have
    # accumulated in the conditioning set, a new position adds haplotypes that
    # are nearly determined by the conditioned ones, the fit separates, and the
    # coefficients diverge - while the omnibus deviance stays modest and the
    # position is reported as hugely significant. Only the per-haplotype
    # statistics in the .haplo.txt show it.
    #
    # .haplo.txt columns: 1 AA_ID 2 GENE 3 AA_POS 4 POS 5 HAPLO 6 FREQ
    #                     7 BETA 8 SE 9 PVALUE
    # HAPLO here is a multi-position haplotype, so a flagged row names a
    # combination rather than a residue; the gate itself is unchanged.
    sep_ids=${stepdir}/round${ROUND}.separated_aa_ids
    : > "$sep_ids"

    if [ -s "$haplo" ]; then
        awk -F'\t' -v bmax="$BETA_MAX" -v smax="$SE_MAX" \
            'NR>1 && $7 != "NA" && $8 != "NA" {
                 b = $7 + 0; s = $8 + 0
                 if (b > bmax || b < -bmax || s > smax || $9 + 0 == 0) print $1
             }' "$haplo" \
            | sort -u > "$sep_ids"
    else
        log "QC: no ${haplo}; the per-haplotype separation gate cannot run for round ${ROUND}"
    fi

    n_sep=$(wc -l < "$sep_ids")

    if [ "$n_sep" -gt 0 ]; then
        log "QC: ${n_sep} position(s) in round ${ROUND} separated (|BETA| > ${BETA_MAX}, SE > ${SE_MAX}, or a haplotype p-value of 0); skipping them (first 20 haplotypes shown):"
        awk -F'\t' 'FILENAME == ARGV[1] { sep[$1] = 1; next }
                    FNR > 1 && ($1 in sep) && $7 != "NA" {
                        printf "        %s %s %s  BETA=%s  SE=%s  P=%s\n", $2, $3, $5, $7, $8, $9 }' \
            "$sep_ids" "$haplo" | head -20
    fi

    # ARGV[1]/FILENAME rather than NR==FNR: sep_ids is empty whenever nothing
    # separated, and NR==FNR would then match every line of the omnibus file
    awk -F'\t' -v nd="$NULL_DEV" \
        'FILENAME == ARGV[1] { sep[$1] = 1; next }
         FNR > 1 && $7 != "NA" && $7+0 != 0 && !($6 != "NA" && $6+0 > nd) && !($1 in sep)' \
        "$sep_ids" "${out_prefix}.txt" \
        | sort -t$'\t' -k7,7g \
        | head -n1 \
        | awk -F'\t' 'BEGIN{OFS="\t"}{print $2,$3,$8,$7,$5,$6,$12,$1}' \
        > "$top"

    [ -s "$top" ] || die "1.3 found no testable, converged position in ${out_prefix}.txt"

    # top_aa file: 1 GENE 2 AA_POS 3 AA 4 PVALUE 5 DOF 6 Deviance 7 PctExp
    #              8 AA_ID.
    # Fields 1-7 are exactly the --covars driver's, so anything that reads this
    # file by position still works. AA_ID is appended as field 8 because this
    # driver needs it: it is the token passed to --condition, and deriving it
    # from field 3 every round would be guesswork the omnibus already did.
    GENE=$(cut -f1 "$top")
    AA_POS=$(cut -f2 "$top")
    PVAL=$(cut -f4 "$top")
    DOF=$(cut -f5 "$top")
    DEV=$(cut -f6 "$top")
    PCTEXP=$(cut -f7 "$top")
    AA_ID=$(cut -f8 "$top")

    # PctExp is the Nagelkerke pseudo-R2 of this position's haplotypes over the
    # round's base model. Under --condition that base model is
    # pheno ~ conditioned-haplotype + covars, so it is still an increment on top
    # of rounds 0..R-1 and still not comparable across rounds - only the thing it
    # is an increment over has changed shape. It is recorded, never selected on;
    # 1.4 tests PVAL alone.
    log "1.3 top converged hit: ${GENE} ${AA_POS} (${AA_ID})  DOF=${DOF}  Deviance=${DEV}  P=${PVAL}  PctExp=${PCTEXP:-NA}"

    ## ---- 1.4 convergence check ---------------------------------------------
    if awk -v p="$PVAL" -v t="$PVAL_THRESH" 'BEGIN{exit !(p<t)}'; then
        log "1.4 P=${PVAL} < ${PVAL_THRESH} -> continue to round $((ROUND+1))"
    else
        log "1.4 CONVERGED at round ${ROUND}: top remaining AA P=${PVAL} >= ${PVAL_THRESH}"
        log "=== ${ph}_${anc_sample} done, ${ROUND} independent signal(s) selected (rounds 0-$((ROUND-1))) ==="
        exit 0
    fi

    ## ---- 1.5 record the round's markers, then advance the counter ----------
    # Only the marker list is written. The --covars driver also pulled these
    # markers out of the VCF and exported their dosages, because that is what it
    # conditioned on; here the conditioning is the AA_ID in field 8 of the
    # top_aa file, and the dosages are never needed. The .id.list is kept because
    # it is what names the residues of the selected position for anything read
    # downstream.
    id_list=${cond}/hla_AA_${ph}_${anc_sample}_round${ROUND}.id.list

    cut -f3 "$top" | tr ',' '\n' > "$id_list"
    log "1.5 $(wc -l < "$id_list") marker(s) at ${GENE} ${AA_POS}, conditioning on ${AA_ID} from round $((ROUND+1))"

    NEXT_ROUND=$((ROUND+1))
    echo "$NEXT_ROUND" > "$round_file"
    log "1.5 round counter advanced to ${NEXT_ROUND}"

done
