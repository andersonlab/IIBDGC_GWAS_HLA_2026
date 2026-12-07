#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_selected_aa_summary_table_condition.sh - step 2.1 of
# scripts/hla_fine_mapping_v2_condition.md.
#
# The --condition counterpart of hla_selected_aa_summary_table.sh. Same job -
# build ${ph}_${anc_sample}_selected_aa_all_rounds.txt from the stepwise rounds -
# but against the outputs of the run that conditions through OMNIBUS_LOGISTIC's
# --condition rather than through the covariate file, which changes the shape of
# the input enough that the --covars script cannot read it at all.
#
# WHY THIS IS A SEPARATE SCRIPT
#
# hla_selected_aa_summary_table.sh keys the round's statistics on column 5 of
# the .haplo.txt - the HAPLO column - and looks them up by marker ID:
#
#     FILENAME == ARGV[2] && FNR > 1 { beta[$5] = $7; ... }
#     ...                            { inhaplo[nm] = ($1 in beta) ? "yes" : "no" }
#
# That works under --covars only because HAPLO *is* a single marker ID there.
# Under --condition, get_haplo() builds the joint haplotype across the
# conditioned positions and the tested one, so HAPLO is a comma-separated list
# of marker IDs:
#
#   round 0  AA_DRB1_70_32551952_exon2_D
#   round 1  AA_DQB1_37_32632741_exon2_Y,AA_DRB1_70_32551952_exon2_D
#   round 2  AA_DRB1_85_32551907_exon2_V,AA_DRB1_70_32551952_exon2_D,AA_DQB1_37_32632741_exon2_Y
#
# No lookup by marker ID ever hits from round 1 on, so the --covars script
# pointed at these outputs would return every selected marker with
# HAPLO_ROW=no and REASON=reference - a table that looks complete and describes
# nothing. It fails silently, which is why this is a fork rather than a flag.
#
# WHAT CHANGES IN THE TABLE
#
# 1. One row per (marker x background), not one row per marker. A residue at
#    the tested position appears in as many .haplo.txt rows as there are
#    conditioned backgrounds it occurs on, each with its own FREQ/BETA/SE/
#    PVALUE. There is no single effect for a residue any more, so the table is
#    keyed ROUND x MARKER x HAPLO and HAPLO is carried verbatim as a column.
#    BACKGROUND is HAPLO minus the tested marker - the column to group on to
#    read one residue across backgrounds.
#
# 2. The tested marker is found by matching, not by position. The conditioned
#    block is in aa_phased's own row order, which is neither round order nor
#    genomic order (round 3 lists DRB1 70, DRB1 85, DQB1 37 for rounds 0, 1, 2;
#    round 0's own output lists DRB1 70 at 32551952 before DRB1 67 at
#    32551961). The tested field is the one whose prefix is the row's AA_ID.
#    It has always been first so far; that is asserted, not assumed.
#
# 3. .id.list is filtered to the round's own position. The driver writes it as
#    `cut -f3 top_aa | tr ',' '\n'`, and field 3 is the omnibus AA column, which
#    under conditioning lists every marker at every conditioned position - 13
#    markers at round 2 for a 5-marker position. Taking it at face value would
#    re-report the conditioned positions' markers at every later round. Only
#    markers prefixed by the round's AA_ID (top_aa field 8) are this round's.
#
# 4. .haplo.txt is filtered to the round's own position. It holds rows for every
#    position tested in the round (~300 of them); the --covars script never had
#    to filter because its marker-ID join did it implicitly.
#
# 5. BASELINE/BASELINE_FREQ are honest about what they can know. Exactly one
#    joint haplotype is still dropped per position, but it is a haplotype across
#    all conditioned positions, it has no row by construction, and AF_VCF - a
#    single-marker frequency - says nothing about joint frequencies. So the v2
#    derivation 1 - sum(AF_VCF) is invalid from round 1 on. What is computable is
#    1 - sum(FREQ) over the position's rows, which is the dropped baseline plus
#    every MAF-filtered joint haplotype: an UPPER BOUND on the baseline's
#    frequency, reported as such with BASELINE=joint_dropped. Recovering the
#    identity needs the phased-VCF rebuild of 2.6-2.8 of hla_fine_mapping_v2.md,
#    re-derived for multi-position haplotypes, which is not carried over.
#
#    Round 0 is the exception and is treated exactly as v2 treats it: it is
#    unconditional, its HAPLO is a single marker, so the AF_VCF derivation
#    applies and BASELINE is a residue or `none`. That keeps round 0 of the two
#    tables directly comparable, which is the free cross-check 1.2 of the .md
#    already relies on.
#
# 6. REASON never says `reference` from round 1 on. v2 infers "this marker was
#    the dropped baseline" from "no haplo row and AF above the threshold". Under
#    conditioning a marker can be absent from every row because the joint
#    haplotypes carrying it were MAF-filtered, or because the single joint
#    haplotype carrying it is the dropped one, and the marker's own AF cannot
#    tell those apart. Such markers get REASON=no_haplotype.
#
# COLUMN LAYOUT
#
# Columns 1-24 are v2's, in v2's order, so every positional read of the v2 table
# still works - hla_reconcile_aa_tables.sh, the inspection blocks in 2.3, the
# legend. The six new columns are appended as 25-30 rather than inserted, for
# the same reason OMNIBUS_PCTEXP was appended as 24 in the v2 script.
#
#    1 PHENO           11 BETA             21 TIER
#    2 ANC             12 OR               22 BASELINE
#    3 ROUND           13 SE               23 BASELINE_FREQ
#    4 GENE            14 PVALUE           24 OMNIBUS_PCTEXP
#    5 AA_POS          15 OMNIBUS_PVALUE   25 HAPLO
#    6 POS             16 AF_VCF           26 N_POS
#    7 EXON            17 AR2_VCF          27 BACKGROUND
#    8 RESIDUE         18 HAPLO_ROW        28 N_COND
#    9 MARKER          19 REASON           29 N_HAPLO
#   10 FREQ            20 SELECTED         30 N_HAPLO_ADD
#
# One ph/anc_sample per job. Nothing here is heavy - a few bcftools passes over
# the marker subset of the phased VCF and some awk joins over small files - but
# it reads the whole phased VCF to pull the marker records, so it belongs on a
# farm node rather than a login shell.
#
# Usage:
#
#   path_gwas=/path/to/ibdgwas/IIBDGC/
#   MEM=1000
#   bsub -J"hla_aa_summary_cond_cd_eur" -q normal \
#        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
#        -o ${path_gwas}HLA/result/log/hla_aa_summary_cond_cd_eur.stdout \
#        -e ${path_gwas}HLA/result/log/hla_aa_summary_cond_cd_eur.stderr \
#        bash -l /path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts/hla_selected_aa_summary_table_condition.sh cd eur
#
# Arguments: <ph> <anc_sample> [maf_threshold] [round_dir]
#
# maf_threshold must match the --maf-threshold passed to OMNIBUS_LOGISTIC in
# 1.1, and both are 0.005. Unlike in v2 it no longer decides whether a marker
# was the baseline (see 6 above); it only separates `below_maf` from
# `no_haplotype`, so that a marker missing from every haplotype despite a
# frequency above the threshold is reported rather than explained away.
#
# round_dir is where the rounds' id.list/top_aa/haplo files are, absolute or
# relative to the fine_mapping directory. It defaults to the condition
# subdirectory, which is where the driver writes - NOT to the fine_mapping
# directory, which is the --covars run and must not be read by this script.
#
# The table is written into round_dir beside the rounds it describes, so the two
# runs' tables sit next to their own rounds and can be compared round by round.
#
# The phased VCF is always the current one in data/: AF_VCF and AR2_VCF are
# properties of the markers and the sample set, not of a round, and the sample
# set is the one section 0 built and is shared by both runs.
#
# KEEP_WORK=1 in the environment leaves the join's intermediates in round_dir
# rather than removing them on exit.
#
# Exits 0 only if the table was written. Any missing input, an absent INFO/AR2
# tag or an inconsistent marker coding is an error, not a skip, so the LSF exit
# status means what it says.

set -u
set -o pipefail

ph=${1:?usage: hla_selected_aa_summary_table_condition.sh <ph> <anc_sample> [maf_threshold] [round_dir]}
anc_sample=${2:?usage: hla_selected_aa_summary_table_condition.sh <ph> <anc_sample> [maf_threshold] [round_dir]}
MAF_THRESHOLD=${3:-0.005}
ROUND_DIR_ARG=${4:-}

KEEP_WORK=${KEEP_WORK:-0}

################################################################################
# Configuration - keep in step with scripts/hla_fine_mapping_v2_condition.md
################################################################################

path_gwas=/path/to/ibdgwas/IIBDGC/
fm=${path_gwas}HLA/result/fine_mapping

MOD_POSTPROC=your_postprocess_module   # or run inside iibdgc_postprocess_10_singularity.sif

# The bar SELECTED is written against, and the numerator of the sequential
# threshold TIER uses (PVAL_THRESH / n_rounds). It matches the search's own
# stopping rule - the fourth argument the driver is given in 1.1 of the .md - so
# that the table reports against the same threshold the rounds were selected
# under. Both are 1e-5, which is looser than genome-wide significance: every row
# of this table is exploratory, and 5e-8 is no longer marked anywhere in it.
# Changing this without changing the driver's threshold too gives a table whose
# SELECTED column disagrees with the search that produced the rounds.
PVAL_THRESH=1e-5

# where the rounds are. absolute as given, otherwise under fm. the default is
# the condition subdirectory: this script must never be pointed at the --covars
# run in fm itself, whose .haplo.txt is single-residue and belongs to the other
# script
case ${ROUND_DIR_ARG} in
    '')  round_dir=${fm}/condition ;;
    /*)  round_dir=$ROUND_DIR_ARG ;;
    *)   round_dir=${fm}/${ROUND_DIR_ARG} ;;
esac

vcf=${fm}/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz

round_file=${round_dir}/${ph}_${anc_sample}_round.txt
work=${round_dir}/${ph}_${anc_sample}_selected_aa
out=${round_dir}/${ph}_${anc_sample}_selected_aa_all_rounds.txt

################################################################################
# Helpers
################################################################################

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

die() { log "ERROR: $*"; exit 1; }

cleanup() {
    if [ "$KEEP_WORK" = 1 ]; then
        log "KEEP_WORK=1, leaving ${work}.{id.list,id_round.txt,vcf_info.txt,hdr}"
        rm -f "${work}.round_own"
        return
    fi
    rm -f "${work}.id.list" "${work}.id_round.txt" "${work}.vcf_info.txt" "${work}.hdr" "${work}.round_own"
}

trap cleanup EXIT

################################################################################
# Preflight
################################################################################

[ -s "$vcf" ] || die "missing or empty input: $vcf"
[ -d "$round_dir" ] || die "no such round directory: $round_dir"

# `bsub ... bash -l` sources the profile but loads no softpack module, so the
# module has to come from here rather than from the submitting shell. Skipped
# when bcftools is already on PATH, so an interactive run in a shell that has
# the module loaded is unaffected.
if ! command -v bcftools >/dev/null; then
    log "bcftools not on PATH, loading ${MOD_POSTPROC}"
    module load "$MOD_POSTPROC" \
        || die "bcftools is not on PATH and 'module load ${MOD_POSTPROC}' failed - submit with bash -l so the module command exists"
fi

command -v bcftools >/dev/null || die "bcftools still not on PATH after loading ${MOD_POSTPROC}"

# 1.4 exits at convergence before 1.5 writes an id.list, so the last round has a
# top_aa file and no id.list - the top_aa files are the ones that count them.
if [ -s "$round_file" ]; then
    LAST_ROUND=$(cat "$round_file")
    case $LAST_ROUND in
        ''|*[!0-9]*) die "$round_file does not hold a round number: '${LAST_ROUND}'" ;;
    esac
else
    LAST_ROUND=-1
    for f in "${round_dir}/${ph}_${anc_sample}_top_aa_round"*.txt; do
        [ -e "$f" ] || continue
        n=${f##*_top_aa_round}
        n=${n%.txt}
        case $n in ''|*[!0-9]*) continue ;; esac
        [ "$n" -gt "$LAST_ROUND" ] && LAST_ROUND=$n
    done
    [ "$LAST_ROUND" -ge 0 ] \
        || die "no ${ph}_${anc_sample}_round.txt and no ${ph}_${anc_sample}_top_aa_round*.txt in ${round_dir}; nothing to summarise"
    log "no round file in ${round_dir}, last round taken from the top_aa files present: ${LAST_ROUND}"
fi

N_ROUNDS=$((LAST_ROUND + 1))
SEQ_THRESH=$(awk -v t="$PVAL_THRESH" -v n="$N_ROUNDS" 'BEGIN{printf "%.3g", t/n}')

log "${ph}_${anc_sample}: rounds 0-${LAST_ROUND} from ${round_dir}, maf threshold ${MAF_THRESHOLD}, sequential threshold ${PVAL_THRESH}/${N_ROUNDS} = ${SEQ_THRESH}"
log "    conditioning through --condition; HAPLO is a multi-position haplotype from round 1 on"

################################################################################
# 1. This round's own markers across rounds, tagged with their round
################################################################################
#
# The round's AA_ID comes from field 8 of the top_aa file and is what separates
# the round's own position from the conditioned ones inside .id.list. Without
# that filter the conditioned positions' markers would be attributed to every
# round that conditioned on them (see 3 in the header).

: > "${work}.id_round.txt" || die "cannot write ${work}.id_round.txt"

for ROUND in $(seq 0 "$LAST_ROUND"); do

    id_list=${round_dir}/hla_AA_${ph}_${anc_sample}_round${ROUND}.id.list
    top=${round_dir}/${ph}_${anc_sample}_top_aa_round${ROUND}.txt

    [ -s "$id_list" ] || { log "NOTE: round ${ROUND}: no id.list (round not taken forward), skipped"; continue; }
    [ -s "$top" ] || die "round ${ROUND}: an id.list but no top_aa file (${top}); the round's AA_ID is unknown so its own markers cannot be told from the conditioned ones"

    AA_ID=$(cut -f8 "$top")
    case $AA_ID in
        AA_*) ;;
        *) die "round ${ROUND}: field 8 of ${top} is not an AA_ID: '${AA_ID}'" ;;
    esac

    # markers at the round's own position, and how many belonged to the
    # conditioned positions instead. `index($1, a) == 1` is a prefix match on
    # "<AA_ID>_", which is unambiguous because the AA_ID ends in the base
    # position: "AA_DRB1_11_32552129_" cannot prefix a DRB1 1 marker
    awk -v OFS='\t' -v r="$ROUND" -v a="${AA_ID}_" \
        'NF && index($1, a) == 1 { print $1, r }' "$id_list" > "${work}.round_own" \
        || die "round ${ROUND}: could not read $id_list"

    n_own=$(wc -l < "${work}.round_own")
    n_all=$(awk 'NF' "$id_list" | wc -l)

    cat "${work}.round_own" >> "${work}.id_round.txt" \
        || die "round ${ROUND}: cannot append to ${work}.id_round.txt"

    [ "$n_own" -gt 0 ] \
        || die "round ${ROUND}: none of the ${n_all} markers in $(basename "$id_list") is at ${AA_ID}; the id.list and the top_aa file disagree"

    if [ "$n_own" -lt "$n_all" ]; then
        log "    round ${ROUND}: ${n_own} marker(s) at ${AA_ID}; $((n_all - n_own)) belong to the conditioned positions and are left to their own rounds"
    else
        log "    round ${ROUND}: ${n_own} marker(s) at ${AA_ID} (unconditional round)"
    fi
done

rm -f "${work}.round_own"

[ -s "${work}.id_round.txt" ] || die "no id.list had any markers at its own position over rounds 0-${LAST_ROUND}; nothing to summarise"

cut -f1 "${work}.id_round.txt" | sort -u > "${work}.id.list"

################################################################################
# 2. Frequency and imputation info from the phased VCF
################################################################################
#
# Identical to the --covars script: AF is recomputed over the samples retained
# in this VCF, AR2 (Beagle allelic R-squared) is taken as-is from INFO. Both are
# properties of the marker and the sample set, so they are the same numbers the
# other run's table carries - which is what makes the two tables comparable at
# all.
#
# The header is written out rather than piped into grep: under `set -o pipefail`
# a `grep -q` that stops reading early gives bcftools a SIGPIPE and the pipeline
# reports 141, which would look like a missing tag.
bcftools view -h "$vcf" > "${work}.hdr" 2>/dev/null || die "cannot read the header of $vcf"

grep -q '^##INFO=<ID=AR2,' "${work}.hdr" || die "no INFO/AR2 in $vcf (see 0.4 of the .md)"

bcftools view -i "ID=@${work}.id.list" "$vcf" -Ou \
    | bcftools +fill-tags -Ou -- -t AF \
    | bcftools query -f '%ID\t%INFO/AF\t%INFO/AR2\t%REF\t%ALT\n' > "${work}.vcf_info.txt" \
    || die "bcftools could not extract the marker records from $vcf"

[ -s "${work}.vcf_info.txt" ] || die "none of the selected markers are in $vcf"

N_WANTED=$(wc -l < "${work}.id.list")
N_GOT=$(wc -l < "${work}.vcf_info.txt")
[ "$N_WANTED" = "$N_GOT" ] \
    || log "WARNING: ${N_WANTED} distinct selected markers but ${N_GOT} records in the VCF; the missing ones get AF_VCF/AR2_VCF=NA and REASON=not_in_vcf"

# Do NOT check the present/absent polarity by the allele letters. HLA-TAPAS
# works internally in an absent/present coding it writes as A/P, but this VCF
# spells the same markers REF=A / ALT=T - the AA_ markers went through a
# nucleotide-only conversion, so "present" is a T here. What matters is that the
# coding is identical at every marker, which is what is checked here. In v2 the
# AF sum to 1 at each position was the second half of that check; here it only
# applies at round 0, since from round 1 on the haplotypes are joint and their
# frequencies are not a function of the single-marker AF at all.
awk -F'\t' -v tag="${ph}_${anc_sample}" '
    NR == 1 { ref = $4; alt = $5 }
    $4 != ref || $5 != alt { print; n++ }
    END { printf "    %s: one-hot AA markers coded REF=%s (absent) / ALT=%s (present)\n", tag, ref, alt
          exit (n > 0) }' "${work}.vcf_info.txt" \
    || die "the marker(s) above use a different REF/ALT coding from the rest of the position, so their AF are not on one scale"

################################################################################
# 3. Join: markers x background -> haplo stats + VCF info
################################################################################

printf "PHENO\tANC\tROUND\tGENE\tAA_POS\tPOS\tEXON\tRESIDUE\tMARKER\tFREQ\tBETA\tOR\tSE\tPVALUE\tOMNIBUS_PVALUE\tAF_VCF\tAR2_VCF\tHAPLO_ROW\tREASON\tSELECTED\tTIER\tBASELINE\tBASELINE_FREQ\tOMNIBUS_PCTEXP\tHAPLO\tN_POS\tBACKGROUND\tN_COND\tN_HAPLO\tN_HAPLO_ADD\n" > "$out" \
    || die "cannot write $out"

for ROUND in $(seq 0 "$LAST_ROUND"); do

    top=${round_dir}/${ph}_${anc_sample}_top_aa_round${ROUND}.txt
    haplo=${round_dir}/${ph}_${anc_sample}_omnibus_all_round${ROUND}.haplo.txt
    omnibus=${round_dir}/${ph}_${anc_sample}_omnibus_all_round${ROUND}.txt
    cond_list=${round_dir}/${ph}_${anc_sample}_round${ROUND}.condition

    [ -s "$haplo" ] && [ -s "$top" ] || { log "NOTE: round ${ROUND}: no top_aa/haplo output, skipped"; continue; }

    OMNIBUS_P=$(cut -f4 "$top")
    AA_ID=$(cut -f8 "$top")

    # the conditioning set is the record of what this round conditioned on. it
    # is empty at round 0 and absent only if the round predates the driver
    # writing it
    if [ -s "$cond_list" ]; then
        N_COND=$(awk 'NF' "$cond_list" | wc -l)
    else
        N_COND=0
    fi

    # PctExp, N_HAPLO and N_HAPLO_ADD come from the omnibus output rather than
    # from the top_aa file, which carries only PctExp. The round's position is
    # GENE/AA_POS, unique within the omnibus output; PVALUE comes back with them
    # as a check that the row matched is the row 1.3 chose - both are verbatim
    # copies of the same field, so they compare as strings.
    #
    # Column 12 is PctExp in both layouts: round 0's omnibus .txt has a
    # trailing SS column and the conditioned rounds' do not, but the difference
    # is after 12, so reading by position is safe.
    OMNIBUS_PCTEXP=NA
    N_HAPLO=NA
    N_HAPLO_ADD=NA
    if [ -s "$omnibus" ]; then
        _row=$(awk -F'\t' -v g="$(cut -f1 "$top")" -v a="$(cut -f2 "$top")" \
                   'NR>1 && $2 == g && $3 == a { print $12 "\t" $7 "\t" $10 "\t" $11; exit }' "$omnibus")
        _pctexp=$(printf '%s' "$_row" | cut -f1)
        _matched_p=$(printf '%s' "$_row" | cut -f2)

        if [ -z "$_pctexp" ]; then
            log "WARNING: round ${ROUND}: $(cut -f1 "$top") $(cut -f2 "$top") has no row in $(basename "$omnibus"); OMNIBUS_PCTEXP/N_HAPLO/N_HAPLO_ADD=NA" >&2
        elif [ "$_matched_p" != "$OMNIBUS_P" ]; then
            log "WARNING: round ${ROUND}: matched $(cut -f1 "$top") $(cut -f2 "$top") in $(basename "$omnibus") but its PVALUE ${_matched_p} is not the top_aa PVALUE ${OMNIBUS_P}; OMNIBUS_PCTEXP/N_HAPLO/N_HAPLO_ADD=NA" >&2
        else
            OMNIBUS_PCTEXP=$_pctexp
            N_HAPLO=$(printf '%s' "$_row" | cut -f3)
            N_HAPLO_ADD=$(printf '%s' "$_row" | cut -f4)
        fi
    fi

    if [ "$OMNIBUS_PCTEXP" = "NA" ]; then
        _f7=$(cut -f7 "$top")
        OMNIBUS_PCTEXP=${_f7:-NA}
    fi

    # the conditioning either reached the omnibus or it did not, and N_HAPLO_ADD
    # is the evidence either way (1.0 of the .md). it can be negative - the
    # conditioned background alone often has more distinct haplotypes than the
    # joint model retains after the MAF filter - so the test is the driver's,
    # N_HAPLO_ADD < N_HAPLO, not a sign test
    if [ "$N_COND" -gt 0 ] && [ "$N_HAPLO" != "NA" ] && [ "$N_HAPLO_ADD" != "NA" ]; then
        awk -v h="$N_HAPLO" -v a="$N_HAPLO_ADD" 'BEGIN{exit !(a+0 < h+0)}' \
            || log "WARNING: round ${ROUND}: conditioned on ${N_COND} position(s) but N_HAPLO_ADD=${N_HAPLO_ADD} is not below N_HAPLO=${N_HAPLO}; --condition may not have reached the omnibus (see 1.0 of the .md)" >&2
    fi

    # the last round is the one that stopped the search: its position is only an
    # independent signal if it cleared the threshold in 1.4
    if awk -v p="$OMNIBUS_P" -v t="$PVAL_THRESH" 'BEGIN{exit !(p<t)}'; then
        SELECTED=yes
    else
        SELECTED=no
    fi

    awk -F'\t' -v OFS='\t' \
        -v r="$ROUND" -v ph="$ph" -v anc="$anc_sample" \
        -v op="$OMNIBUS_P" -v sel="$SELECTED" -v maft="$MAF_THRESHOLD" \
        -v seqt="$SEQ_THRESH" -v pctexp="$OMNIBUS_PCTEXP" \
        -v aaid="$AA_ID" -v ncond="$N_COND" \
        -v nhaplo="$N_HAPLO" -v nhadd="$N_HAPLO_ADD" '
        # one round, one omnibus p-value, so the tier is fixed here
        BEGIN { tier = (sel == "no") ? "-" \
                     : ((op + 0 <= seqt + 0) ? "robust" : "marginal")
                pfx = aaid "_" }

        # VCF info, keyed by marker ID
        FILENAME == ARGV[1] { af[$1] = $2; r2[$1] = $3; next }

        # this round s haplotypes. only the rows of the round s own position:
        # the file holds every position tested in the round, and the --covars
        # script only got away without this filter because its marker-ID join
        # did it implicitly
        FILENAME == ARGV[2] && FNR > 1 && $1 == aaid {
            nh++
            sumfreq += $6 + 0

            # find the field of the joint haplotype that belongs to the tested
            # position. it has been first in every output so far, but the
            # conditioned block is in aa_phased s row order - neither round nor
            # genomic order - so it is matched, not indexed
            np = split($5, hf, ",")
            ti = 0
            for (i = 1; i <= np; i++) if (index(hf[i], pfx) == 1) { ti = i; break }

            if (ti == 0) {
                printf "   WARNING: round %s: no field of haplotype %s is at %s; row kept with MARKER=NA\n", r, $5, aaid > "/dev/stderr"
                nunparsed++
            } else if (ti != 1) {
                if (!warned_order++)
                    printf "   WARNING: round %s: the tested position is field %d of %s, not the first; parsed by matching so the row is still correct\n", r, ti, $5 > "/dev/stderr"
            }

            # background = the joint haplotype minus the tested field, in the
            # order it appears, which is the key to group one residue on
            bg = ""
            for (i = 1; i <= np; i++) {
                if (i == ti) continue
                bg = (bg == "") ? hf[i] : bg "," hf[i]
            }

            nr_out++
            hrow_marker[nr_out]  = (ti == 0) ? "NA" : hf[ti]
            hrow_haplo[nr_out]   = $5
            hrow_npos[nr_out]    = np
            hrow_bg[nr_out]      = (bg == "") ? "-" : bg
            hrow_gene[nr_out]    = $2
            hrow_aapos[nr_out]   = $3
            hrow_pos[nr_out]     = $4
            hrow_freq[nr_out]    = $6
            hrow_beta[nr_out]    = $7
            hrow_se[nr_out]      = $8
            hrow_p[nr_out]       = $9
            if (ti != 0) seen[hf[ti]]++
            next
        }

        # the round s own markers, from the filtered id.list. buffered rather
        # than printed: BASELINE is a property of the whole position, so it is
        # only known once every marker and every haplotype has been read
        FILENAME == ARGV[3] && $2 == r {
            nm++
            id[nm] = $1
            # AA_<GENE>_<AA_POS>_<POS>_<exon>_<residue>
            n = split($1, part, "_"); res[nm] = part[n]; exon[nm] = part[n-1]
            g[nm]  = part[2]
            ap[nm] = part[3]
            ps[nm] = part[4]
            afv[nm] = ($1 in af) ? af[$1] : "NA"
            if (afv[nm] == "NA") nmiss++; else sumaf += afv[nm]
        }

        END {
            if (nm == 0 && nr_out == 0) exit 0

            gene0  = (nr_out > 0) ? hrow_gene[1]  : g[1]
            aapos0 = (nr_out > 0) ? hrow_aapos[1] : ap[1]

            ############################################################
            # consistency: one joint haplotype is dropped per position, so
            # the rows for this position must number N_HAPLO - 1. under
            # conditioning this replaces v2 s "rows == DOF", which is false
            # here: DOF is the LRT df of adding the position to the joint
            # haplotype, and at round 2 of cd_eur it is 2 against N_HAPLO=9
            ############################################################
            if (nhaplo != "NA" && nh > 0 && nh != nhaplo + 0 - 1)
                printf "   WARNING: round %s %s %s: %d haplotype row(s) but N_HAPLO=%s, so %d expected; the baseline bound below is not trustworthy\n", r, gene0, aapos0, nh, nhaplo, nhaplo + 0 - 1 > "/dev/stderr"

            ############################################################
            # baseline
            ############################################################
            if (ncond + 0 == 0) {
                # round 0 is unconditional and its haplotypes are single
                # residues, so this is exactly the v2 derivation and round 0 of
                # the two tables stays comparable: each chromosome contributes
                # its AF to the residues it carries, the AF at one position sum
                # to 1, and the shortfall is the all-absent haplotype
                d = 1 - sumaf
                if (d < -0.05)
                    printf "   WARNING: round %s %s %s: the %d marker AF sum to %.4f, far above 1 - ALT is not the present allele here, so AF_VCF and BASELINE_FREQ are not what they claim\n", r, gene0, aapos0, nm, sumaf > "/dev/stderr"

                for (i = 1; i <= nm; i++) {
                    if (id[i] in seen)          continue
                    if (afv[i] == "NA")         continue
                    if (afv[i] + 0 < maft + 0)  continue
                    nref++; base = res[i]; basef = afv[i]
                }

                if (nref == 0) {
                    base = "none"
                    if (nmiss > 0) {
                        basef = "NA"
                        printf "   WARNING: round %s %s %s: %d marker(s) absent from the VCF, so the baseline frequency cannot be read off the AF\n", r, gene0, aapos0, nmiss > "/dev/stderr"
                    } else if (d < -0.002) {
                        basef = "NA"
                        printf "   WARNING: round %s %s %s: AF sum to %.4f > 1, so multi-residue haplotypes exist and the baseline frequency cannot be read off the markers\n", r, gene0, aapos0, sumaf > "/dev/stderr"
                    } else {
                        basef = sprintf("%.6g", (d < 0) ? 0 : d)
                        if (d > 0.2)
                            printf "   WARNING: round %s %s %s: AF sum to only %.4f, too far short to be an all-absent haplotype; check the marker set\n", r, gene0, aapos0, sumaf > "/dev/stderr"
                    }
                } else if (nref > 1) {
                    printf "   WARNING: round %s %s %s: %d markers have no haplotype row and an AF above the threshold, so the baseline is ambiguous\n", r, gene0, aapos0, nref > "/dev/stderr"
                }
            }
            else {
                # a joint haplotype across every conditioned position was
                # dropped. it has no row by construction and AF_VCF - a
                # single-marker frequency - cannot reach it, so all that is
                # computable is the frequency the rows leave unaccounted for:
                # the baseline PLUS every MAF-filtered joint haplotype, i.e. an
                # upper bound. reported as such rather than as the baseline
                base = "joint_dropped"
                d = 1 - sumfreq
                if (d < -0.002) {
                    basef = "NA"
                    printf "   WARNING: round %s %s %s: the %d haplotype FREQ sum to %.4f > 1, which joint haplotypes cannot do - they are mutually exclusive per chromosome\n", r, gene0, aapos0, nh, sumfreq > "/dev/stderr"
                } else {
                    basef = sprintf("<=%.6g", (d < 0) ? 0 : d)
                    if (d > 0.5)
                        printf "   NOTE: round %s %s %s: the %d tested haplotype(s) account for only %.4f of chromosomes; the remaining %.4f is the dropped baseline plus the MAF-filtered joint haplotypes\n", r, gene0, aapos0, nh, sumfreq, d > "/dev/stderr"
                }
            }

            ############################################################
            # rows: one per haplotype, then one per marker with no haplotype
            ############################################################
            for (i = 1; i <= nr_out; i++) {
                m = hrow_marker[i]
                if (m == "NA") { rs = "NA"; ex = "NA" }
                else { n = split(m, part, "_"); rs = part[n]; ex = part[n-1] }
                orat = (hrow_beta[i] == "NA") ? "NA" : sprintf("%.6g", exp(hrow_beta[i]))
                print ph, anc, r, hrow_gene[i], hrow_aapos[i], hrow_pos[i], ex, rs, m,
                      hrow_freq[i], hrow_beta[i], orat, hrow_se[i], hrow_p[i],
                      op,
                      (m in af) ? af[m] : "NA",
                      (m in r2) ? r2[m] : "NA",
                      "yes", (m == "NA" ? "haplo_no_tested_field" : "-"), sel, tier,
                      base, basef, pctexp,
                      hrow_haplo[i], hrow_npos[i], hrow_bg[i], ncond, nhaplo, nhadd
            }

            for (i = 1; i <= nm; i++) {
                if (id[i] in seen) continue

                # why this marker is in no haplotype of the round. under
                # conditioning `reference` is not inferable: a marker can be
                # absent because the joint haplotypes carrying it were
                # MAF-filtered or because the one carrying it is the dropped
                # baseline, and the marker s own AF cannot tell those apart
                if (afv[i] == "NA")                     rsn = "not_in_vcf"
                else if (afv[i] + 0 < maft + 0)         rsn = "below_maf"
                else if (ncond + 0 == 0 && res[i] == base) rsn = "reference"
                else                                    rsn = "no_haplotype"

                print ph, anc, r, g[i], ap[i], ps[i], exon[i], res[i], id[i],
                      "NA", "NA", "NA", "NA", "NA",
                      op, afv[i],
                      (id[i] in r2) ? r2[id[i]] : "NA",
                      "no", rsn, sel, tier,
                      base, basef, pctexp,
                      "NA", "NA", "NA", ncond, nhaplo, nhadd
            }
        }' "${work}.vcf_info.txt" "$haplo" "${work}.id_round.txt" >> "$out" \
        || die "round ${ROUND}: the join failed"
done

################################################################################
# Summary
################################################################################

N_ROWS=$(($(wc -l < "$out") - 1))

[ "$N_ROWS" -gt 0 ] || die "wrote no rows to $out - none of rounds 0-${LAST_ROUND} had both a top_aa and a .haplo.txt file"

log "${ph}_${anc_sample}: ${N_ROWS} rows over rounds 0-${LAST_ROUND} -> $out"
log "    one row per (marker x background); ${N_ROUNDS} rounds run, so the sequential-search threshold is ${PVAL_THRESH}/${N_ROUNDS} = ${SEQ_THRESH}"

awk -F'\t' -v OFS='\t' 'NR>1 {
        nrow[$3]++
        if ($18 == "yes") ntest[$3]++
        if (!seen[$3]++) {
            gene[$3] = $4; aapos[$3] = $5; p[$3] = $15; pct[$3] = $24
            tier[$3] = $21; base[$3] = $22; bf[$3] = $23
            nc[$3] = $28; nh[$3] = $29; nha[$3] = $30
            order[++n] = $3
            if ($21 == "robust")   nr++
            if ($21 == "marginal") nm++
        }
        if ($26 != "NA" && $26 + 0 > mx[$3]) mx[$3] = $26 + 0
    }
    END {
        for (i = 1; i <= n; i++) { r = order[i]
            printf "    round %-3s %-6s %-5s P=%-24s PctExp=%-11s %-9s cond=%-2s N_HAPLO=%-4s N_HAPLO_ADD=%-5s %s haplotype(s) of %s position(s), baseline %s (freq %s)\n", \
                   r, gene[r], aapos[r], p[r], pct[r], tier[r], nc[r], nh[r], nha[r], ntest[r]+0, mx[r]+0, base[r], bf[r]
        }
        printf "    -> %d robust, %d marginal over %d round(s)\n", nr+0, nm+0, n
    }' "$out"
