#!/bin/bash
# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
#
# hla_aa_position_inspect.sh - why does an amino acid position's omnibus N_HAPLO not match the
# residues above the MAF threshold? (hla_fine_mapping_README.md, Result 11d: DRB1 65 has 4
# residues at AF >= 0.005 but N_HAPLO 2.) Read-only: prints to stdout, writes nothing.
#
# For each <GENE>_<POS> given, side by side, every input the round-0 omnibus had:
#   A. the omnibus row(s) of that gene and position (any BP), all columns by name
#   B. the reference --bim (1000G.bglv4.bim) entries the omnibus groups markers with
#   C. the phased VCF's records: ID, REF/ALT, AF over this phenotype's samples, AR2, in the bim?
#   D. haplotype classes from the VCF GT: per sample haplotype, which residue markers are
#      present (ALT); count, frequency, >= MAF - the classes the omnibus should see
#   E. the same from the Beagle .bgl.phased file the omnibus converted the VCF into (raw allele
#      codes per marker), if it is in condition/
#   F. the omnibus log (.OMlog) lines that mention the position
#
#   bash hla_aa_position_inspect.sh <ph> <anc_sample> <GENE_POS> [<GENE_POS> ...] [maf]
#   e.g. bash hla_aa_position_inspect.sh cd eur DRB1_65 DRB1_70
#
# The .bgl.phased file is ~40 GB of text: E greps through it once for all positions (minutes).
# Set SKIP_BGL=1 to leave E out.

set -u
set -o pipefail

MOD_POSTPROC=your_postprocess_module   # or run inside iibdgc_postprocess_10_singularity.sif
die() { echo "ERROR: $*"; exit 1; }

[ $# -ge 3 ] || die "usage: $0 <ph> <anc_sample> <GENE_POS> [...] [maf]"
ph=$1; anc=$2; shift 2
MAF=0.005; POSS=()
for a in "$@"; do if [[ $a =~ ^0?\.[0-9]+$ ]]; then MAF=$a; else POSS+=("$a"); fi; done

path_gwas=${PATH_GWAS:-/path/to/ibdgwas/IIBDGC/}
fm=${FM:-${path_gwas}HLA/result/fine_mapping}
cond=${fm}/condition
om=${cond}/${ph}_${anc}_omnibus_all_round0.txt
omlog=${cond}/${ph}_${anc}_omnibus_all_round0.OMlog
vcf=${fm}/data/hla_all_datasets_hg19_${ph}_${anc}.bgl.phased.vcf.gz
bim=${BIM:-${path_gwas}HLA/HLA_TAPAS/HLA-TAPAS/resources/1000G.bglv4.bim}
bgl=${BGL:-${cond}/hla_all_datasets_hg19_${ph}_${anc}.bgl.phased}

if ! command -v bcftools >/dev/null; then module load "$MOD_POSTPROC" 2>/dev/null; fi
command -v bcftools >/dev/null || die "no bcftools (module load ${MOD_POSTPROC}; submit with bash -l)"
for f in "$om" "$vcf" "$bim"; do [ -s "$f" ] || die "missing $f"; done

echo "phenotype: ${ph}_${anc}   positions: ${POSS[*]}   maf: ${MAF}"
echo "omnibus:   $om ($(date -r "$om" '+%F %H:%M'))"
echo "vcf:       $vcf"
echo "bim:       $bim"
echo "bgl:       $bgl $([ -s "$bgl" ] && date -r "$bgl" '+(%F %H:%M)' || echo '(not there)')"
echo "date:      $(date)"

# E first, in one pass over the big file: marker lines of every requested position
if [ "${SKIP_BGL:-0}" != 1 ] && [ -s "$bgl" ]; then
    pat=$(printf 'AA_%s_|' "${POSS[@]}"); pat=${pat%|}
    bgl_lines=$(grep -E "^M[[:space:]]+(${pat})" "$bgl")
    bgl_n=$(head -50 "$bgl" | grep -E '^I[[:space:]]' | head -1 | awk '{print NF - 2}')
fi

for gp in "${POSS[@]}"; do
    g=${gp%_*}; p=${gp##*_}
    echo; echo "################################ ${g} ${p} ################################"

    echo; echo "== A. omnibus row(s), round 0"
    awk -F'\t' -v g="$g" -v p="$p" 'NR==1 {for (i=1;i<=NF;i++) h[i]=$i; next}
        { split($1, x, "_"); if (x[2]==g && x[3]==p) { n++; print "  " $1; for (i=2;i<=NF;i++) printf "      %-12s %s\n", h[i], $i } }
        END { if (!n) print "  (no row)" }' "$om"

    echo; echo "== B. reference bim entries (AA_${g}_${p}_*)"
    awk -v r="^AA_${g}_${p}_" '$2 ~ r {printf "  %-36s chr%s bp %s  alleles %s/%s\n", $2, $1, $4, $5, $6; n++} END {if (!n) print "  (none)"}' "$bim"

    echo; echo "== C. VCF records: ID, REF, ALT, AF (GT, these samples), AR2, in bim"
    bcftools view -i "ID~\"^AA_${g}_${p}_\"" "$vcf" -Ou | bcftools +fill-tags -Ou -- -t AF \
        | bcftools query -f '%ID\t%REF\t%ALT\t%INFO/AF\t%INFO/AR2\n' \
        | awk -F'\t' -v OFS='\t' 'FNR==NR {b[$2]=1; next} {n++; printf "  %-36s %s/%s  AF %-10s AR2 %-6s %s %s\n", $1, $2, $3, $4, $5, (($1 in b) ? "in bim" : "NOT IN BIM"), ($4 + 0 >= '"$MAF"' ? ">= maf" : "")} END {if (!n) print "  (none)"}' "$bim" -

    echo; echo "== D. haplotype classes from the VCF GT (residue markers present per haplotype)"
    bcftools view -i "ID~\"^AA_${g}_${p}_\"" "$vcf" -Ou | bcftools query -f '%ID[\t%GT]\n' \
        | awk -F'\t' -v maf="$MAF" '
            { m = $1; sub(/^AA_[^_]+_[^_]+_[^_]+_/, "", m); nm++
              for (i = 2; i <= NF; i++) { split($i, h, /[|\/]/)
                  for (k = 1; k <= 2; k++) { j = 2 * (i - 1) + k - 2
                      if (h[k] == "1") pat[j] = pat[j] (pat[j] == "" ? "" : "+") m
                      else if (h[k] != "0") miss[j] = 1 } }
              nh = 2 * (NF - 1) }
            END { for (j = 1; j <= nh; j++) { q = (j in miss) ? "(missing GT)" : (pat[j] == "" ? "(none present)" : pat[j]); c[q]++
                                          if (pat[j] ~ /\+/) multi++ }
                  printf "  %d markers, %d haplotypes; haplotypes with 2+ markers present: %d\n", nm, nh, multi + 0
                  for (q in c) printf "  %8d  %.5f  %-3s %s\n", c[q], c[q] / nh, (c[q] / nh >= maf ? ">=" : "<"), q | "sort -k1,1nr"
                  close("sort")
                  for (q in c) if (c[q] / nh >= maf) nk++
                  printf "  classes at freq >= %s: %d\n", maf, nk }'

    if [ -n "${bgl_lines:-}" ]; then
        echo; echo "== E. haplotype classes in the .bgl.phased the omnibus used (raw allele codes, markers in file order)"
        printf '%s\n' "$bgl_lines" | awk -v r="^AA_${g}_${p}_" '$2 ~ r' \
            | awk -v maf="$MAF" '
                { m = $2; sub(/^AA_[^_]+_[^_]+_[^_]+_/, "", m); names = names (nm++ ? " " : "") m
                  for (i = 3; i <= NF; i++) { pat[i - 2] = pat[i - 2] (nm > 1 ? " " : "") $i; codes[m] = codes[m] }
                  for (i = 3; i <= NF; i++) seen[m, $i] = 1
                  nh = NF - 2 }
                END { printf "  %d markers (%s), %d haplotypes\n", nm, names, nh
                      for (k in seen) { split(k, x, SUBSEP); cs[x[1]] = cs[x[1]] " " x[2] }
                      for (m in cs) printf "  codes at %-8s:%s\n", m, cs[m]
                      for (j = 1; j <= nh; j++) c[pat[j]]++
                      for (q in c) printf "  %8d  %.5f  %-3s %s\n", c[q], c[q] / nh, (c[q] / nh >= maf ? ">=" : "<"), q | "sort -k1,1nr"
                      close("sort")
                      for (q in c) if (c[q] / nh >= maf) k2++
                      printf "  classes at freq >= %s: %d\n", maf, k2 }'
        [ -n "${bgl_n:-}" ] && echo "  (samples in the bgl header: ${bgl_n} columns = $((bgl_n / 2)) samples x 2)"
    elif [ "${SKIP_BGL:-0}" != 1 ]; then
        echo; echo "== E. no marker of ${g} ${p} in ${bgl} (or the file is not there)"
    fi

    echo; echo "== F. omnibus log lines mentioning ${g} ${p}"
    if [ -s "$omlog" ]; then grep -n -E "AA_${g}_${p}_|${g}[ _]${p}\b" "$omlog" | head -20 | sed 's/^/  /'; [ ${PIPESTATUS[0]} -eq 0 ] || echo "  (none)"
    else echo "  (no ${omlog})"; fi
done
