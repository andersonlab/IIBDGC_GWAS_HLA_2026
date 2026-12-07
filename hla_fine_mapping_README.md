# HLA amino acid fine-mapping

Stepwise conditional omnibus fine-mapping of the HLA-TAPAS amino acid imputation, for Crohn's disease (cd) and
ulcerative colitis (uc), European samples. Upstream of this file - HLA-TAPAS imputation and the cross-study merge of its
output - is [`README.md`](README.md), steps 5 to 5.4. Study lists, paths and ancestries are in
[`scripts/config.sh`](scripts/config.sh). Cluster paths are replaced by `/path/to/...`; jobs are submitted with LSF
(`bsub`), and `# singularity exec iibdgc_postprocess_10_singularity.sif` marks where the software environment is loaded
(see the README, "Software environment").

All outputs go under `HLA/result/fine_mapping/`: `phenotypes/` and `data/` (section 0), `condition/` (the stepwise
search, sections 1-4) and `condition/own_list/` (final models and downstream analyses, section 5).

## Contents

0. [Data preparation](#0-data-preparation)
1. [Stepwise conditional fine-mapping](#1-stepwise-conditional-fine-mapping)
2. [Summary table of the selected amino acids](#2-summary-table-of-the-selected-amino-acids)
3. [Joint haplotype association over the selected positions](#3-joint-haplotype-association-over-the-selected-positions)
4. [Per-position effects on the cd+uc union (leave-one-out)](#4-per-position-effects-on-the-cduc-union-leave-one-out)
5. [Final models and downstream analyses](#5-final-models-and-downstream-analyses)

---

## 0. Data preparation

The merged HLA-TAPAS output of all studies (README steps 5.3 and 5.4) is the input.

### 0.3 Phenotype and covariate files

`create_pheno_cov_files_for_fine_mapping_with_array.R` writes, per phenotype, the phenotype files and the covariates
(`_with_array.covars`: sex, principal components, the chromosome 6 LOCO prediction of REGENIE step 1 (`loco_6`) and
genotyping array) to `phenotypes/`.

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
anc_sample=eur

# singularity exec iibdgc_postprocess_10_singularity.sif
MEM=1000

pheno=(cd uc)

for anc_sample in eur
    do
        for ph in ${pheno[@]}
            do
                bsub -J"hla_ph" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
                -e ${path_gwas}HLA/result/log/hla_pheno_${ph}_${anc_sample}_all_datasets.stderr \
                -o ${path_gwas}HLA/result/log/hla_pheno_${ph}_${anc_sample}_all_datasets.stdout \
                "Rscript /path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts/create_pheno_cov_files_for_fine_mapping_with_array.R $ph $anc_sample"
            
            done
    done

for ph in ${pheno[@]}
    do
        echo $ph && wc -l ${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}.fam
    done

for ph in ${pheno[@]}
    do
        echo $ph && cat ${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}.pheno | cut -d" " -f3 | sort | uniq -c
    done

for ph in ${pheno[@]}
    do
        f=${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}_with_array.covars
        echo "$ph: $(head -1 $f | wc -w) columns: $(head -1 $f)"
        awk 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "array") c = i; next } { print $c }' $f | sort | uniq -c
    done

```

### 0.4 Subset the genotypes to the samples of each phenotype

PLINK files and the phased HLA-TAPAS VCF restricted to each phenotype's samples, written to `data/`.

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
anc_sample=eur

MEM=5000

for anc_sample in eur
    do
        for ph in cd uc
            do
                bsub -J"hla_subset" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
                -e ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets.stderr \
                -o ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets.stdout \
                plink --bfile ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample} \
                --keep ${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}.fam \
                --allow-no-sex \
                --make-bed --out ${path_gwas}HLA/result/fine_mapping/data/${ph}_${anc_sample}
            done
    done

for ph in cd uc
    do
        echo ${ph} && wc -l ${path_gwas}HLA/result/fine_mapping/data/${ph}_${anc_sample}.fam
    done

for anc_sample in eur
    do
        for ph in cd uc
            do
                cut -d " " -f1 ${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}.fam | tail -n +2 > ${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}.txt
            done
    done

MEM=500

for anc_sample in eur
    do
        for ph in cd uc
            do
                bsub -J"hla_subset" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
                -e ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets_vcf.stderr \
                -o ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets_vcf.stdout \
                bcftools view -S ${path_gwas}HLA/result/fine_mapping/phenotypes/${ph}_${anc_sample}.txt ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.bgl.phased.vcf.gz \
                -Oz -o ${path_gwas}HLA/result/fine_mapping/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz
            done
    done

for anc_sample in eur
    do
        for ph in cd uc
            do
                tail -50 ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets_vcf.stdout | grep "Successfully"
            done
    done

for anc_sample in eur
    do
        for ph in cd uc
            do
                bcftools query -l ${path_gwas}HLA/result/fine_mapping/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz | wc -l
            done
    done

for anc_sample in eur
    do
        for ph in cd uc
            do
                bsub -J"hla_subset" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
                -e ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets_vcf_index.stderr \
                -o ${path_gwas}HLA/result/log/hla_plink_subset_${ph}_${anc_sample}_all_datasets_vcf_index.stdout \
                "bcftools index ${path_gwas}HLA/result/fine_mapping/data/hla_all_datasets_hg19_${ph}_${anc_sample}.bgl.phased.vcf.gz"
            done
    done

```

---

## 1. Stepwise conditional fine-mapping

Each round runs the HLA-TAPAS omnibus test (`HLAassoc OMNIBUS_LOGISTIC`) over every amino acid position, conditional
on the positions selected in earlier rounds (`--condition`, one AA_ID per selected position), and selects the position
with the smallest P. Round 0 is unconditional. The search stops when the best position has P >= 1e-5 (positions
whose fit does not converge are reported and skipped). `scripts/hla_fine_mapping_loop_with_array_condition.sh` runs
the rounds, one LSF job per omnibus, and resumes from its round counter if relaunched.

### 1.1 Run the rounds

Check that `condition/` holds no earlier run (the driver would resume from a leftover counter):

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
fm=${path_gwas}HLA/result/fine_mapping
cond=${fm}/condition
logs=${path_gwas}HLA/result/log
pheno=(cd uc)
anc_sample=eur

mkdir -p ${cond}

left=0
for ph in ${pheno[@]}
    do
        for f in ${cond}/${ph}_${anc_sample}_omnibus_all_round* \
                 ${cond}/${ph}_${anc_sample}_round*.condition \
                 ${cond}/${ph}_${anc_sample}_round.txt \
                 ${logs}/hla_fm_cond_${ph}_${anc_sample}_*.std* \
                 ${logs}/hla_plink_omnibus_all_cond_${ph}_${anc_sample}_round*.std*
            do
                [ -e "$f" ] && { echo "    left over: $f"; left=$((left + 1)); }
            done
    done
[ $left -eq 0 ] && echo "condition/ and the logs are clean - submit below" \
    || echo "STOP: ${left} file(s) of an earlier run are still there - move them aside first"

```

Submit one driver per phenotype (threshold 1e-5, at most 40 rounds; each omnibus needs ~320-340 GB):

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts

MEM=2000
pheno=(cd uc)
anc_sample=eur

for ph in ${pheno[@]}
    do
        [ $ph = cd ] && mem_omnibus=340000 || mem_omnibus=320000
        MEM_OMNIBUS=$mem_omnibus \
        bsub -J"hla_fm_cond_${ph}_${anc_sample}" -q basement \
        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
        -o ${path_gwas}HLA/result/log/hla_fm_cond_${ph}_${anc_sample}_round0.stdout \
        -e ${path_gwas}HLA/result/log/hla_fm_cond_${ph}_${anc_sample}_round0.stderr \
        bash -l ${scripts}/hla_fine_mapping_loop_with_array_condition.sh ${ph} ${anc_sample} 40 1e-5
    done

```

Follow a run:

```bash

tail -f ${path_gwas}HLA/result/log/hla_fm_cond_uc_eur_round0.stdout

```

Before relaunching a stopped run, check where it will resume:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition

for ph in cd uc
    do
        echo "${ph}: resuming at round $(cat ${cond}/${ph}_eur_round.txt)"
        grep -e "CONVERGED" -e "STOPPED" ${path_gwas}HLA/result/log/hla_fm_cond_${ph}_eur_round0.stdout
    done

```

### 1.2 Check the run

The conditioning set of each round (`.condition` files) and its use by the omnibus (`N_HAPLO_ADD < N_HAPLO`):

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition

for ph in cd uc
    do
        echo "########## ${ph}_eur ##########"
        last=$(cat ${cond}/${ph}_eur_round.txt)
        for r in $(seq 0 ${last})
            do
                f=${cond}/${ph}_eur_omnibus_all_round${r}.txt
                [ -s "$f" ] || continue
                printf 'round %-3s conditioned on %-2s position(s); rows with N_HAPLO_ADD<N_HAPLO: %s\n' \
                    "$r" \
                    "$(wc -l < ${cond}/${ph}_eur_round${r}.condition)" \
                    "$(awk -F'\t' 'NR>1 && $10!="NA" && $11!="NA" && $11+0<$10+0' $f | wc -l)"
            done
    done

```

The position selected in each round (field 8 of the `top_aa` files):

```bash

for ph in cd uc
    do
        echo "########## ${ph}_eur ##########"
        for f in $(ls -v ${cond}/${ph}_eur_top_aa_round*.txt 2>/dev/null)
            do
                awk -F'\t' -v f="$(basename $f)" '{printf "%-40s %-6s %-5s P=%-24s DOF=%-3s PctExp=%s\n", f, $1, $2, $4, $5, ($7==""?"NA":$7)}' $f
            done
    done

```

Positions flagged for separation by the driver:

```bash

for ph in cd uc
    do
        echo "########## ${ph}_eur ##########"
        grep -e "^\[" -e "QC:" ${path_gwas}HLA/result/log/hla_fm_cond_${ph}_eur_round0.stdout \
            | grep -e "QC:" -e "CONVERGED" -e "STOPPED"
    done

```

---

## 2. Summary table of the selected amino acids

One table per phenotype, `condition/${ph}_eur_selected_aa_all_rounds.txt`: for every round, the selected position's
residues on each haplotype background, with effect sizes, P values, frequencies and imputation quality (`AF_VCF`,
`AR2_VCF`) from the phased VCF.

### 2.1 Build the table

Only once the search has converged:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition

for ph in cd uc
    do
        echo "########## ${ph} ##########"
        grep -h -e "CONVERGED" -e "STOPPED" \
            ${path_gwas}HLA/result/log/hla_fm_cond_${ph}_eur_*.stdout \
            || echo "    still running - round $(cat ${cond}/${ph}_eur_round.txt)"
    done

```

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts

MEM=1000

for anc_sample in eur
    do
        for ph in cd uc
            do
                bsub -J"hla_aa_summary_cond_${ph}_${anc_sample}" -q normal \
                -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                -o ${path_gwas}HLA/result/log/hla_aa_summary_cond_${ph}_${anc_sample}.stdout \
                -e ${path_gwas}HLA/result/log/hla_aa_summary_cond_${ph}_${anc_sample}.stderr \
                bash -l ${scripts}/hla_selected_aa_summary_table_condition.sh ${ph} ${anc_sample}
            done
    done

```

```bash

bjobs -w | grep hla_aa_summary_cond

for anc_sample in eur
    do
        for ph in cd uc
            do
                echo "########## ${ph}_${anc_sample} ##########"
                tail -n 30 ${path_gwas}HLA/result/log/hla_aa_summary_cond_${ph}_${anc_sample}.stdout
                grep -e WARNING -e ERROR -e NOTE ${path_gwas}HLA/result/log/hla_aa_summary_cond_${ph}_${anc_sample}.stderr \
                    || echo "    no warnings"
                echo
            done
    done

```

### 2.2 Inspect the table

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition

for anc_sample in eur
    do
        for ph in cd uc
            do
                echo "########## ${ph}_${anc_sample} ##########"
                column -t -s$'\t' ${cond}/${ph}_${anc_sample}_selected_aa_all_rounds.txt
                echo
            done
    done

```

### 2.3 Check for separation

Rows with inflated effect sizes or standard errors among the tested haplotypes:

```bash

BETA_MAX=10
SE_MAX=10

for anc_sample in eur
    do
        for ph in cd uc
            do
                echo "########## ${ph}_${anc_sample} ##########"
                awk -F'\t' -v bmax="$BETA_MAX" -v smax="$SE_MAX" '
                    NR>1 && $18 == "yes" {
                        b = $11+0; s = $13+0
                        if (b > bmax || b < -bmax || s > smax || $14+0 == 0) {
                            bad[$3]++
                            printf "   round %-3s %-5s %-5s %-60s BETA=%-20s SE=%-18s P=%s\n", $3, $4, $5, $25, $11, $13, $14
                        }
                    }
                    END {
                        n = 0; first = -1
                        for (r in bad) { n++; if (first < 0 || r+0 < first) first = r+0 }
                        if (n == 0) print "   no separated rounds"
                        else printf "   -> %d round(s) separated; earliest is round %d, so rounds %d onwards are unusable\n", n, first, first
                    }' \
                    ${cond}/${ph}_${anc_sample}_selected_aa_all_rounds.txt
                echo
            done
    done

```

---

## 3. Joint haplotype association over the selected positions

`scripts/hla_joint_haplotype_assoc.sh` (with `hla_joint_haplotype_assoc.R`) fits one logistic model on the joint
haplotypes of a fixed list of positions - the positions selected up to a P threshold in section 1 - with the same
covariates: `pheno ~ joint_haplotype_counts + covars`. Haplotypes below the MAF threshold are dropped, so the fit uses
the samples carrying the remaining haplotypes. Nothing is selected here.

### 3.1 Validate against a round of section 1

The joint haplotype of cd rounds 0-2 must reproduce the omnibus of cd round 2:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts

awk -F'\t' '{print $8}' ${cond}/cd_eur_top_aa_round0.txt ${cond}/cd_eur_top_aa_round1.txt ${cond}/cd_eur_top_aa_round2.txt > ${cond}/cd_eur_validate_round2.txt
cat -A ${cond}/cd_eur_validate_round2.txt                                     # three AA_IDs, each ending in $
grep -cvE '^AA_[^_]+_-?[0-9]+_[0-9]+$' ${cond}/cd_eur_validate_round2.txt    # must print 0

MEM=24000
AA_IDS_FILE=${cond}/cd_eur_validate_round2.txt \
bsub -J"hla_joint_haplo_validate_cd_eur" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${path_gwas}HLA/result/log/hla_joint_haplo_validate_cd_eur.stdout \
     -e ${path_gwas}HLA/result/log/hla_joint_haplo_validate_cd_eur.stderr \
     bash -l ${scripts}/hla_joint_haplotype_assoc.sh cd eur

```

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition
log=${path_gwas}HLA/result/log/hla_joint_haplo_validate_cd_eur

grep -E "Successfully completed|Exited with|TERM_" ${log}.stdout | tail -1
sed -n '/composite marker/,/=== done/p' ${log}.stdout | tail -15
grep -v -E "bashrc|LC_|During startup" ${log}.stderr || echo "stderr: nothing beyond the usual profile/locale noise"

aa=$(sed -n 3p ${cond}/cd_eur_validate_round2.txt)
awk -F'\t' -v aa="$aa" '
    function norm(h,   n, p, i, j, t, s) {
        if (h == "NA" || h == "none") return "none"
        n = split(h, p, ",")
        for (i = 2; i <= n; i++) for (j = i; j > 1 && p[j-1] > p[j]; j--) { t = p[j]; p[j] = p[j-1]; p[j-1] = t }
        s = p[1]; for (i = 2; i <= n; i++) s = s "," p[i]; return s
    }
    FILENAME == ARGV[1] && FNR > 1 && $2 == "tested" { b[norm($1)] = $4; s[norm($1)] = $6; p[norm($1)] = $7; nj++; next }
    FILENAME == ARGV[2] && FNR > 1 && $1 == aa {
        k = norm($5); nr++
        if (!(k in b)) { printf "  only in round 2: %s\n", k; miss++; next }
        m++; d = b[k] - $7; if (d < 0) d = -d; if (d > db) db = d
        d = s[k] - $8; if (d < 0) d = -d; if (d > ds) ds = d
        if (p[k] + 0 > 0 && $9 + 0 > 0) { d = log(p[k]) / log(10) - log($9) / log(10); if (d < 0) d = -d; if (d > dp) dp = d }
    }
    END { printf "joint %d rows, round 2 %d rows, matched %d, unmatched %d\nmax |dBETA| %g  max |dSE| %g  max |dlog10P| %g\n", nj, nr, m, miss + 0, db, ds, dp }' \
    ${cond}/cd_eur_joint_haplo_cd_eur_validate_round2.haplo.txt \
    ${cond}/cd_eur_omnibus_all_round2.haplo.txt

```

### 3.2 Run

The positions selected at P < 5e-8, per phenotype:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts

PVAL_THRESH=5e-8
MEM=24000

for anc_sample in eur
    do
        for ph in cd uc
            do
                bsub -J"hla_joint_haplo_${ph}_${anc_sample}_p${PVAL_THRESH}" -q normal \
                -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                -o ${path_gwas}HLA/result/log/hla_joint_haplo_${ph}_${anc_sample}_p${PVAL_THRESH}.stdout \
                -e ${path_gwas}HLA/result/log/hla_joint_haplo_${ph}_${anc_sample}_p${PVAL_THRESH}.stderr \
                bash -l ${scripts}/hla_joint_haplotype_assoc.sh ${ph} ${anc_sample} ${PVAL_THRESH}
            done
    done

```

### 3.3 Inspect

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition

PVAL_THRESH=5e-8

for anc_sample in eur
    do
        for ph in cd uc
            do
                pfx=${cond}/${ph}_${anc_sample}_joint_haplo_p${PVAL_THRESH}
                echo "########## ${ph}_${anc_sample} p${PVAL_THRESH} ##########"

                grep -E "^\[.*\] 1\. " ${path_gwas}HLA/result/log/hla_joint_haplo_${ph}_${anc_sample}_p${PVAL_THRESH}.stdout

                awk -F'\t' 'NR > 1 {
                        printf "  %d position(s), %d marker(s): %s\n", $4, $5, $1
                        printf "  omnibus DOF=%s Deviance=%s P=%s PctExp=%s\n", $6, $7, $8, $9
                        printf "  %s haplotype(s), reference %s at %s\n", $10, $11, $12
                        printf "  samples %s read, %s dropped by the MAF filter, %s fitted (%s cases, %s controls)\n", $13, $14, $15, $16, $17
                        printf "  glm warnings: %s\n", $18
                    }' ${pfx}.omnibus.txt

                awk -F'\t' -v OFS='\t' 'NR > 1 {print $2, $3, $5, $6, $7, $10, $11, $1}' ${pfx}.haplo.txt \
                    | awk -F'\t' 'function g(v) { return v == "NA" ? "NA" : sprintf("%.4g", v) }
                        {printf "  %-9s FREQ=%-9.5f OR=%-9s SE=%-9s P=%-12s case=%-8.5f ctrl=%-8.5f %s\n", $1, $2, g($3), g($4), g($5), $6, $7, $8}'

                awk -F'\t' 'NR > 1 && $2 == "tested" {
                        b = $4 + 0; s = $6 + 0
                        if (b > 10 || b < -10 || s > 10 || $7 + 0 == 0) { printf "  SEPARATED? %s BETA=%s SE=%s P=%s\n", $1, $4, $6, $7; n++ }
                    }
                    END { if (!n) print "  no haplotype outside |BETA| <= 10, SE <= 10" }' ${pfx}.haplo.txt
                echo
            done
    done

```

---

## 4. Per-position effects on the cd+uc union (leave-one-out)

`scripts/hla_joint_additive_loo.sh` (with `hla_joint_additive_loo.R`) fits an additive model on all samples, each
position entered as the dosages of its residues, on the union of the positions selected at P < 5e-8 for cd and for uc
(16 positions). For each position, `P_ADD` is the likelihood ratio test of dropping it from the full model, `P_MARG`
its test alone; cis interactions between pairs of positions are tested as well. Imputation quality (`AR2`) is reported
per residue.

### 4.1 Run

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts

PVAL_THRESH=5e-8
MEM=32000

for anc_sample in eur
    do
        for ph in cd uc
            do
                bsub -J"hla_loo_${ph}_${anc_sample}_p${PVAL_THRESH}" -q long \
                -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                -o ${path_gwas}HLA/result/log/hla_loo_union_${ph}_${anc_sample}_p${PVAL_THRESH}.stdout \
                -e ${path_gwas}HLA/result/log/hla_loo_union_${ph}_${anc_sample}_p${PVAL_THRESH}.stderr \
                bash -l ${scripts}/hla_joint_additive_loo.sh ${ph} ${anc_sample} ${PVAL_THRESH}
            done
    done

```

```bash

for ph in cd uc
    do
        grep -E "\] 1\. " ${path_gwas}HLA/result/log/hla_loo_union_${ph}_eur_p${PVAL_THRESH}.stdout
    done

```

### 4.2 Inspect

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
cond=${path_gwas}HLA/result/fine_mapping/condition

PVAL_THRESH=5e-8

echo "########## union p${PVAL_THRESH} ##########"
column -t -s$'\t' ${cond}/eur_union_p${PVAL_THRESH}.positions.txt
echo

for anc_sample in eur
    do
        for ph in cd uc
            do
                pfx=${cond}/${ph}_${anc_sample}_union_p${PVAL_THRESH}
                echo "########## ${ph}_${anc_sample} p${PVAL_THRESH} ##########"

                awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                    { printf "  %d position(s), %d residue column(s); %d samples (%d cases, %d controls)\n", $c["N_POS"], $c["N_COLUMNS"], $c["N_USED"], $c["N_CASE"], $c["N_CTRL"]
                      printf "  all positions vs covariates: DOF=%s P=%s\n", $c["DOF_ALL"], $c["P_ALL"]
                      printf "  pairs: %s tested, smallest P=%s, Bonferroni 0.05/%s=%.3g\n", $c["N_PAIRS"], $c["MIN_P_PAIR"], $c["N_PAIRS"], ($c["N_PAIRS"] > 0 ? 0.05 / $c["N_PAIRS"] : 0)
                      if ($c["N_HAPLO"] != "NA")
                          printf "  haplotype: %s haplotypes, %s samples dropped by MAF, %s used; vs additive DOF=%s P=%s\n", $c["N_HAPLO"], $c["N_DROPPED_MAF"], $c["N_USED_HAPLO"], $c["DOF_INTERACTION"], $c["P_INTERACTION"]
                      printf "  glm warnings: %s\n", $c["GLM_WARNINGS"]
                    }' ${pfx}.model.txt

                awk -F'\t' 'function g(v) { return v == "NA" ? "NA" : sprintf("%.3g", v) }
                    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                    { printf "  %-22s %-6s ADD dof=%-2s P=%-10s MARG P=%-10s minAR2=%-5s ref=%s(%.3f) below_maf=%s\n",
                        $c["AA_ID"], $c["SELECTED_IN"], $c["DOF_ADD"], g($c["P_ADD"]), g($c["P_MARG"]), g($c["MIN_AR2"]),
                        $c["REF_RESIDUE"], $c["REF_GROUP_FREQ"], $c["BELOW_MAF"] }' ${pfx}.position.txt

                awk -F'\t' 'NR == 1 { next } { r[++n] = $0; if ($6 != "NA") m++ }
                    END { t = 0.05 / (m ? m : 1); k = 0
                          for (i = 1; i <= n; i++) { split(r[i], f, "\t")
                              if (f[6] != "NA" && f[6] + 0 < t) { printf "  PAIR %-22s x %-22s terms=%-3s P=%s\n", f[1], f[2], f[3], f[6]; k++ } }
                          if (!k) printf "  no pair below 0.05/%d\n", m }' ${pfx}.pair.txt

                awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                    $c["ROLE"] == "tested" {
                        b = $c["BETA"]; s = $c["SE"]
                        if (b == "NA") { printf "  ALIASED    %s - no estimate, collinear with other columns\n", $c["MARKER"]; n++ }
                        else if (b + 0 > 10 || b + 0 < -10 || s + 0 > 10) { printf "  SEPARATED? %s BETA=%s SE=%s\n", $c["MARKER"], b, s; n++ }
                        if ($c["AR2"] != "NA" && $c["AR2"] + 0 < 0.5) { printf "  LOW AR2    %s AR2=%s FREQ=%.4f P=%s\n", $c["MARKER"], $c["AR2"], $c["FREQ"], $c["PVALUE"]; n++ }
                    }
                    END { if (!n) print "  no residue separated, aliased or with AR2 < 0.5" }' ${pfx}.residue.txt
                echo
            done
    done

```

---

## 5. Final models and downstream analyses

The final model of each disease holds the positions its own stepwise search selected at P < 5e-8, refitted jointly on
all samples with the additive model of section 4 and pruned by backward elimination at 5e-8 (cd: 8 positions, uc: 7).
Outputs go to `condition/own_list/`. Set once per shell:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts
fm=${path_gwas}HLA/result/fine_mapping
pcond=${fm}/condition
own=${pcond}/own_list
plogs=${path_gwas}HLA/result/log
mkdir -p ${own} ${plogs}

```

### Step 2 and 6a. Each disease's own positions, additive model

cd's own positions (step 2) and uc's (6a), taken from the section 4 union file and fitted on all samples:

```bash

own=${pcond}/own_list
mkdir -p ${own}

awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) if (toupper($i)=="ROUND_CD") c=i
                   if (!c) {print "no ROUND_CD column" > "/dev/stderr"; exit 1}; print; next}
            $c != "NA" && $c != ""' ${pcond}/eur_union_p5e-8.positions.txt > ${own}/cd_own_p5e-8.txt
cut -f1 ${own}/cd_own_p5e-8.txt          # the header and 9 positions, DRB1 26 among them

MEM=24000
FM=${fm} OUT_DIR=${own} POSITIONS_FILE=${own}/cd_own_p5e-8.txt \
bsub -J"hla_loo_own_cd_eur" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${plogs}/hla_loo_own_cd_eur.stdout \
     -e ${plogs}/hla_loo_own_cd_eur.stderr \
     bash -l ${scripts}/hla_joint_additive_loo.sh cd eur 5e-8 ${pcond}

grep -E "Successfully completed|Exited with" ${plogs}/hla_loo_own_cd_eur.stdout | tail -1
grep -h -e "inputs from" -e "ERROR" ${plogs}/hla_loo_own_cd_eur.std*
head -1 ${own}/cd_eur_cd_own_p5e-8.position.txt
grep AA_DRB1_26_ ${own}/cd_eur_cd_own_p5e-8.position.txt ${pcond}/cd_eur_union_p5e-8.position.txt

```

```bash

own=${pcond}/own_list
awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) if (toupper($i)=="ROUND_UC") c=i
                   if (!c) {print "no ROUND_UC column" > "/dev/stderr"; exit 1}; print; next}
            $c != "NA" && $c != ""' ${pcond}/eur_union_p5e-8.positions.txt > ${own}/uc_own_p5e-8.txt
cut -f1 ${own}/uc_own_p5e-8.txt          # the header and 8 positions

MEM=24000
FM=${fm} OUT_DIR=${own} POSITIONS_FILE=${own}/uc_own_p5e-8.txt \
bsub -J"hla_loo_own_uc_eur" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${plogs}/hla_loo_own_uc_eur.stdout \
     -e ${plogs}/hla_loo_own_uc_eur.stderr \
     bash -l ${scripts}/hla_joint_additive_loo.sh uc eur 5e-8 ${pcond}

grep -E "Successfully completed|Exited with" ${plogs}/hla_loo_own_uc_eur.stdout | tail -1

```

### 6b. Backward elimination

One elimination step per run: refits without the weakest position if its `P_ADD` >= 5e-8; repeat until it reports
`FINAL`:

```bash

own=${pcond}/own_list
MEM=24000
for ph in cd uc
    do
        cur=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt 2>/dev/null | tail -1); cur=${cur:-${own}/${ph}_own_p5e-8.txt}
        pos=${own}/${ph}_eur_$(basename ${cur} .txt).position.txt
        if [ ! -s ${pos} ]; then echo "${ph}: ${pos##*/} not written yet - is the fit of ${cur##*/} done?"; echo; continue; fi
        echo "${ph}: latest fit ${pos##*/}"
        awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    {printf "  %-22s P_ADD=%-12s %s\n", $c["AA_ID"], $c["P_ADD"], ($c["P_ADD"] != "NA" && $c["P_ADD"]+0 >= 5e-8 ? "<- fails 5e-8" : "")}' ${pos}
        worst=$(awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                            $c["P_ADD"] != "NA" && $c["P_ADD"]+0 >= 5e-8 && $c["P_ADD"]+0 > m {m = $c["P_ADD"]+0; id = $c["AA_ID"]}
                            END {print id}' ${pos})
        if [ -z "${worst}" ]; then echo "${ph}: FINAL - every position at P_ADD < 5e-8 in ${pos##*/}"; echo; continue; fi
        it=$(( $(ls ${own}/${ph}_final_p5e-8_it*.txt 2>/dev/null | wc -l) + 1 ))
        next=${own}/${ph}_final_p5e-8_it${it}.txt
        awk -F'\t' -v w=${worst} 'NR == 1 || $1 != w' ${cur} > ${next}
        bad=$(tail -n +2 ${next} | cut -f1 | grep -cvE '^AA_[^_]+_-?[0-9]+_[0-9]+$')
        if [ ${bad} -gt 0 ]; then echo "${ph}: ${next##*/} has ${bad} corrupted line(s) - not submitted; rerun from a plain terminal"; echo; continue; fi
        echo "${ph}: dropping ${worst}; $(($(wc -l < ${next}) - 1)) position(s) left in ${next##*/}"
        FM=${fm} OUT_DIR=${own} POSITIONS_FILE=${next} \
        bsub -J"hla_loo_final_${ph}_it${it}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_loo_final_${ph}_it${it}.stdout \
             -e ${plogs}/hla_loo_final_${ph}_it${it}.stderr \
             bash -l ${scripts}/hla_joint_additive_loo.sh ${ph} eur 5e-8 ${pcond}
        echo
    done

grep -E "Successfully completed|Exited with" ${plogs}/hla_loo_final_*_it*.stdout

```

### 6c. Read the final model

```bash

own=${pcond}/own_list
for ph in cd uc
    do
        fin=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt 2>/dev/null | tail -1); fin=${fin:-${own}/${ph}_own_p5e-8.txt}
        pfx=${own}/${ph}_eur_$(basename ${fin} .txt)
        echo "########## ${ph}: final model ${pfx##*/} ##########"
        if [ ! -s ${pfx}.model.txt ]; then echo "  ${pfx##*/} not written yet - is its fit done?"; echo; continue; fi
        nfail=$(awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next} $c["P_ADD"] != "NA" && $c["P_ADD"]+0 >= 5e-8 {n++} END {print n+0}' ${pfx}.position.txt)
        if [ ${nfail} -gt 0 ]; then echo "  ${nfail} position(s) still at P_ADD >= 5e-8 - not final: run 6b for ${ph}"; echo; continue; fi
        awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    {printf "  %s positions, %s samples (%s cases, %s controls); all positions P=%s; %s pairs tested\n", $c["N_POS"], $c["N_USED"], $c["N_CASE"], $c["N_CTRL"], $c["P_ALL"], $c["N_PAIRS"]}' ${pfx}.model.txt
        d0=$(awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                         {n = $c["N_USED"]; q = $c["N_CASE"] / n; printf "%.6f", -2 * n * (q * log(q) + (1 - q) * log(1 - q))}' ${pfx}.model.txt)
        awk -F'\t' -v d0=${d0} 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    {printf "  %-22s P_ADD=%-11.3g P_MARG=%-11.3g minAR2=%-5s variance explained %.3f%%\n", $c["AA_ID"], $c["P_ADD"], $c["P_MARG"], $c["MIN_AR2"], 100 * $c["CHISQ_ADD"] / d0}' ${pfx}.position.txt
        echo "  per residue, given every other position (tested residues; reference = the most frequent):"
        awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    $c["ROLE"] == "tested" && $c["BETA"] != "NA" {b = $c["BETA"]; s = $c["SE"]
                        printf "    %-22s %-3s FREQ=%-7.4f OR=%-6.3f (%.3f-%.3f) P=%-10.3g AR2=%s\n", $c["AA_ID"], $c["RESIDUE"], $c["FREQ"], exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s), $c["PVALUE"], $c["AR2"]}' ${pfx}.residue.txt
        echo "  pairs past Bonferroni:"
        awk -F'\t' 'NR==FNR {if (FNR > 1 && $6 != "NA") n++; next}
                    FNR > 1 && $6 != "NA" && $6 + 0 < 0.05 / n {printf "    %-22s x %-22s P=%s\n", $1, $2, $6; k++}
                    END {printf "    %d of %d tested pairs below 0.05/%d\n", k, n, n}' ${pfx}.pair.txt ${pfx}.pair.txt
        echo
    done

```

### 6d. Variance explained on the liability scale, per final model

`hla_plot_variance_explained_joint_aa_model.R --liability`: each position's share of the deviance
(`100 x CHISQ_ADD / D0`) transformed to the liability scale (Lee et al. 2012), and the model's total:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts
cond=${path_gwas}HLA/result/fine_mapping/condition
own=${cond}/own_list
logs=${path_gwas}HLA/result/log

MEM=2000
for ph in cd uc
    do
        fin=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt | tail -1); tag=$(basename ${fin} .txt)
        bsub -J"hla_plot_variance_explained_own_final_liability_${ph}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${logs}/hla_plot_variance_explained_own_final_liability_${ph}.stdout \
             -e ${logs}/hla_plot_variance_explained_own_final_liability_${ph}.stderr \
             "# singularity exec iibdgc_postprocess_10_singularity.sif && \
              Rscript ${scripts}/hla_plot_variance_explained_joint_aa_model.R ${own} 5e-8 ${ph} --tag=${tag} --liability --bars"
    done

grep -h -E "Successfully completed|Exited with" ${logs}/hla_plot_variance_explained_own_final_liability_{cd,uc}.stdout
for ph in cd uc; do cut -f1,2,9,14,15 $(ls -v ${own}/eur_${ph}_final_p5e-8_it*_liability_variance_explained.txt | tail -1); done

```

### 6e. Per-residue effects of the final models

`hla_final_model_residue_table.R`: one row per residue of each final position (OR, 95% CI, P, frequency, `AR2`):

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts
own=${path_gwas}HLA/result/fine_mapping/condition/own_list
logs=${path_gwas}HLA/result/log

MEM=2000
bsub -J"hla_final_model_residue_table" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${logs}/hla_final_model_residue_table.stdout \
     -e ${logs}/hla_final_model_residue_table.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript ${scripts}/hla_final_model_residue_table.R ${own} 5e-8 cd,uc"

grep -E "Successfully completed|Exited with" ${logs}/hla_final_model_residue_table.stdout | tail -1
grep -h -e "final model" -e "written:" -e "Error" ${logs}/hla_final_model_residue_table.std*
column -t -s$'\t' ${own}/final_models_residue_effects.tsv | less -S

```

### 7. Both diseases' final positions in one joint model

*7a.* The 14 final positions of cd and uc together, fitted in each disease:

```bash

own=${pcond}/own_list
fl=${own}/final_union_p5e-8.txt
cdf=$(ls -v ${own}/cd_final_p5e-8_it*.txt | tail -1); ucf=$(ls -v ${own}/uc_final_p5e-8_it*.txt | tail -1)
{ head -1 ${cdf}; tail -n +2 -q ${cdf} ${ucf} | sort -u -t$'\t' -k1,1; } > ${fl}
cut -f1 ${fl}                            # the header and 14 positions, neither DRB1 26 nor DRB1 86
tail -n +2 ${fl} | cut -f1 | grep -cvE '^AA_[^_]+_-?[0-9]+_[0-9]+$'     # must print 0

MEM=24000
for ph in cd uc
    do
        FM=${fm} OUT_DIR=${own} POSITIONS_FILE=${fl} \
        bsub -J"hla_loo_final_union_${ph}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_loo_final_union_${ph}.stdout \
             -e ${plogs}/hla_loo_final_union_${ph}.stderr \
             bash -l ${scripts}/hla_joint_additive_loo.sh ${ph} eur 5e-8 ${pcond}
    done

grep -E "Successfully completed|Exited with" ${plogs}/hla_loo_final_union_*.stdout
ls -l ${own}/{cd,uc}_eur_final_union_p5e-8.{position,model}.txt

```

*7c.* Variance explained per position, cd against uc, on the liability scale: the 16-position union of section 4 and
the 14-position final union (Supplementary Note figures):

```bash

MEM=2000
bsub -J"hla_plot_variance_explained_liability_variance_only" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${plogs}/hla_plot_variance_explained_liability_variance_only.stdout \
     -e ${plogs}/hla_plot_variance_explained_liability_variance_only.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript ${scripts}/hla_plot_variance_explained_joint_aa_model.R ${pcond} 5e-8 cd,uc --liability --variance-only"

grep -E "Successfully completed|Exited with" ${plogs}/hla_plot_variance_explained_liability_variance_only.stdout | tail -1
grep -h -e "written:" -e "NOTE" -e "Error" ${plogs}/hla_plot_variance_explained_liability_variance_only.std*

```

```bash

MEM=2000
bsub -J"hla_plot_variance_explained_final_liability_variance_only" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${plogs}/hla_plot_variance_explained_final_liability_variance_only.stdout \
     -e ${plogs}/hla_plot_variance_explained_final_liability_variance_only.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript ${scripts}/hla_plot_variance_explained_joint_aa_model.R ${own} 5e-8 cd,uc --tag=final_union_p5e-8 --liability --variance-only"

grep -E "Successfully completed|Exited with" ${plogs}/hla_plot_variance_explained_final_liability_variance_only.stdout | tail -1
grep -h -e "written:" -e "Error" ${plogs}/hla_plot_variance_explained_final_liability_variance_only.std*

```

### 9. Pocket plot of the final models (Figure 1 panel f)

`hla_plot_finemap_by_pocket.R --final`: the final positions by gene and peptide-binding pocket, sized by variance
explained; writes `plots/cd_uc_eur_finemap_by_pocket_final.{png,pdf,rds}`:

```bash

own=${pcond}/own_list
MEM=4000
bsub -J"hla_pocket_plot_final" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${plogs}/hla_pocket_plot_final.stdout \
     -e ${plogs}/hla_pocket_plot_final.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript ${scripts}/hla_plot_finemap_by_pocket.R cd,uc eur 5e-8 ${own} --final"

grep -E "Successfully completed|Exited with" ${plogs}/hla_pocket_plot_final.stdout | tail -1
grep -h -e "final model" -e "plotted" -e "copied" -e "Error" ${plogs}/hla_pocket_plot_final.std*

```

*9b.* Figure 1 (`plot_figure_1.R` in [IIBDGC_GWAS_2026](https://github.com/andersonlab/IIBDGC_GWAS_2026)) reads panel f
from the `.rds` above:

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
MEM=6000
bsub -J plot_figure_1 -q normal -G your_hpc_group \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -oo ${path_gwas}HLA/result/log/plot_figure_1.stdout \
     -eo ${path_gwas}HLA/result/log/plot_figure_1.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript /path/to/user/git/IIBDGC_GWAS/scripts/other/plot_figure_1.R"

grep -E "Successfully completed|Exited with" ${path_gwas}HLA/result/log/plot_figure_1.stdout
grep -h -e "panel f:" -e "written:" -e "Error" ${path_gwas}HLA/result/log/plot_figure_1.std*

```

### 11c. Pocket enrichment of the final positions

`hla_pocket_enrichment.R`: are the final positions of each disease in a peptide-binding pocket more often than the
positions tested in round 0? Hypergeometric test and permutation (`--perm`, 10^5 draws), pooled (the main test) and
matched per gene and number of residues (sensitivity):

```bash

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts
cond=${path_gwas}HLA/result/fine_mapping/condition
own=${cond}/own_list
logs=${path_gwas}HLA/result/log

MEM=2000
bsub -J"hla_pocket_enrichment" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -o ${logs}/hla_pocket_enrichment.stdout \
     -e ${logs}/hla_pocket_enrichment.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript ${scripts}/hla_pocket_enrichment.R ${own}/cd_uc_eur_finemap_by_pocket_final.rds \
          ${cond}/cd_eur_omnibus_all_round0.txt ${cond}/uc_eur_omnibus_all_round0.txt \
          --perm --out=${own}/cd_uc_eur_pocket_enrichment_final.tsv"

grep -E "Successfully completed|Exited with" ${logs}/hla_pocket_enrichment.stdout | tail -1
grep -h -e "tested" -e "written:" -e "Error" ${logs}/hla_pocket_enrichment.stderr
awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
    {printf "%-6s %s of %s in a pocket, %s tested | pooled P %.3g fold %.2f; permutation P %.3g fold %.2f (draws 95%% %s-%s) | per_gene P %.3g fold %.2f | matched P %.3g fold %.2f (draws 95%% %s-%s)\n",
            $c["SET"], $c["K_SELECTED_POCKET"], $c["N_SELECTED"], $c["N_TESTED"], $c["P_POOLED"], $c["FOLD_POOLED"],
            $c["P_POOLED_PERM"], $c["FOLD_POOLED_PERM"], $c["DRAWS_POOLED_LO95"], $c["DRAWS_POOLED_HI95"],
            $c["P_PER_GENE"], $c["FOLD_PER_GENE"], $c["P_MATCHED_PERM"], $c["FOLD_MATCHED"], $c["DRAWS_LO95"], $c["DRAWS_HI95"]}' ${own}/cd_uc_eur_pocket_enrichment_final.tsv

```

### 11d. Positions and residues tested in round 0

`hla_round0_residue_count.sh`: per gene, the positions and residues (AF >= 0.005) the round-0 omnibus tested:

```bash

MEM=8000
for ph in cd uc
    do
        FM=${fm} \
        bsub -J"hla_round0_residue_count_${ph}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_round0_residue_count_${ph}.stdout \
             -e ${plogs}/hla_round0_residue_count_${ph}.stderr \
             bash -l ${scripts}/hla_round0_residue_count.sh ${ph} eur
    done

grep -h -E "Successfully completed|Exited with" ${plogs}/hla_round0_residue_count_{cd,uc}.stdout
for ph in cd uc; do echo "## ${ph}"; cat ${pcond}/${ph}_eur_round0_residue_count.gene.txt; grep -h -e "kept =" -e "CHECK" -e "ERROR" ${plogs}/hla_round0_residue_count_${ph}.stderr; done

```

### 12. Sensitivity: the other disease's final positions added to each final model

*12a.* Each final position of the other disease, added one at a time to the final model:

```bash

own=${pcond}/own_list
MEM=24000
for ph in cd uc
    do
        other=$([ $ph = cd ] && echo uc || echo cd)
        fin=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt | tail -1)          # the final list (step 6b)
        ofin=$(ls -v ${own}/${other}_final_p5e-8_it*.txt | tail -1)
        for id in $(awk -F'\t' 'NR==FNR {if (FNR > 1) have[$1] = 1; next} FNR > 1 && !($1 in have) {print $1}' ${fin} ${ofin})
            do
                g=$(echo ${id} | cut -d_ -f2); p=$(echo ${id} | cut -d_ -f3)
                lst=${own}/${ph}_final_plus_${g}_${p}.txt
                { cat ${fin}; awk -F'\t' -v id=${id} '$1 == id' ${ofin}; } > ${lst}
                bad=$(tail -n +2 ${lst} | cut -f1 | grep -cvE '^AA_[^_]+_-?[0-9]+_[0-9]+$')
                n=$(( $(wc -l < ${lst}) - $(wc -l < ${fin}) ))
                if [ ${bad} -gt 0 ] || [ ${n} -ne 1 ]; then echo "${ph} + ${id}: ${lst##*/} broken (${bad} bad line(s), ${n} added) - not submitted"; continue; fi
                echo "${ph} + ${g} ${p}: $(( $(wc -l < ${lst}) - 1 )) positions in ${lst##*/}"
                FM=${fm} OUT_DIR=${own} POSITIONS_FILE=${lst} SKIP_PAIRS=1 \
                bsub -J"hla_loo_plus_${ph}_${g}_${p}" -q normal \
                     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                     -o ${plogs}/hla_loo_plus_${ph}_${g}_${p}.stdout \
                     -e ${plogs}/hla_loo_plus_${ph}_${g}_${p}.stderr \
                     bash -l ${scripts}/hla_joint_additive_loo.sh ${ph} eur 5e-8 ${pcond}
            done
    done

```

*12b.* Read the fits:

```bash

own=${pcond}/own_list
grep -h -E "Successfully completed|Exited with" ${plogs}/hla_loo_plus_*.stdout | sort | uniq -c
for ph in cd uc
    do
        fin=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt | tail -1)
        fits=$(ls ${own}/${ph}_eur_${ph}_final_plus_*.position.txt 2>/dev/null)
        n=$(echo "${fits}" | grep -c .)
        echo "########## ${ph}: the other disease's positions added one at a time to ${fin##*/} (${n} fits) ##########"
        for f in ${fits}
            do
                awk -F'\t' -v n=${n} 'NR==FNR {if (FNR > 1) own[$1] = 1; next}
                    FNR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    !($c["AA_ID"] in own) {id = $c["AA_ID"]; p = $c["P_ADD"]; d = $c["DOF_ADD"]; next}
                    $c["P_ADD"] != "NA" && $c["P_ADD"] + 0 > w {w = $c["P_ADD"] + 0; wid = $c["AA_ID"]}
                    END {printf "  + %-22s dof=%-2s P_ADD=%-10.3g %-14s %-16s | weakest own position %s P_ADD=%.3g%s\n",
                                id, d, p, (p != "NA" && p + 0 < 5e-8 ? "< 5e-8: ADDS" : ">= 5e-8"),
                                (p != "NA" && p + 0 < 0.05 / n ? "< Bonferroni" : ""), wid, w, (w >= 5e-8 ? " <- now fails 5e-8" : "")}' ${fin} ${f}
            done
        echo
    done

```

*12c.* Residue cross-tables of the position pairs (`hla_position_pair_haplotypes.R`): do the pairs mark the same
haplotypes?

```bash

own=${pcond}/own_list
MEM=8000
for ph in cd uc
    do
        prs=$([ $ph = cd ] && echo "DQB1_37,DQB1_57 B_114,B_116" || echo "DQB1_37,DQB1_57 DRB1_37,DRB1_11 DRB1_37,DRB1_47 DRB1_37,DRB1_70")
        bsub -J"hla_pair_haplotypes_${ph}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_pair_haplotypes_${ph}.stdout \
             -e ${plogs}/hla_pair_haplotypes_${ph}.stderr \
             "# singularity exec iibdgc_postprocess_10_singularity.sif && \
              Rscript ${scripts}/hla_position_pair_haplotypes.R ${fm}/data/hla_all_datasets_hg19_${ph}_eur.bgl.phased.vcf.gz \
                  ${own}/${ph}_pair_haplotypes ${prs}"
    done

grep -h -E "Successfully completed|Exited with" ${plogs}/hla_pair_haplotypes_{cd,uc}.stdout
for ph in cd uc; do echo "## ${ph}"; sed -n '/^##########/,/^$/p' ${plogs}/hla_pair_haplotypes_${ph}.stdout; grep -h -e "marker(s)" -e "Error" ${plogs}/hla_pair_haplotypes_${ph}.stderr; done

```

*12d.* The same fits with the joint haplotype model on its own samples (`HAPLO=1`), to tell a sample effect from a
model effect:

```bash

own=${pcond}/own_list
mkdir -p ${own}/haplo
MEM=32000
for lst in ${own}/{cd,uc}_final_plus_*.txt
    do
        b=${lst##*/}; ph=${b%%_*}; t=${b#${ph}_final_plus_}; t=${t%.txt}
        echo "${ph} + ${t}: $(( $(wc -l < ${lst}) - 1 )) positions"
        FM=${fm} OUT_DIR=${own}/haplo POSITIONS_FILE=${lst} SKIP_PAIRS=1 HAPLO=1 \
        bsub -J"hla_loo_plus_haplo_${ph}_${t}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_loo_plus_haplo_${ph}_${t}.stdout \
             -e ${plogs}/hla_loo_plus_haplo_${ph}_${t}.stderr \
             bash -l ${scripts}/hla_joint_additive_loo.sh ${ph} eur 5e-8 ${pcond}
    done

```

```bash

own=${pcond}/own_list
grep -h -E "Successfully completed|Exited with" ${plogs}/hla_loo_plus_haplo_*.stdout | sort | uniq -c
for ph in cd uc
    do
        fin=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt | tail -1)
        echo "########## ${ph}: added position - P_ADD (all) | P_ADD on S | P_HAPLO on S ##########"
        for f in ${own}/haplo/${ph}_eur_${ph}_final_plus_*.position.txt
            do
                m=${f%.position.txt}.model.txt
                awk -F'\t' 'NR==FNR {if (FNR > 1) own[$1] = 1; next}
                    FNR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    !($c["AA_ID"] in own) {id = $c["AA_ID"]; pa = $c["P_ADD"]; ps = $c["P_ADD_HAPLO_SAMPLES"]; ph = $c["P_HAPLO"]; next}
                    $c["P_ADD_HAPLO_SAMPLES"] != "NA" && $c["P_ADD_HAPLO_SAMPLES"] + 0 > w {w = $c["P_ADD_HAPLO_SAMPLES"] + 0; wid = $c["AA_ID"]}
                    END {printf "  + %-22s %-10.3g | %-10.3g | %-10.3g | weakest own on S %s %.3g\n", id, pa, ps, ph, wid, w}' ${fin} ${f}
                awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
                    {printf "      S = %s used, %s dropped by MAF (%.0f%%), %s haplotypes; haplotype vs additive P=%s\n",
                            $c["N_USED_HAPLO"], $c["N_DROPPED_MAF"], 100 * $c["N_DROPPED_MAF"] / ($c["N_USED_HAPLO"] + $c["N_DROPPED_MAF"]),
                            $c["N_HAPLO"], $c["P_INTERACTION"]}' ${m}
            done
        echo
    done

```

### 13b. The final models' joint haplotypes as classical HLA alleles

The joint haplotype of each final model (`hla_joint_haplotype_assoc.sh`), mapped to 2-field classical alleles with the
HLA-TAPAS amino acid dictionary (`data/HLA_DICTIONARY_AA.hg19.imgt3320.AA_tf.in_ref.rds`, `hla_haplotypes_to_alleles.R`):

```bash

own=${pcond}/own_list
for ph in cd uc
    do
        fin=$(ls -v ${own}/${ph}_final_p5e-8_it*.txt | tail -1)
        awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) if ($i=="AA_ID") c=i; next} {print $c}' ${fin} > ${own}/${ph}_final.aa_ids
        echo "${ph}: $(basename ${fin}), $(wc -l < ${own}/${ph}_final.aa_ids) positions"; cat ${own}/${ph}_final.aa_ids
        MEM=24000
        FM=${fm} OUT_DIR=${own} AA_IDS_FILE=${own}/${ph}_final.aa_ids \
        bsub -J"hla_joint_haplo_final_${ph}" -q normal \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_joint_haplo_final_${ph}.stdout \
             -e ${plogs}/hla_joint_haplo_final_${ph}.stderr \
             bash -l ${scripts}/hla_joint_haplotype_assoc.sh ${ph} eur
        MEM=8000
        bsub -J"hla_haplo_alleles_final_${ph}" -q normal -w "done(hla_joint_haplo_final_${ph})" \
             -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
             -o ${plogs}/hla_haplo_alleles_final_${ph}.stdout \
             -e ${plogs}/hla_haplo_alleles_final_${ph}.stderr \
             "# singularity exec iibdgc_postprocess_10_singularity.sif && \
              Rscript ${scripts}/hla_haplotypes_to_alleles.R ${own}/${ph}_eur_joint_haplo_${ph}_final.haplo.txt - \
                  ${scripts}/../data/HLA_DICTIONARY_AA.hg19.imgt3320.AA_tf.in_ref.rds ${own}/${ph}_final_haplotype_alleles \
                  ${fm}/data/hla_all_datasets_hg19_${ph}_eur.bgl.phased.vcf.gz"
    done

grep -h -E "Successfully completed|Exited with" ${plogs}/hla_joint_haplo_final_{cd,uc}.stdout ${plogs}/hla_haplo_alleles_final_{cd,uc}.stdout
for ph in cd uc; do echo "## ${ph}"; cut -f6-17 ${own}/${ph}_eur_joint_haplo_${ph}_final.omnibus.txt
    grep -h -e "haplotype(s) of" -e "allele marker" -e "1-field check" -e "NOTE" -e "Error" ${plogs}/hla_haplo_alleles_final_${ph}.stderr
    sed -n '/^haplotype [0-9]*:/,$p' ${plogs}/hla_haplo_alleles_final_${ph}.stdout | head -80; done

```

```bash

own=${pcond}/own_list
for ph in cd uc
    do
        echo "## ${ph}"
        awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
            $c["N_ALLELES"]>0 && $c["FREQ_ALLELES"]!="NA" && $c["FREQ_ALLELES"]+1e-6 < $c["FREQ"] {
                print "NOTE: haplotype " $c["HAPLO_ROW"], $c["GENE"], $c["RESIDUES"], "FREQ " $c["FREQ"], "alleles " $c["FREQ_ALLELES"], "OR " $c["OR"], "P " $c["PVALUE"]}' \
            ${own}/${ph}_final_haplotype_alleles.tsv
        awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
            $c["OR"]!="NA" && $c["OR"]!="" && $c["OR"]+0 < 1 && $c["PVALUE"]!="NA" && $c["PVALUE"]+0 < 5e-8 {
                print "protective: haplotype " $c["HAPLO_ROW"], "FREQ " $c["FREQ"], "OR " $c["OR"], "P " $c["PVALUE"], $c["GENE"], $c["RESIDUES"], substr($c["ALLELES"], 1, 80)}' \
            ${own}/${ph}_final_haplotype_alleles.tsv
    done

```

### 13d. Haplotype results table

`hla_haplotype_results_table.R`: one row per haplotype. Per gene, the allele is named from its compatible alleles: one
allele, or the top one with >= 0.9 of the set's frequency; the top two together >= 0.9 ("a or b"); the top one >= 0.5
("mostly a"); otherwise residues only:

```bash

own=${pcond}/own_list
MEM=2000
bsub -J"hla_haplotype_results_table" -q normal \
     -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
     -oo ${plogs}/hla_haplotype_results_table.stdout \
     -eo ${plogs}/hla_haplotype_results_table.stderr \
     "# singularity exec iibdgc_postprocess_10_singularity.sif && \
      Rscript ${scripts}/hla_haplotype_results_table.R ${own} cd,uc ${own}/final_haplotype_results_table"

grep -E "Successfully completed|Exited with" ${plogs}/hla_haplotype_results_table.stdout | tail -1
grep -h -e "haplotypes" -e "written:" -e "Error" ${plogs}/hla_haplotype_results_table.stderr
cat ${own}/final_haplotype_results_table.footnote.txt
awk -F'\t' 'NR==1 || $9=="yes" || $3=="reference" {print $1, $2, $3, $4, $5, $6, $7, $8, $10}' OFS='\t' ${own}/final_haplotype_results_table.tsv | head -60

```
