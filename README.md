# IIBDGC_GWAS_HLA_2026: HLA imputation and amino acid fine-mapping for the IIBDGC GWAS

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Author:** Laura Fachal, Wellcome Sanger Institute ([ORCID](https://orcid.org/0000-0002-7256-9752)).
HIBAG imputation and merging scripts adapted from original scripts by Qian Zhang (marked in each script).

- `README.md` (this file): steps 1-8, classical HLA allele imputation (HIBAG), amino acid imputation (HLA-TAPAS),
  merging and the stepwise conditional analysis of classical alleles.
- [`hla_fine_mapping_README.md`](hla_fine_mapping_README.md): step 9, amino acid fine-mapping (stepwise conditional
  omnibus tests, final models, haplotype and sensitivity analyses).
- `scripts/`: the scripts both files call; `scripts/config.sh` holds the study lists and paths.
- `plots/`: final figures (Figure 1 panel f pocket plot and its `.rds`, read by `plot_figure_1.R` in
  IIBDGC_GWAS_2026; variance-explained scatters; classical allele plots; HIBAG European vs Broad models).
- `data/`, `reference_domains/`: HLA-TAPAS amino acid dictionary (IMGT 3.32) and HLA protein domain coordinates.

### Software environment

- R scripts: the IIBDGC container `iibdgc_postprocess_10_singularity.sif` (https://zenodo.org/records/20560488).
  Some steps were run with later builds of the same environment; packages missing from the container (e.g.
  `ggbreak`) can be installed from CRAN. `module load` lines are replaced by a pointer to the container; in the
  driver scripts set `MOD_POSTPROC` / `MOD_SINGULARITY` to your own modules (or leave them unset inside the container).
- HLA-TAPAS (SNP2HLA, HLAassoc omnibus tests): a Singularity image of HLA-TAPAS
  (https://github.com/immunogenomics/HLA-TAPAS), set as `SIF=/path/to/hla-tapas.sif` in the driver scripts.
- HIBAG (https://hibag.s3.amazonaws.com/index.html) with its published pre-fit models.

### Related repositories

- IIBDGC GWAS pipeline: [andersonlab/IIBDGC_GWAS_2026](https://github.com/andersonlab/IIBDGC_GWAS_2026)
- UK Biobank analyses: [andersonlab/UKBB_IIBDGC_GWAS_2026](https://github.com/andersonlab/UKBB_IIBDGC_GWAS_2026)
- Colocalisation pipeline: [andersonlab/snakemake_colocalisation_IIBDGC_GWAS_2026](https://github.com/andersonlab/snakemake_colocalisation_IIBDGC_GWAS_2026)
- Mendelian randomisation: [andersonlab/mendelian_randomization_IIBDGC_GWAS_2026](https://github.com/andersonlab/mendelian_randomization_IIBDGC_GWAS_2026)

### Citation

> Fachal L, et al. (2026). Resolving inflammatory bowel disease risk variants to genes and cell types. medRxiv. https://www.medrxiv.org/content/10.64898/2026.05.13.26352926v3

---

## HLA Imputation Pipeline (HIBAG)

> **Note:** this README is the working record of the analysis (commands as run, with results and notes
> kept as they were written). Cluster paths are replaced by `/path/to/...`; scripts of earlier versions
> and housekeeping steps that are not in this public repo are marked `(not in the public repo)`.

HLA imputation for IIBDGC GWAS data, based on [HIBAG](https://hibag.s3.amazonaws.com/index.html), with an additional HLA-TAPAS (SNP2HLA) imputation and merge step.
This pipeline has been adapted from Qian Zhang's original scripts

## Overview

For each dataset/ancestry, classical HLA alleles are called with HIBAG (steps 1-4), and amino-acid-level imputation is run separately via HLA-TAPAS/SNP2HLA (step 5). Both sets of results are merged (step 6), then a stepwise conditional analysis identifies independent signals (step 7) and results are plotted (step 8).

The amino acid fine-mapping is a separate document, [`hla_fine_mapping_README.md`](hla_fine_mapping_README.md) (step 9). It starts from the cross-study merge of the HLA-TAPAS output in steps 5.3 and 5.4:

```
steps 1-2  extract, liftover            (studies_all)
step 3     reference models
step 4     HIBAG classical alleles  ->  step 6 merge  ->  step 7 stepwise (alleles)  ->  step 8 plots
step 5     HLA-TAPAS, per study     ->  step 6 merge (amino acid dosages)
           5.3 / 5.4 merge across studies  ->  step 9: hla_fine_mapping_README.md
```

What crosses from this file to the fine-mapping one:

| file | written by | read by |
|---|---|---|
| `HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.bgl.phased.vcf.gz` | 5.3 | fine-mapping 0.4 (subset per phenotype) |
| `HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}.{bed,bim,fam}` | 5.4 | fine-mapping 0.4 (subset per phenotype) |
| `HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}.fam` | 5.4 | `create_pheno_cov_files_for_fine_mapping_with_array.R` (fine-mapping 0.3) |
| `scripts/config.sh` | - | both: `path_gwas`, `studies`, `studies_all`, `anc_samples` |

Study lists live only in [`scripts/config.sh`](scripts/config.sh): `studies_all` for steps 1-2, `studies` (the same less `niddk_old_gwas`, which is extracted but not used) from step 4 on, including the fine-mapping.

## Contents

1. [Prepare data for HLA imputation](#1-prepare-data-for-hla-imputation)
2. [Liftover: hg38 -> hg19 (hg38 -> hg18 for australia_omniexome)](#2-liftover-hg38---hg19-hg38---hg18-for-australia_omniexome)
3. [Download reference data for HLA imputation](#3-download-reference-data-for-hla-imputation)
4. [Perform imputation with HIBAG](#4-perform-imputation-with-hibag)
5. [Perform imputation with HLA-TAPAS](#5-perform-imputation-with-hla-tapas)
   - [5.3 Merge the HLA-TAPAS results across studies](#53-merge-the-hla-tapas-results-across-studies)
   - [5.4 Merge the PLINK files across studies](#54-merge-the-plink-files-across-studies)
6. [Merge imputed results](#6-merge-imputed-results)
7. [Run the forward stepwise conditional analysis for 4-digit classical alleles](#7-run-the-forward-stepwise-conditional-analysis-for-4-digit-classical-alleles)
8. [Plot the results](#8-plot-the-results)
9. [Amino acid fine-mapping](#9-amino-acid-fine-mapping) - a map of [`hla_fine_mapping_README.md`](hla_fine_mapping_README.md)

## Working directory

```bash

# singularity exec iibdgc_postprocess_10_singularity.sif

source ~/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh   # path_gwas, studies, studies_all, anc_samples
cd ${path_gwas}

# steps 1-2 loop over ${studies_all[@]} (with niddk_old_gwas); step 4 on over ${studies[@]} (without) - see scripts/config.sh

ancestry=(eur noneur)

```



## 1. Prepare data for HLA imputation

Extract variants from the MHC region (chr6:28,510,120-33,480,577, GRCh38 — see [NCBI MHC region reference](https://www.ncbi.nlm.nih.gov/grc/human/regions/MHC?asm=GRCh38)).

```bash

mkdir -p ${path_gwas}HLA/data/
mkdir -p ${path_gwas}HLA/result/log

MEM=500

for dataset in ${studies_all[@]}
do
	for anc in ${ancestry[@]}
	do
		bsub -J"hla" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}pre_imputation/QC/${dataset}/logs/stderr_hla_impute_1_${dataset}_${anc} \
		-o ${path_gwas}pre_imputation/QC/${dataset}/logs/stdout_hla_impute_1_${dataset}_${anc} \
		"plink2 --bfile ${path_gwas}pre_imputation/QC/${dataset}/${dataset}_postqc_lifted_hg38_nomonom_RefAlt_posstrandaligned_updated_TOPMed_flip2_freqCheck_noflagged_${anc}_nomonom \
		--chr 6 --from-bp 28510120 --to-bp 33480577 \
		--make-bed --out ${path_gwas}HLA/data/hla_${dataset}_hg38_${anc}"
	done
done

for dataset in ${studies_all[@]}
do
	echo ${dataset} && for anc in ${ancestry[@]}
		do echo ${anc} && tail -50 ${path_gwas}pre_imputation/QC/${dataset}/logs/stdout_hla_impute_1_${dataset}_${anc} | grep "Successfully"
	done
done

```

## 2. Liftover: hg38 -> hg19 (hg38 -> hg18 for australia_omniexome)

Per-dataset steps (awk, liftOver, cut, grep, plink) live in [`scripts/liftover.sh`](scripts/liftover.sh), which takes `dataset` and `build` as positional arguments and loops over both ancestries internally. One `bsub` job is submitted per dataset.

Every dataset is lifted to `hg19`, except `australia_omniexome`, which is lifted to `hg18` (its array, HumanOmniExpress, only has an hg18 HIBAG reference — see [step 3](#3-download-reference-data-for-hla-imputation)).

```bash

builds=(hg19 hg18)

for build in ${builds[@]} 
	do mkdir -p ${path_gwas}HLA/data/${build}/logs
done

MEM=1000

for dataset in ${studies_all[@]}
do
	build=hg19
	if [ "${dataset}" == "australia_omniexome" ]; then
		build=hg18
	fi

	bsub -J"hla_liftover_${dataset}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
	-e ${path_gwas}HLA/data/${build}/logs/stderr_hla_liftover_${dataset} \
	-o ${path_gwas}HLA/data/${build}/logs/stdout_hla_liftover_${dataset} \
	bash ~/git/IIBDGC_GWAS_HLA_2026/scripts/liftover.sh ${dataset} ${build}
done

```

## 3. Download reference data for HLA imputation

Array reference panels used per dataset:

| Dataset                        | Array                  |
|---------------------------------|-------------------------|
| gwas1                           | Affymetrix 500K         |
| gwas2                           | Affymetrix 6.0          |
| german_affy6_old_gwas           | Affymetrix 6.0          |
| norway_affy6_old_gwas           | Affymetrix 6.0          |
| all_hce                         | Human Core Exome v12    |
| niddk_old_gwas                  | Illumina 370K           | no hibag trained models
| belgium_inf1_old_gwas           | Illumina 370K           | no hibag trained models
| belgium_inf2_old_gwas           | Illumina 370K           | no hibag trained models
| swedish_uc_old_gwas             | Illumina 370K           | no hibag trained models
| australia_omniexome             | HumanOmniExpress        |
| pittsburgh_gsa                  | HumanOmni1-Quad              |
| spain_gsa                       | Illumina Human610-Quad  |
| prism_nfe_gwas                  | Illumina HumanExome          |
| helmsley_prism_gsa              | Illumina HumanExome          |
| helmsley_xavier_prism_gsa       | Illumina HumanExome          |
| finland_illugwas                | Illumina HumanExome          |
| italy_gsa                       | GSA                     |
| kiel_austria_sibdcs_gsa         | GSA                     |
| netherlands_gsa                 | GSA                     |
| slovenia_gsa                    | GSA                     |
| sweden_gsa                      | GSA                     |
| niddk_broad_gsa                 | GSA                     |
| niddk_feinstein_gsa             | GSA                     |
| basque_gsa                      | GSA                     |
| prism_nfe_gsa                   | GSA                     |
| lithuania_gsa                   | GSA                     |
| belgium_louis_gsa               | GSA                     |
| belgium_franchimont_gsa         | GSA                     |
| belgium_vermeire_gsa            | GSA                     |
| mccauley_gsa                    | GSA                     |
| ccfa_gsa                        | GSA                     |
| cedars_gsa                      | GSA                     |
| bernstein_gsa                   | GSA                     |
| farkkila_gsa                    | GSA                     |
| franchimont_gsa                 | GSA                     |
| franke_gsa                      | GSA                     |
| hyams_protect_gsa               | GSA                     |
| lewis_sparc_gsa                 | GSA                     |
| mccauley_new_gsa                | GSA                     |
| mcgovern_gsa                    | GSA                     |
| moayyedi_imagine_gsa            | GSA                     |
| newberry_share_gsa              | GSA                     |
| niddk_cho_gsa                   | GSA                     |
| niddk_duerr_gsa                 | GSA                     |
| niddk_rioux_gsa                 | GSA                     |
| niddk_silverberg_gsa            | GSA                     |
| palotie_hus_gsa                 | GSA                     |
| pekow_share_gsa                 | GSA                     |
| rioux_igenomed_gsa              | GSA                     |
| sands_msccr_gsa                 | GSA                     |
| stampfer_gsa                    | GSA                     |
| vermeire_gsa                    | GSA                     |
| weersma_gsa                     | GSA                     |
| xavier_prism_gsa                | GSA                     |
| xavier_share_gsa                | GSA                     |

```bash
mkdir -p ${path_gwas}HLA/hibag_ref/

# Affymetrix 500K
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Affy500K-European-HLA2-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Affy500K-Broad-HLA2-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Affy500K-European-HLA4-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Affy500K-Broad-HLA4-hg19.RData

# Affymetrix 6.0
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/AffySNPv6-European-HLA2-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/AffySNPv6-Broad-HLA2-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/AffySNPv6-European-HLA4-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/AffySNPv6-Broad-HLA4-hg19.RData

# Illumina HumanCoreExome
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanCoreExome-European-HLA2-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanCoreExome-European-HLA4-hg19.RData
# there is no HumanCoreExome Broad 2D pre-fit model
# wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanCoreExome-Broad-HLA2-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanCoreExome-Broad-HLA4-hg19.RData

# Illumina HumanOmniExpress
# there is no European|Broad 2D pre-fit model; all models in build 36/hg18
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanOmniExpress-European-HLA4-hg18.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanOmniExpress-Broad-HLA4-hg18.RData

# Illumina HumanOmni1-Quad 
# there is no European|Broad 2D pre-fit model
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Omni1_Quad-European-HLA4-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Omni1_Quad-Broad-HLA4-hg19.RData

# Illumina Human610-Quad
# there is no European|Broad 2D pre-fit model
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Human610-European-HLA4-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/Human610-Broad-HLA4-hg19.RData

# Illumina HumanExome
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanExome12-European-HLA2-hg19.RData
# wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/Models_HLARES/HumanExome12-Broad-HLA2-hg19.RData - cannot be retrieved
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanExome12-European-HLA4-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/HumanExome12-Broad-HLA4-hg19.RData

# Illumina Infinium Global Screening Array 
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/InfiniumGlobal-European-HLA4-hg19.RData
wget -P${path_gwas}HLA/hibag_ref/ https://hibag.s3.amazonaws.com/download/HLARES/InfiniumGlobal-Broad-HLA4-hg19.RData

```

## 4. Perform imputation with HIBAG

```bash

mkdir -p ${path_gwas}HLA/result/imp
mkdir -p ${path_gwas}HLA/result/model
mkdir -p ${path_gwas}HLA/result/log

# singularity exec iibdgc_postprocess_10_singularity.sif

# niddk_old_gwas is not imputed; on the three *_old_gwas studies once listed here as excluded, see the NOTE in scripts/config.sh
source ~/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh   # path_gwas, studies, studies_all, anc_samples

anc_refs=("European" "Broad")
anc_samples=("eur" "noneur")
hla_ids=("A" "B" "C" "DRB1" "DQA1" "DQB1" "DPB1")
digits=(2 4)

## test with:
# echo  ${dataset} ${anc_sample} ${anc_ref} ${i} ${j}
# australia_omniexome eur European 4 B


for dataset in ${studies[@]}
do
	MEM=5000
	if [ "${dataset}" == "all_hce" ]; then
		MEM=15000
	fi

	build=hg19
	if [ "${dataset}" == "australia_omniexome" ]; then
		build=hg18
	fi

	for anc_ref in ${anc_refs[@]}
	do
        	for i in ${digits[@]}
        	do
                	for anc_sample in ${anc_samples[@]}
                	do
                        	for j in ${hla_ids[@]}
                        	do
                                	bsub -J HLA_IMP_${dataset}_${anc_ref}_${anc_sample}_${i}_${j} -q normal -o ${path_gwas}HLA/result/log/${dataset}_${anc_ref}_${anc_sample}_${i}_${j}.log -e ${path_gwas}HLA/result/log/${dataset}_${anc_ref}_${anc_sample}_${i}_${j}.err -W 10:00 -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_imp.R ${dataset} ${anc_sample} ${anc_ref} ${i} ${j} ${build}
                        	done
                	done
        	done
	done
done

# Inspect outputs:
rm ~/tmp.txt

for dataset in ${studies[@]}
do
	echo ${dataset} >> ~/tmp.txt && for anc_ref in ${anc_refs[@]}
		do
				echo ${anc_ref} >> ~/tmp.txt && for i in ${digits[@]}
				do
						echo ${i} >> ~/tmp.txt && for anc_sample in ${anc_samples[@]}
						do
							echo ${anc_sample} >> ~/tmp.txt &&  
									ls -la ${path_gwas}HLA/result/model/${dataset}_${anc_ref}_${i}_*_${anc_sample}.rds | wc -l >> ~/tmp.txt
								done
						done
				done
		done
	done
```


## 5. Perform imputation with HLA-TAPAS

```bash

path_gwas="/path/to/ibdgwas/IIBDGC/"
mkdir -p ${path_gwas}HLA/HLA_TAPAS/imp/log
mkdir -p ${path_gwas}HLA/data/rsID/


cd ${path_gwas}/HLA/HLA_TAPAS/
git clone https://github.com/immunogenomics/HLA-TAPAS.git
chmod +x HLA-TAPAS/dependency/plink


# 5.1. Update variant ID to rsID

source ~/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh   # path_gwas, studies, studies_all, anc_samples


# singularity exec iibdgc_postprocess_10_singularity.sif

MEM=4000

for anc_sample in "eur" "noneur"
do
	for dataset in ${studies[@]}
	do
		bsub -J"hla_merge_${anc_ref}_${digit}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/stderr_hla_rsid_${anc_sample}_${dataset} \
		-o ${path_gwas}HLA/result/log/stdout_hla_rsid_${anc_sample}_${dataset} \
		Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/update_var_id.R ${anc_sample} ${dataset}
	done
done

for anc_sample in "eur" "noneur"
do
	for dataset in ${studies[@]}
	do 
		echo ${anc_sample} ${dataset} && ls -la ${path_gwas}HLA/data/hla_${dataset}_hg19_${anc_sample}_varid.map
	done
done





MEM=800

for anc_sample in "eur" "noneur"
do
	for dataset in ${studies[@]}
	do
		bsub -J"hla_merge_${anc_ref}_${digit}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/stderr_hla_rsid_2_${anc_sample}_${dataset} \
		-o ${path_gwas}HLA/result/log/stdout_hla_rsid_2_${anc_sample}_${dataset} \
		plink --bfile ${path_gwas}HLA/data/hla_${dataset}_hg19_${anc_sample} \
		--update-name ${path_gwas}HLA/data/hla_${dataset}_hg19_${anc_sample}_varid.map \
		--make-bed --out ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}
	done
done

for anc_sample in "eur" "noneur"
do
	for dataset in ${studies[@]}
	do
		echo ${anc_sample} ${dataset} && ls -la ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}.bim
	done
done


# 5.2. Split large datasets in chunks of 5000 participants

anc_samples=("eur" "noneur")

anc_sample=eur
for dataset in all_hce kiel_austria_sibdcs_gsa
do
	split -l 5000 --numeric-suffixes=1 --suffix-length=0 --additional-suffix=.txt ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}.fam ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_
done


for((i=1;i<5;i++))
do
        i_new=$i
        if [ $i -lt 10 ];then
                i_new="0"$i
        fi
        plink --noweb --bfile ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample} --keep ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_${i_new}.txt --make-bed --out ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_${i}
done

# singularity exec iibdgc_postprocess_10_singularity.sif

anc_samples=("eur" "noneur")

source ~/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh   # path_gwas, studies, studies_all, anc_samples

declare -A split_ranges
for dataset in all_hce kiel_austria_sibdcs_gsa
do
      files=(${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_eur_*.txt)
      split_ranges[$dataset]="1-${#files[@]}"
done

declare -p split_ranges
# declare -A split_ranges=([kiel_austria_sibdcs_gsa]="1-3" [all_hce]="1-5" )

MEM=32000
for dataset in ${studies[@]}
do
      if [ -n "${split_ranges[$dataset]}" ]; then
              for anc_sample in eur
                      do
                      bsub -J HLA_TAPAS_${anc_sample}[${split_ranges[$dataset]}] -n 16 -q normal \
                      -o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}%I.stdout \
                      -e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}%I.stderr \
                      -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                      "bash ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_tapas.sh ${anc_sample} ${dataset}"
              done

              for anc_sample in noneur
                      do
                      bsub -J HLA_TAPAS_${anc_sample} -n 16 -q normal \
                      -o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}.stdou \
                      -e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}.stderr \
                      -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                      bash ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_tapas.sh ${anc_sample} ${dataset}
              done
      else
              for anc_sample in ${anc_samples[@]}
                      do
                      bsub -J HLA_TAPAS_${anc_sample} -n 16 -q normal \
                      -o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}.stdou \
                      -e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}.stderr \
                      -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
                      bash ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_tapas.sh ${anc_sample} ${dataset}
              done
      fi
done


for dataset in ${studies[@]}
do
      if [ -n "${split_ranges[$dataset]}" ]; then
            for anc_sample in eur
                do 
					for i in {1..5}
						do ls -la ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}${i}.stderr && ls -la ${path_gwas}/HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_${i}.bgl.phased.vcf.log
					done
 			done

            for anc_sample in noneur
					do ls -la ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}.stderr && ls -la ${path_gwas}/HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.log
            done
      else
            for anc_sample in ${anc_samples[@]}
                    do ls -la ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}.stderr && ls -la ${path_gwas}/HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.log
			done
	      fi
done

# monitor job progress, e.g.:
# ls -la ${path_gwas}HLA/HLA_TAPAS/imp/log/HLA_TAPAS_*.stderr

# merge the results for the split datasets

anc_sample=eur
for dataset in all_hce kiel_austria_sibdcs_gsa
do
	range_start=${split_ranges[$dataset]%-*}
	range_end=${split_ranges[$dataset]#*-}
	for((i=range_start;i<=range_end;i++))
		do
		echo ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_${i}.bgl.phased.vcf.gz >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.filelist
		bcftools index ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_${i}.bgl.phased.vcf.gz
	done

	MEM=80000

	bsub -J HLA_TAPAS_${dataset}_merge -q normal \
	-o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${dataset}_merge.stdout \
	-e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${dataset}_merge.stderr \
	-M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
	"bcftools merge -l ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.filelist \
	-Oz -o ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz"
done



for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
	do 
		echo $dataset $anc_sample && ls -la ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz
	done
done

# remove intermediate files:
for dataset in all_hce kiel_austria_sibdcs_gsa
do
	anc_sample=eur
	range_start=${split_ranges[$dataset]%-*}
	range_end=${split_ranges[$dataset]#*-}
	for((i=range_start;i<=range_end;i++))
		do rm  ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_${i}.bgl.phased.vcf.gz
	done
done


# Index all results:

MEM=300
for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
		bsub -J get_varList -q normal \
		-o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_index.stdout \
		-e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_index.stderr \
		-M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
		"bcftools index ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz"
	done
done



for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
	do 
		echo $dataset $anc_sample && tail -100  ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_index.stdout | grep "Successfully" && \
		ls -la ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz.csi && echo ""
done
done

# Get Amino Acid list and HLA lists

MEM=800
for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
		bsub -J get_varList -q normal \
		-o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_varlist_1.stdou \
		-e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_varlist_1.stderr \
		-M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
		"bcftools query -f '%ID\n' ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz | grep "AA_" > ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA.id.list
		bcftools query -f '%ID\n' ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz | grep "HLA_" > ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_HLA.id.list"
	done
done

for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
			echo $dataset $anc_sample && ls -la ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA.id.list && ls -la ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_HLA.id.list
	done
done

# Subset Amino Acid list

MEM=500
for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
		bsub -J get_varList -q normal \
		-o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_varlist_2.stdou \
		-e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_varlist_2.stderr \
		-M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
		"bcftools view -i 'ID=@${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA.id.list' \
		${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz -Oz -o \
		${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased_aa.vcf.gz"
	done
done

for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
			echo $dataset $anc_sample && ls -la ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased_aa.vcf.gz
	done
done

# Retrieve the Amino Acid dosages

## create an empty file with sample IDs to the file:
for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
		{ printf "VAR"; printf "\t%s", $(bcftools query -l ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased_aa.vcf.gz | tr '\n' '\t'); printf "\n"; } > ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA_dosage.tsv
	done
done

MEM=400
for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
		bsub -J get_varList -q normal \
		-o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_varlist_2.stdout \
		-e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_${anc_sample}_${dataset}_varlist_2.stderr \
		-M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
		"bcftools query -f '%ID[\t%DS]\n' \
		${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased_aa.vcf.gz >> \
		${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA_dosage.tsv"
	done
done

for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
			echo $dataset $anc_sample && ls -la ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA_dosage.tsv && gzip -f ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA_dosage.tsv

	done
done

for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do  ls -la  ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_AA_dosage.tsv.gz
	done
done

# format Amino Acid

# singularity exec iibdgc_postprocess_10_singularity.sif


MEM=3000
for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
		    bsub -J HLA_IMP_${dataset}_${anc_ref}_${anc_sample}_${i}_${j} -q normal \
			-o ${path_gwas}HLA/result/log/HLA_TAPAS_${anc_sample}_${dataset}_AA_format.stdout \
			-e ${path_gwas}HLA/result/log/HLA_TAPAS_${anc_sample}_${dataset}_AA_format.stderr \
			-M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
			"Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/format_AA.R ${dataset} ${anc_sample}"
	done
done

for dataset in ${studies[@]}
do
	for anc_sample in ${anc_samples[@]}
		do
			echo $dataset $anc_sample && ls -la ${path_gwas}HLA/result/imp/${dataset}_AA_dosageSNP2HLA_${anc_sample}.csv
	done
done

```


### 5.3 Merge the HLA-TAPAS results across studies

One phased VCF per ancestry over every study and the BioResource,
`HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.bgl.phased.vcf.gz` - the input of the
amino acid fine-mapping (`hla_fine_mapping_README.md`, 0.4). This was section 0.1 of that
file. The file lists are built with `>>`, so they are emptied first: run twice, it would
otherwise list every study twice.

```bash

source ~/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh   # path_gwas, studies, anc_samples


# singularity exec iibdgc_postprocess_10_singularity.sif


# the lists are appended to below: start them empty
for anc_sample in ${anc_samples[@]}
    do
        rm -f ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.filelist
    done

for anc_sample in ${anc_samples[@]}
	do
        for dataset in ${studies[@]}
        do
            echo ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}.bgl.phased.vcf.gz >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.filelist
    done
done


## add the bioresource samples:
for anc_sample in ${anc_samples[@]}
	do
        echo /path/to/ibdgwas_bioresource/HLA/Aug24/HLA_TAPAS/imp/hla_hg19_${anc_sample}.bgl.phased.vcf.gz >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.filelist
    done


## merge:
for anc_sample in ${anc_samples[@]}
	do
        MEM=500

        bsub -J HLA_TAPAS_${dataset}_merge -q normal \
        -o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_all_datasets_${anc_sample}_merge.stdout \
        -e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_all_datasets_${anc_sample}_merge.stderr \
        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
        "bcftools merge -l ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.filelist \
        -Oz -o ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.bgl.phased.vcf.gz"
    done

grep -L "Successfully" ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_all_datasets_${anc_sample}_merge.stdout

## index:
for anc_sample in ${anc_samples[@]}
	do
        MEM=500

        bsub -J HLA_TAPAS_${dataset}_merge -q normal \
        -o ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_all_datasets_${anc_sample}_index.stdout \
        -e ${path_gwas}/HLA/HLA_TAPAS/imp/log/HLA_TAPAS_all_datasets_${anc_sample}_index.stderr \
        -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" \
        "bcftools index ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}.bgl.phased.vcf.gz"
    done

```

### 5.4 Merge the PLINK files across studies

`HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}.{bed,bim,fam}`, the merged genotypes the
fine-mapping subsets per phenotype (`hla_fine_mapping_README.md`, 0.4). This was section 0.2
of that file.


```bash

source ~/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh   # path_gwas, studies, anc_samples

# singularity exec iibdgc_postprocess_10_singularity.sif


for anc_sample in ${anc_samples[@]}
	do
        for dataset in ${studies[@]}
        do
            echo ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}.bed ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}.bim ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}.fam >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_tmp.filelist
    done
done

## add BioResource

## add the bioresource samples:
for anc_sample in ${anc_samples[@]}
	do
        echo /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}.bed /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}.bim /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}.fam >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_tmp.filelist
    done


# remove first study from file
for anc_sample in ${anc_samples[@]}
	do  
        tail -n +2 ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_tmp.filelist > ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink.filelist
    done
rm  ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_*_plink_tmp.filelist



MEM=8000
for anc_sample in ${anc_samples[@]}
do
		bsub -J"hla_merge" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/hla_plink_merge_${anc_sample}_all_datasets.stderr \
		-o ${path_gwas}HLA/result/log/hla_plink_merge_${anc_sample}_all_datasets.stdout \
		plink --bfile ${path_gwas}HLA/data/hla_all_hce_hg19_${anc_sample} \
		--merge-list ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink.filelist \
        --remove ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}_variants_to_exclude \
		--make-bed --out ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}
done


# a first pass of the merge identified a couple of problematic sites, rename and exclude:
# hla_all_datasets_hg19_eur-merge.missnp
# hla_all_datasets_hg19_noneur-merge.missnp

for anc_sample in ${anc_samples[@]}
do
mv ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}-merge.missnp ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}_variants_to_exclude
done

MEM=2000
for anc_sample in ${anc_samples[@]}
	do
        for dataset in ${studies[@]}
        do
        bsub -J"hla_merge" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/hla_plink_clean_${anc_sample}_${dataset}.stderr \
		-o ${path_gwas}HLA/result/log/hla_plink_clean_${anc_sample}_${dataset}.stdout \
		"plink --bfile ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample} \
        --exclude ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}_variants_to_exclude \
		--make-bed --out ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_clean"
    done
done

# do the same with bioresource
for anc_sample in ${anc_samples[@]}
	do
        bsub -J"hla_merge" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
                -e ${path_gwas}HLA/result/log/hla_plink_clean_${anc_sample}_${dataset}.stderr \
                -o ${path_gwas}HLA/result/log/hla_plink_clean_${anc_sample}_${dataset}.stdout \
                "plink --bfile /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample} \
                --exclude ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}_variants_to_exclude \
                --make-bed --out /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}_clean"
    done


grep -L "Successfully" ${path_gwas}HLA/result/log/hla_plink_clean_*.stdout 
# all OK


# re-create the merge file:

for anc_sample in ${anc_samples[@]}
	do
        for dataset in ${studies[@]}
        do
            echo ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_clean.bed ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_clean.bim ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_clean.fam >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_tmp.filelist
    done
done

## add the bioresource samples:
for anc_sample in ${anc_samples[@]}
	do
        echo /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}_clean.bed /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}_clean.bim /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}_clean.fam >> ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_tmp.filelist
    done


# remove first study from file
for anc_sample in ${anc_samples[@]}
	do  
        tail -n +2 ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_tmp.filelist > ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_clean.filelist
    done
rm  ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_*_plink_tmp.filelist


# merge again:

MEM=8000
for anc_sample in ${anc_samples[@]}
do
		bsub -J"hla_merge" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/hla_plink_merge_${anc_sample}_all_datasets.stderr \
		-o ${path_gwas}HLA/result/log/hla_plink_merge_${anc_sample}_all_datasets.stdout \
		plink --bfile ${path_gwas}HLA/data/rsID/hla_all_hce_hg19_${anc_sample}_clean \
		--merge-list ${path_gwas}HLA/HLA_TAPAS/imp/hla_all_datasets_hg19_${anc_sample}_plink_clean.filelist \
        --allow-no-sex \
		--make-bed --out ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}
done

for anc_sample in ${anc_samples[@]}
do
ls -la ${path_gwas}HLA/data/rsID/hla_all_datasets_hg19_${anc_sample}.*
done

## remove intermediate files:

for anc_sample in ${anc_samples[@]}
	do
        for dataset in ${studies[@]}
        do
            rm ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_clean.*
        done
    done

rm /path/to/ibdgwas_bioresource/HLA/Aug24/data/rsID/hla_hg19_${anc_sample}_clean.*

```


## 6. Merge imputed results


```bash

MEM=2000

for anc_ref in "European" "Broad"
do
	for digit in 2 4
	do
		bsub -J"hla_merge_${anc_ref}_${digit}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/stderr_hla_merge_${anc_ref}_${digit} \
		-o ${path_gwas}HLA/result/log/stdout_hla_merge_${anc_ref}_${digit} \
		Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_merge.R "${anc_ref}" ${digit}
	done
done


MEM=15000

for anc_ref in "European" "Broad"
do
	for digit in 2 4
	do
		bsub -J"hla_merge_aa_${anc_ref}_${digit}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
		-e ${path_gwas}HLA/result/log/stderr_hla_aa_merge_${anc_ref}_${digit} \
		-o ${path_gwas}HLA/result/log/stdout_hla_aa_merge_${anc_ref}_${digit} \
		Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_aa_merge.R "${anc_ref}" ${digit}
	done
done




```

Best-guess HIBAG genotypes are merged without a posterior-probability threshold, and the European
models are used downstream. Both choices come from `scripts/hla_alleles_compare_imputation_European_vs_Broad.R`
(4-digit calls, per array):

* **European vs Broad models.** The European models gave marginally higher mean posteriors on every
  array (0.898-0.932, against 0.887-0.927 for Broad).
* **Posterior >= 0.5 filter - tested, not used.** `hla_merge_prob_0.5.R`, `hla_merge_prob_0.5_bioresource.R`
  and the matching `hla_independent_signals_stepwise_prob_0.5.R` (now in `scripts/deprecated/` (not in the public repo)) kept only
  calls with posterior >= 0.5. This was a test only; the final analysis does not use it. For reference,
  93.1-96.7% of calls per array pass the threshold with the European models.
* **Illumina HumanExome excluded.** It is the exception (mean posterior 0.41, 27.5% of calls >= 0.5), so
  its four datasets (1.7% of individuals) are left out of the HLA analyses rather than filtered.

## 7. Run the forward stepwise conditional analysis for 4-digit classical alleles

Only round 1 of this analysis - the unconditional scan of every allele - is used downstream (step 8). The conditional rounds and the joint model are kept as written, but independent signals are now defined by the amino acid fine-mapping (step 9).

This replaces the previous multi-job manual process of submitting `hla_association.R`, `hla_metaanalysis.R`, `hla_independent_signals.R` and `hla_independent_metaanalysis.R` in sequence, one conditioning round at a time. `hla_independent_signals_stepwise.R` now does all of that in a single job: round 1 conditions on nothing (the unconditional primary scan), and each subsequent round conditions on every lead allele selected so far, adding the most significant remaining allele as long as its meta-analysis p-value is below `pvalue_threshold` (default `5e-8`), until nothing is left below threshold or `max_rounds` (default `10`) is reached. It finishes by refitting all the selected lead alleles together in one joint model per array and meta-analysing that joint effect.

Outputs, per `anc_ref`/`pheno`/`digit`, all under `HLA/metaanalysis/`:
- `{anc_ref}_{pheno}_{digit}D_stepwise_round{k}.tsv.gz` — every round's meta-analysis across all remaining candidate alleles (round 1 is the unconditional/primary scan)
- `{anc_ref}_{pheno}_{digit}D_stepwise_selected_lead_alleles.tsv` — the alleles selected, in selection order
- `{anc_ref}_{pheno}_{digit}D_stepwise_joint_meta.tsv` — the final joint (mutually-adjusted) effect for each selected allele, alongside its original unconditional effect for comparison

```bash

# singularity exec iibdgc_postprocess_10_singularity.sif
path_gwas="/path/to/ibdgwas/IIBDGC/"

pheno=(cd uc)

MEM=5000

for ph in ${pheno[@]}
do
	for anc_ref in "European" "Broad"
	do
		for digit in 4
		do
			bsub -J"hla_stepwise_${anc_ref}_${digit}_${ph}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -n 4 -q normal \
			-e ${path_gwas}HLA/result/log/stderr_hla_stepwise_${anc_ref}_${digit}_${ph} \
			-o ${path_gwas}HLA/result/log/stdout_hla_stepwise_${anc_ref}_${digit}_${ph} \
			"Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_independent_signals_stepwise.R ${anc_ref} ${digit} ${ph}"
		done
	done
done

# get the list of genome-wide significant per trait"


cd /path/to/ibdgwas/IIBDGC/HLA/metaanalysis/

for f in *_4D_stepwise_round1.tsv.gz; do
  zcat "$f" | awk -F'\t' -v f="$f" '
    NR>1 { tot++; if ($4!="NA" && $4<5e-8) n++ }
    END  { printf "%s\t%d significant\t(of %d tested)\n", f, n, tot }'
done

# European_cd_4D_stepwise_round1.tsv.gz   27 significant  (of 115 tested)
# European_uc_4D_stepwise_round1.tsv.gz   50 significant  (of 115 tested)

${path_gwas}HLA/metaanalysis/European_${ph}_4D_stepwise_round1.tsv.gz

```


## 8. Plot the results

One panel per phenotype, `plots/HLA_figure_alleles_{ph}.png`: the **unconditional** association of every 4-digit classical allele, i.e. round 1 of step 7. The later stepwise rounds are not plotted, because the allele stepwise search is no longer used to define independent signals - that is the amino acid fine-mapping (step 9). The per-gene amino acid panels (`HLA_figure_aa_*`) are gone too: they came from `hla_aa_independent_signals_stepwise_informed_by_alleles.R` (deprecated), whose rounds, the first included, are conditioned on the allele stepwise results.

When the top allele dwarfs the rest (more than twice the next one), the y axis is split with `ggbreak::scale_y_break` - a lower segment up to a cut just above the other alleles, and a short upper segment around the top allele only - so every significant allele stays readable; tick labels are true -log10 p values (`SQUASH_RATIO`, `TOP_BAND` at the top of `scripts/hla_plot_alleles_unconditional.R`, which replaces `hla_plot_results.R`, now in `scripts/deprecated/` (not in the public repo)). `ggbreak` needs the iibdgc_postprocess module 15 or later; the script stops with a message on an older one.

```bash

# singularity exec iibdgc_postprocess_10_singularity.sif
path_gwas="/path/to/ibdgwas/IIBDGC/"
pheno=(cd uc)

MEM=2000

for ph in ${pheno[@]}
do
 	for anc_ref in "European"
	do
		for digit in 4
		do
			bsub -J"hla_stepwise_${anc_ref}_${digit}_${ph}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM] span[hosts=1]" -q normal \
			-e ${path_gwas}HLA/result/log/stderr_hla_aa_plot_${anc_ref}_${digit}_${ph} \
			-o ${path_gwas}HLA/result/log/stdout_hla_aa_plot_${anc_ref}_${digit}_${ph} \
			"Rscript ~/git/IIBDGC_GWAS_HLA_2026/scripts/hla_plot_alleles_unconditional.R ${anc_ref} ${digit} ${ph}"
		done
	done
done

```

## 9. Amino acid fine-mapping

In its own document, [`hla_fine_mapping_README.md`](hla_fine_mapping_README.md), for CD and UC (European samples). It starts from the cross-study merges of steps 5.3 and 5.4 and takes its study list and paths from [`scripts/config.sh`](scripts/config.sh). The commands are all there; this is only a map of it.

| section | what it does |
|---|---|
| [0](hla_fine_mapping_README.md#0-data-preparation) | Phenotype and covariate files (`_with_array.covars`: sex, PCs, `loco_6`, array); PLINK and VCF subsets per phenotype |
| [1](hla_fine_mapping_README.md#1-stepwise-conditional-fine-mapping) | Stepwise conditional omnibus search over amino acid positions (HLA-TAPAS `--condition`); 1.1 runs it, 1.2 checks it |
| [2](hla_fine_mapping_README.md#2-summary-table-of-the-selected-amino-acids) | Summary table of the positions selected at every round; inspection and separation check |
| [3](hla_fine_mapping_README.md#3-joint-haplotype-association-over-the-selected-positions) | One joint-haplotype model over the positions selected at 5e-8 |
| [4](hla_fine_mapping_README.md#4-per-position-effects-on-the-cduc-union-leave-one-out) | Per-position effects on the CD+UC union: additive leave-one-out LRTs, pairwise cis interactions |
| [5](hla_fine_mapping_README.md#5-final-models-and-downstream-analyses) | Final models per disease, variance explained, residue effects, pocket plot (Figure 1f) and enrichment, sensitivity analyses, haplotypes as classical alleles |
