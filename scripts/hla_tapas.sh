#!/bin/bash

# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)

anc_sample=$1
dataset=$2

path_gwas=/path/to/ibdgwas/IIBDGC/

cd ${path_gwas}HLA/HLA_TAPAS/HLA-TAPAS

if [[ ( $dataset == "all_hce" || $dataset == "kiel_austria_sibdcs_gsa" ) && $anc_sample == "eur" ]];then
	python3 -m SNP2HLA --target ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample}_${LSB_JOBINDEX} \
		--reference ${path_gwas}HLA/HLA_TAPAS/HLA-TAPAS/resources/1000G.bglv4 \
		--out ${path_gwas}HLA//HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample}_${LSB_JOBINDEX} \
		--nthreads 16 \
		--mem 32g
else
	python3 -m SNP2HLA --target ${path_gwas}HLA/data/rsID/hla_${dataset}_hg19_${anc_sample} \
		--reference ${path_gwas}HLA/HLA_TAPAS/HLA-TAPAS/resources/1000G.bglv4 \
		--out ${path_gwas}HLA/HLA_TAPAS/imp/hla_${dataset}_hg19_${anc_sample} \
		--nthreads 16 \
		--mem 32g
fi
