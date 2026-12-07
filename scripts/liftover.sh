#!/bin/bash

# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)

set -euo pipefail

dataset=$1
build=$2

ancestry=(eur noneur)
path_gwas="/path/to/ibdgwas/IIBDGC/"


for anc in ${ancestry[@]}
do
	echo ${anc}

	awk '{print "chr"$1,$4,$4+1,$2}' ${path_gwas}HLA/data/hla_${dataset}_hg38_${anc}.bim > ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_pos.bed

	if [ "${build}" == "hg19" ]; then
		file_chain=${path_gwas}previous_qced_b38/liftover/hg38ToHg19.over.chain.gz
	elif [ "${build}" == "hg18" ]; then
		file_chain=${path_gwas}previous_qced_b38/liftover/hg38ToHg18.over.chain.gz
	fi

	/path/to/software/username/liftOver ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_pos.bed $file_chain ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_lifted_${build} ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_no_lifted_${build}

	cut -f 4 ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_no_lifted_${build} | sed "/^#/d" > ${path_gwas}HLA/data/${build}/nonlifted_${build}_variants_to_exclude_${dataset}_${anc}_tmp.dat

	# seach for variants annotated in alternative references, and add them to the exclussion list
	grep "alt\|random" ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_lifted_${build} | cut -f 4 | cat - ${path_gwas}HLA/data/${build}/nonlifted_${build}_variants_to_exclude_${dataset}_${anc}_tmp.dat > ${path_gwas}HLA/data/${build}/nonlifted_${build}_variants_to_exclude_${dataset}_${anc}_all.dat || true

	# exclude not lifted variants and change position
	grep -w -v -f ${path_gwas}HLA/data/${build}/nonlifted_${build}_variants_to_exclude_${dataset}_${anc}_all.dat ${path_gwas}HLA/data/${build}/hla_${dataset}_hg38_${anc}_lifted_${build} | awk '{print $4,$2}' > ${path_gwas}HLA/data/${build}/hla_hg38_postqc_lifted_${build}_liftedvariants_${dataset}_${anc}.map

	plink2 --bfile ${path_gwas}HLA/data/hla_${dataset}_hg38_${anc} \
	--exclude ${path_gwas}HLA/data/${build}/nonlifted_${build}_variants_to_exclude_${dataset}_${anc}_all.dat \
	--update-map ${path_gwas}HLA/data/${build}/hla_hg38_postqc_lifted_${build}_liftedvariants_${dataset}_${anc}.map \
	--make-bed --out ${path_gwas}HLA/data/hla_${dataset}_${build}_${anc}
	
done
