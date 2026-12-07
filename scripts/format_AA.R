# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
# Adapted from an original script by Qian Zhang

# To test
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=5000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

library(data.table)

args <- commandArgs(T)
dataset <- as.character(args[1])
anc_sample <- as.character(args[2])

# anc_sample<-"eur"
# dataset<-"gwas1"

data <- fread(paste0(path_gwas,"HLA/HLA_TAPAS/imp/hla_",dataset,"_hg19_",anc_sample,"_AA_dosage.tsv.gz"),sep="\t")

sampleid <- colnames(data)
sampleid <- gsub(",","",sampleid)
sampleid <- sampleid[-1]

data <- as.data.frame(data)
data <- t(data)

varid <- as.character(data[1,-1])

data <- data[-1,-1]
data <- as.data.frame(data)
colnames(data) <- varid

data$sample_id <- sampleid
data <- data[,c("sample_id",varid)]

write.csv(data,file=paste0(path_gwas,"HLA/result/imp/",dataset,"_AA_dosageSNP2HLA_",anc_sample,".csv"),quote=F,row.names=F)

q("no")