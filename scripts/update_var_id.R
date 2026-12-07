# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
# Adapted from an original script by Qian Zhang

# To test
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=4000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

library(data.table)

args <- commandArgs(T)
anc_sample <- as.character(args[1])
dataset <- as.character(args[2])


path_gwas<-"/path/to/ibdgwas/IIBDGC/"

# # # To test:
# dataset<-"all_hce"
# dataset<-"pittsburgh_gsa"
# anc_sample<-"eur"

info<-fread("/path/to/ibdgwas_bioresource/imputed_data/release_interval_ibdbioresource_Aug24/combined_hrc_uk10k/6_combined_hrc_uk10k_eur_with_consensus_ids_imputation_info_hwe_ctr_marker_names_b37_b38_imputation_info_dbsnp154.tsv.gz",head=T)

var_id <- read.table(paste0(path_gwas,"HLA/data/hla_",dataset,"_hg19_",anc_sample,".bim"))
var_id$id_b37 <- gsub(":","_",var_id$V2)

idmap <- merge(var_id,info[,c("position_b37","id_b37","dbsnp154")],by.x="V4",by.y="position_b37")
idmap <- idmap[,c("V2","dbsnp154")]
idmap<-idmap[!duplicated(idmap$V2),]
idmap<-idmap[!duplicated(idmap$dbsnp154),]
idmap<-idmap[which((idmap$dbsnp154!="" & !is.na(idmap$dbsnp154))),]

print(dim(var_id))
print(dim(idmap))

write.table(idmap,file=paste0(path_gwas,"HLA/data/hla_",dataset,"_hg19_",anc_sample,"_varid.map"),row.names=F,quote=F,col.names=F)

q("no")
