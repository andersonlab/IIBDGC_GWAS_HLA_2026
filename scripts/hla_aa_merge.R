# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
# Adapted from an original script by Qian Zhang

# To test
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=10000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"
require(plyr)
library(data.table)

args <- commandArgs(T)
anc_ref <- as.character(args[1])
digitnum <- as.double(args[2])

# # To test:
# anc_ref<-"European"
# digitnum<-"4"

studies<-c("bioresource","all_hce","australia_omniexome","gwas1","gwas2","pittsburgh_gsa","spain_gsa","italy_gsa","kiel_austria_sibdcs_gsa","netherlands_gsa","slovenia_gsa","sweden_gsa","niddk_broad_gsa","niddk_feinstein_gsa","basque_gsa","lithuania_gsa","belgium_louis_gsa","belgium_franchimont_gsa","belgium_vermeire_gsa","prism_nfe_gsa","prism_nfe_gwas","finland_illugwas","german_affy6_old_gwas","norway_affy6_old_gwas","belgium_inf1_old_gwas","belgium_inf2_old_gwas","swedish_uc_old_gwas","mccauley_gsa","ccfa_gsa","cedars_gsa","bernstein_gsa","farkkila_gsa","franchimont_gsa","franke_gsa","helmsley_prism_gsa","helmsley_xavier_prism_gsa","hyams_protect_gsa","lewis_sparc_gsa","mccauley_new_gsa","mcgovern_gsa","moayyedi_imagine_gsa","newberry_share_gsa","niddk_cho_gsa","niddk_duerr_gsa","niddk_rioux_gsa","niddk_silverberg_gsa","palotie_hus_gsa","pekow_share_gsa","rioux_igenomed_gsa","sands_msccr_gsa","stampfer_gsa","vermeire_gsa","weersma_gsa","xavier_prism_gsa","xavier_share_gsa")


hla_all <- c()

for (dataset in studies){


	for (anc_sample in c("eur","noneur")){

		hla_total <- c()
		alleleIDs <- c()
		
		for (gene in c("A","B","C","DQA1","DQB1","DRB1","DPB1")){
			filename <- paste0(path_gwas,"HLA/result/imp/",dataset,"_",anc_ref,"_",digitnum,"_",gene,"_",anc_sample,".csv")

			if (dataset=="bioresource") {
				filename <- paste0("/path/to/ibdgwas_bioresource/HLA/Aug24/imp/",anc_ref,"/",digitnum,"/",gene,"_",anc_sample,".csv")
			}
			if(file.exists(filename)){
		        	hla <- read.csv(filename,stringsAsFactor=F)
				if(is.null(hla_total)){
					hla_total <- cbind(hla_total,hla$sample.id)
				}
		        	for(i in unique(c(hla$allele1,hla$allele2))){
		                	cnt <- as.double(hla$allele1==i)+ as.double(hla$allele2==i)
					hla_total <- cbind(hla_total,cnt)
					alleleIDs <- c(alleleIDs,paste0("HLA-",digitnum,"D-",gene,"*",i))
		        	}
			}
		}
		if(!is.null(hla_total)){

			colnames(hla_total) <- c("sample_id",alleleIDs)
			hla_total <- as.data.frame(hla_total)

			filename_aa<-paste0(path_gwas,"HLA/result/imp/",dataset,"_AA_dosageSNP2HLA_",anc_sample,".csv")

			if (dataset=="bioresource") {
				filename_aa <- paste0("/path/to/ibdgwas_bioresource/HLA/Aug24/SNP2HLA_AA.csv")
			}

			aa_total<-fread(filename_aa)

			aa_total <- as.data.frame(aa_total)

			if (nrow(hla_total)!=nrow(aa_total)) {
				print(paste(dataset,nrow(hla_total),nrow(aa_total)))
			}

			hla_total<-merge(hla_total,aa_total,by="sample_id")

			hla_total$ancestry <- anc_sample
			hla_total$cohort <- dataset
			hla_all <- rbind.fill(hla_all,hla_total)
		}
	}
}

hla_all[is.na(hla_all)] <- 0

colIDs <- c("sample_id","ancestry","cohort",sort(colnames(hla_all)[grepl("HLA|AA_",colnames(hla_all))]))
hla_all <- hla_all[,colIDs]

fwrite(hla_all,file=paste0(path_gwas,"HLA/result/",anc_ref,"_",digitnum,"D_AA.csv.gz"),row.names=F,quote=F,sep=",")

q("no")
