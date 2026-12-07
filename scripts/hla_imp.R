# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
# Adapted from an original script by Qian Zhang

# To test
# MEM=5000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"
library(HIBAG)

args <- commandArgs(T)
dataset <- as.character(args[1])
anc_sample <- as.character(args[2])
anc_ref <- as.character(args[3])
digitnum <- as.double(args[4])
hlagene <- as.character(args[5])
build <- as.character(args[6])

# # example:
# dataset <- "all_hce"
# anc_sample <- "eur"
# anc_ref <- "Broad"
# digitnum <- "4"
# hlagene <- as.character("B")
# build <- "hg19"

# get the appropiate array per dataset:

# no trained model for this array:
# illumina370<-c("belgium_inf1_old_gwas","belgium_inf2_old_gwas","swedish_uc_old_gwas","niddk_old_gwas")
affymetrix6<-c("german_affy6_old_gwas","norway_affy6_old_gwas","gwas2")
humanomniexpress<-c("australia_omniexome")
affymetrix500<-c("gwas1")
humancoreexome<-c("all_hce")
humanomni1<-c("pittsburgh_gsa")
quad610<-c("spain_gsa")
illuminaexome<-c("prism_nfe_gwas","helmsley_prism_gsa","helmsley_xavier_prism_gsa","finland_illugwas")
gsa<-c("italy_gsa","kiel_austria_sibdcs_gsa"
       ,"netherlands_gsa","slovenia_gsa","sweden_gsa","niddk_broad_gsa","niddk_feinstein_gsa","basque_gsa","prism_nfe_gsa"
       ,"lithuania_gsa","belgium_louis_gsa","belgium_franchimont_gsa","belgium_vermeire_gsa"
       ,"mccauley_gsa","ccfa_gsa","cedars_gsa","bernstein_gsa","farkkila_gsa","franchimont_gsa","franke_gsa","hyams_protect_gsa",
       "lewis_sparc_gsa","mccauley_new_gsa","mcgovern_gsa","moayyedi_imagine_gsa","newberry_share_gsa","niddk_cho_gsa",
       "niddk_duerr_gsa","niddk_rioux_gsa","niddk_silverberg_gsa","palotie_hus_gsa","pekow_share_gsa",
       "rioux_igenomed_gsa","sands_msccr_gsa","stampfer_gsa","vermeire_gsa","weersma_gsa","xavier_prism_gsa",
       "xavier_share_gsa")


if (dataset %in% affymetrix6) {
	chiqref<-"AffySNPv6"
} else if (dataset %in% humanomniexpress) {
	chiqref<-"HumanOmniExpress"
} else if (dataset %in% affymetrix500) {
	chiqref<-"Affy500K"
} else if (dataset %in% humancoreexome) {
	chiqref <- "HumanCoreExome"
} else if (dataset %in% humanomni1) {
	chiqref <- "Omni1_Quad"
} else if (dataset %in% quad610) {
	chiqref <- "Human610"
} else if (dataset %in% illuminaexome) {
	chiqref <- "HumanExome12"
} else if (dataset %in% gsa) {
	chiqref <- "InfiniumGlobal"
}


## load pre-fitted model
model.list <- get(load(paste0(path_gwas,"HLA/hibag_ref/",chiqref,"-",anc_ref,"-HLA",digitnum,"-",build,".RData")))

geno <- hlaBED2Geno(bed.fn=paste0(path_gwas,"HLA/data/hla_",dataset,"_",build,"_",anc_sample,".bed"), 
	fam.fn=paste0(path_gwas,"HLA/data/hla_",dataset,"_",build,"_",anc_sample,".fam"), 
	bim.fn=paste0(path_gwas,"HLA/data/hla_",dataset,"_",build,"_",anc_sample,".bim"),assembly=build)

model <- hlaModelFromObj(model.list[[hlagene]])

# best-guess genotypes and all posterior probabilities
pred.guess <- hlaPredict(model, geno, type="response+prob")

saveRDS(pred.guess,file=paste0(path_gwas,"HLA/result/model/",dataset,"_",anc_ref,"_",digitnum,"_",hlagene,"_",anc_sample,".rds"))

hla <- pred.guess$value
write.csv(hla, file=paste0(path_gwas,"HLA/result/imp/",dataset,"_",anc_ref,"_",digitnum,"_",hlagene,"_",anc_sample,".csv"),quote=F,row.names=F)

