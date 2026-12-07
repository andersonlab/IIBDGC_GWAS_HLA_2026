# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)
# Adapted from an original script by Qian Zhang


# To test
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=8000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

library(data.table)
library(dplyr)
path_gwas<-"/path/to/ibdgwas/IIBDGC/"


dataset<-c("bioresource","all_hce","australia_omniexome","gwas1","gwas2","pittsburgh_gsa","spain_gsa","italy_gsa","kiel_austria_sibdcs_gsa",
"netherlands_gsa","slovenia_gsa","sweden_gsa","niddk_broad_gsa","niddk_feinstein_gsa","basque_gsa","lithuania_gsa","belgium_louis_gsa",
"belgium_franchimont_gsa","belgium_vermeire_gsa","prism_nfe_gsa","prism_nfe_gwas","finland_illugwas","german_affy6_old_gwas","norway_affy6_old_gwas",
"mccauley_gsa","ccfa_gsa","cedars_gsa","bernstein_gsa","farkkila_gsa","franchimont_gsa","franke_gsa","helmsley_prism_gsa",
"helmsley_xavier_prism_gsa","hyams_protect_gsa","lewis_sparc_gsa","mccauley_new_gsa","mcgovern_gsa","moayyedi_imagine_gsa",
"newberry_share_gsa","niddk_cho_gsa","niddk_duerr_gsa","niddk_rioux_gsa","niddk_silverberg_gsa","palotie_hus_gsa",
"pekow_share_gsa","rioux_igenomed_gsa","sands_msccr_gsa","stampfer_gsa","vermeire_gsa","weersma_gsa","xavier_prism_gsa","xavier_share_gsa")

digitnum<-4
anc_sample<-"eur"

hlagenes<-c("A","B","C","DPB1","DQA1","DQB1","DRB1")
anc_refs<-c("European","Broad")

rm(dat,dat_tmp,all_dat)

for (hlagene in hlagenes) {

	print(hlagene)

	for (i in 1:length(dataset)) {

		for (j in 1:length(anc_refs)) {

			file_tmp<-paste0(path_gwas,"HLA/result/model/",dataset[i],"_",anc_refs[j],"_",digitnum,"_",hlagene,"_",anc_sample,".rds")

			if(dataset[i]=="bioresource") {
				file_tmp<-paste0("/path/to/ibdgwas_bioresource/HLA/Dec22/imp/",anc_refs[j],"/",digitnum,"/",hlagene,"_",anc_sample,".rds")
			}

			tmp<-readRDS(file_tmp)
			tmp<-tmp$value

			tmp$X<-paste(tmp$sample.id,tmp$allele1,tmp$allele2,sep="_")
			tmp<-tmp[,c("X","prob")]

			if (j==1) {
				dat_tmp<-tmp
			} else {
				dat_tmp<-merge(dat_tmp,tmp,by="X",all=T)
			}
			rm(tmp)
		}
		dat_tmp$dataset<-dataset[i]
		dat_tmp$hlagene<-hlagene

		if(i==1) {
			dat<-dat_tmp
		} else {
			dat<-rbind(dat,dat_tmp)
		}
		rm(dat_tmp)
		print(nrow(dat))
	}

	if(!exists("all_dat")) {
		all_dat<-dat
	} else {
		all_dat<-rbind(all_dat,dat)
	}
	rm(dat)
	
}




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

all_dat$array<-NA
all_dat$array[which(all_dat$dataset %in% affymetrix6)]<-"affymetrix6"
all_dat$array[which(all_dat$dataset %in% humanomniexpress)]<-"humanomniexpress"
all_dat$array[which(all_dat$dataset %in% affymetrix500)]<-"affymetrix500"
all_dat$array[which(all_dat$dataset %in% humanomni1)]<-"humanomni1"
all_dat$array[which(all_dat$dataset %in% quad610)]<-"quad610"
all_dat$array[which(all_dat$dataset %in% illuminaexome)]<-"illuminaexome"
all_dat$array[which(all_dat$dataset %in% gsa)]<-"gsa"
all_dat$array[which(all_dat$dataset %in% humancoreexome)]<-"humancoreexome"
all_dat$array[which(all_dat$dataset=="bioresource")]<-"affy_uk_biobank_array"



colnames(all_dat)[2]<-"prob_European"
colnames(all_dat)[3]<-"prob_Broad"

library(ggplot2)
p<-ggplot(all_dat,aes(x=prob_Broad,y=prob_European,color=array)) + geom_point(size = 1) +
  geom_smooth(method = lm,color="black") + geom_abline(color="grey",linetype = "dashed") + facet_grid(array ~ hlagene)

ggsave(
    paste0("~/git/IIBDGC_GWAS_HLA_2026/plots/HLA_imputation_broad_vs_european.png"),
    p,
    width = 150,
    height = 100,
    dpi = 400,
    units = c("mm"),
    limitsize = T,scale=2
  )


# number of non-concordant haplotypes:
100*(nrow(all_dat[which(is.na(all_dat$prob_European) | is.na(all_dat$prob_European)),])/nrow(all_dat))
# [1] 1.627318


summary(all_dat$prob_European[which(is.na(all_dat$prob_Broad))])
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.02621 0.30132 0.43243 0.43457 0.54901 0.99463 

summary(all_dat$prob_Broad[which(is.na(all_dat$prob_European))])
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.02118 0.31315 0.45339 0.45678 0.57284 0.99996 

table(all_dat$array[which(is.na(all_dat$prob_European) | is.na(all_dat$prob_European))])
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#                  5452                   513                  1239 
#                   gsa        humancoreexome            humanomni1 
#                 10123                  2107                   275 
#      humanomniexpress         illuminaexome               quad610 
#                   106                  1997                   639 

table(all_dat$array[which(is.na(all_dat$prob_European) | is.na(all_dat$prob_European))])/table(all_dat$array)
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#            0.01204508            0.01550927            0.01571378 
#                   gsa        humancoreexome            humanomni1 
#            0.01746968            0.01315042            0.01433636 
#      humanomniexpress         illuminaexome               quad610 
#            0.01201678            0.08691678            0.02617672  # all ~1-1.5% other than Illuminaexome 8%

# Genes with larger porportion of discordant haplotypes:
table(all_dat$hlagene[which(is.na(all_dat$prob_European) | is.na(all_dat$prob_European))])
#    A    B    C DPB1 DQA1 DQB1 DRB1 
# 1153 3410  635 2768 1804 1064 4058 


## one of the arrays has very low probabilty distributions, Illuminaexome mean 40%

tapply(all_dat$prob_European, all_dat$array, function(x) mean(x, na.rm = TRUE))
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#             0.9144851             0.8988157             0.9031179 
#                   gsa        humancoreexome            humanomni1 
#             0.8979192             0.9162250             0.9192275 
#      humanomniexpress         illuminaexome               quad610 
#             0.9317975             0.4072482             0.8975390 

tapply(all_dat$prob_Broad, all_dat$array, function(x) mean(x, na.rm = TRUE))
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#             0.9084305             0.8871480             0.8875779 
#                   gsa        humancoreexome            humanomni1 
#             0.8954240             0.9111055             0.9148125 
#      humanomniexpress         illuminaexome               quad610 
#             0.9265088             0.4047676             0.8941998 

tapply(all_dat$prob_European, all_dat$array, function(x) sd(x, na.rm = TRUE))
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#             0.1379251             0.1512854             0.1441829 
#                   gsa        humancoreexome            humanomni1 
#             0.1526981             0.1371739             0.1390357 
#      humanomniexpress         illuminaexome               quad610 
#             0.1260654             0.2145370             0.1618259 

tapply(all_dat$prob_Broad, all_dat$array, function(x) sd(x, na.rm = TRUE))
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#             0.1394916             0.1606385             0.1551639 
#                   gsa        humancoreexome            humanomni1 
#             0.1498714             0.1384941             0.1379878 
#      humanomniexpress         illuminaexome               quad610 
#             0.1266549             0.2243986             0.1607244 




### DROP FROM THE ANALYSYS ILLUMINAEXOME - which represents only 1% of the total
table(all_dat$array)/nrow(all_dat)
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#           0.328082416           0.023975234           0.057151472 
#                   gsa        humancoreexome            humanomni1 
#           0.420011278           0.116134592           0.013903708 
#      humanomniexpress         illuminaexome               quad610 
#           0.006393734           0.016653716           0.017693849 


### DROP FROM THE ANALYSYS HAPLOTYPES WITH PROBABILITY <0.5
table(all_dat$array[which(all_dat$prob_Broad>=0.5)])/table(all_dat$array)
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#             0.9587392             0.9398676             0.9436130 
#                   gsa        humancoreexome            humanomni1 
#             0.9443793             0.9582894             0.9575644 
#      humanomniexpress         illuminaexome               quad610 
#             0.9666704             0.2863423             0.9304002 

table(all_dat$array[which(all_dat$prob_European>=0.5)])/table(all_dat$array) 
# affy_uk_biobank_array         affymetrix500           affymetrix6 
#             0.9610788             0.9469722             0.9528587 
#                   gsa        humancoreexome            humanomni1 
#             0.9441809             0.9591257             0.9579814 
#      humanomniexpress         illuminaexome               quad610 
#             0.9672373             0.2750261             0.9306870 



########################################################################

# Compare allele calls:

anc_refs<-"European"

	tmp1<-fread(paste0(path_gwas,"HLA/result/",anc_refs,"_",digitnum,"D.csv"))
	tmp2<-fread(paste0("/path/to/ibdgwas_bioresource/HLA/Dec22/",anc_refs,"_",digitnum,"D.csv"))

	all<-dplyr::bind_rows(tmp1,tmp2)

	counts <- nrow(all)-(all %>% summarise_all(~ sum(is.na(.))))
	
    freq_all<-colSums(all[,4:ncol(all)],na.rm=T)/(2*counts[,4:ncol(counts)])
    freq_all$reference<-anc_refs


	
	tmp1<-fread(paste0(path_gwas,"HLA/result/",anc_refs,"_",digitnum,"D.csv"))
	tmp2<-fread(paste0("/path/to/ibdgwas_bioresource/HLA/Dec22/",anc_refs,"_",digitnum,"D_prob_0.5.csv"))

	all<-dplyr::bind_rows(tmp1,tmp2)

	counts <- nrow(all)-(all %>% summarise_all(~ sum(is.na(.))))
	
    freq<-colSums(all[,4:ncol(all)],na.rm=T)/(2*counts[,4:ncol(counts)])
    freq$reference<-"European_0.5"

	freq_all<-dplyr::bind_rows(freq_all,freq)

