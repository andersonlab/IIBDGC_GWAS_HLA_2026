# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# # singularity exec iibdgc_postprocess_10_singularity.sif
# MEM=5000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

path_gwas="/path/to/ibdgwas/IIBDGC/"
path<-"/path/to/ibdgwas_bioresource/"

library(data.table)

args <- commandArgs(T)
pheno <- as.character(args[1])
anc_sample <- as.character(args[2])

# to test
# pheno <- "cd"
# anc_sample <- "eur"

print(pheno)
print(anc_sample)

arrays<-c("bioresource","illumina370","affymetrix6","humanomniexpress","affymetrix500","humancoreexome","humanomni1","quad610","gsa","illuminaexome")

if (pheno=="cd") {
    arrays<-c("bioresource","illumina370","affymetrix6","affymetrix500","humancoreexome","humanomni1","quad610","gsa","illuminaexome")
}


load_array <- function(array) {

    print(array)

    if (array=="bioresource") {
        path<-"/path/to/ibdgwas_bioresource/"
        phe<-fread(paste0(path,"/username/phenotype_data/freeze_20230428/pheno_",pheno,"_eur_interval_ibdbioresource"))
        colnames(phe)[3]<-pheno
        cov<-fread(paste0(path,"/username/phenotype_data/freeze_20230428/covariates_eur_interval_ibdbioresource"))
        loco<-as.data.frame(t(fread(paste0(path,"/username/analysis/regenie/",pheno,"/interval_ibdbioresource_step1_nolongLD_no_freq_discrep_",pheno,"_eur_sex_PCs_1.loco"))))
        

    } else {
        cov<-fread(paste0(path_gwas,"post_imputation/2022/",array,"/phenotype_data/",array,"_all_studies_merged_eur_all_covariate_sex_PCs"))
        phe<-fread(paste0(path_gwas,"post_imputation/2022/",array,"/phenotype_data/",array,"_all_studies_merged_eur_all_phenotype_",pheno))
        loco<-as.data.frame(t(fread(paste0(path_gwas,"post_imputation/2022/analysis/regenie/",array,"/",pheno,"/",array,"_eur_all_step1_",pheno,"_eur_sex_PCs_1.loco"))))
    }

    cov<-cov[,-1]

    phe<-merge(phe,cov,by="IID")
    phe$ID<-paste(phe$FID,phe$IID,sep="_")
    rm(cov)

    # name each LOCO column by its chromosome (row 1 of the transposed file),
    # then keep only chromosome 6's - the step-1 prediction that leaves chr6
    # out. Every other chromosome's LOCO still contains chr6, MHC included, and
    # together they recover the chr6 part of the prediction exactly, which
    # adjusts away part of the HLA signal being tested
    colnames(loco)<-paste("loco",unlist(loco[1,]),sep="_")
    loco<-loco[-1,]
    loco$ID<-rownames(loco)
    loco<-loco[,c("loco_6","ID")]

    phe<-merge(phe,loco,by="ID")
    rm(loco)

    phe
}

array_data<-setNames(lapply(arrays,load_array),arrays)

phe_all<-as.data.frame(rbindlist(array_data,fill=TRUE,idcol="array"))
cols_keep<-colnames(phe_all)[!colnames(phe_all) %in% paste("PC",seq(1:6),sep="")]

phe_all<-phe_all[,cols_keep]

################################
## add the PCs

## bioresouce:
pca<-fread(paste0(path,"genotyped_data/QC/release_interval_ibdbioresource_dec22/pca_1000gp_interval_ibdbioresource_pca_pcaEur_pcaAfr_pcaEas_pcaSAS_pcaSAS_withDuplicates.tsv"),header=TRUE)
pca<-as.data.frame(pca)

if(anc_sample=="eur") {
    pca_bior<-pca[which(pca$inferred_population=="EUR"),c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:10),"_eur",sep=""))] 
    colnames(pca_bior)<-c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:10),sep=""))
} else if (anc_sample=="noneur") {
    pca_bior<-pca[which(pca$inferred_population=="SAS"),c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:10),"_sas",sep=""))]
    colnames(pca_bior)<-c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:10),sep=""))
}

## non bioresource, one array at a time:
load_pca <- function(array) {
    pca_array<-read.table(paste0(path_gwas,"pre_imputation/QC/pca_1000gp/",array,"_all_studies_merged_",anc_sample,"_all_pruned_withDuplicates_ref_pcs_new_projection.sscore"),header=FALSE)
    colnames(pca_array)<-c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:40),sep=""))
    pca_array[,c("FID","IID","PHENO1","ALLELE_CT","NAMED_ALLELE_DOSAGE_SUM",paste("PC",seq(1:10),sep=""))]
}

pca_non_bior<-rbindlist(lapply(setdiff(arrays,"bioresource"),load_pca))

pca<-rbind(pca_non_bior,pca_bior)

################################
## create the output files

# column 4 of each per-array phe (before rbindlist added the "array" idcol
# in column 1) is the phenotype, per the ID/IID/FID/phenotype/covariates/loco
# ordering produced by load_array's merges
pheno_col<-colnames(array_data[[1]])[4]

fam<-fread(paste0(path_gwas,"HLA/data/rsID/hla_all_datasets_hg19_",anc_sample,".fam"),header=FALSE)
setnames(fam,1:2,c("FID","IID"))

pca$ID<-paste(pca$FID,pca$IID,sep="_")
pc_cols<-paste0("PC",1:6)
dat<-merge(phe_all,pca[,c("ID",pc_cols),with=FALSE],by="ID")

table(dat$array[which(!dat$FID %in% fam$FID)])
# bioresource illumina370 
#        2207         823 

# exclude illuminaexome as well:
dat<-dat[which(dat$array!="illuminaexome"),]

# keep every sample in the merged fine-mapping genotype fileset; samples
# with no matching phenotype/covariate/PC data get NA in those columns
dat<-merge(fam[,c("FID","IID")],dat,by=c("FID","IID"),all.x=TRUE)

sex_col<-grep("^sex$",colnames(dat),ignore.case=TRUE,value=TRUE)
loco_cols<-grep("^loco_",colnames(dat),value=TRUE)
stopifnot(length(sex_col)==1,length(loco_cols)>0)

covariate_cols<-c(sex_col,pc_cols,loco_cols,"array")
# covariate_cols<-c(sex_col,pc_cols,loco_cols)

# set to missing any covariate for samples with no phenotype:
dat[is.na(get(pheno_col)),(covariate_cols):=NA]

# retain only the relevant list of samples
dat<-dat[!is.na(get(pheno_col)),]

print(pheno)
if (pheno=="cd") {
    print(table(dat$cd))
} else if (pheno=="uc") {
    print(table(dat$uc))
}

dat<-as.data.frame(dat)
fam<-as.data.frame(fam)

out_pheno<-dat[,c("FID","IID",pheno_col)]
colnames(out_pheno)[3]<-paste0(pheno,"_",anc_sample)
# out_pheno<-out_pheno[match(fam$FID,out_pheno$FID),]

out_covar<-dat[,c("FID","IID",covariate_cols)]
# out_covar<-out_covar[match(fam$FID,out_covar$FID),]

out_dir<-paste0(path_gwas,"HLA/result/fine_mapping/phenotypes/")

dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
out_prefix<-paste0(out_dir,pheno,"_",anc_sample)

fwrite(out_pheno,file=paste0(out_prefix,".pheno"),sep=" ",quote=FALSE,na="NA",col.names=F)
fwrite(out_covar,file=paste0(out_prefix,"_with_array.covars"),sep=" ",quote=FALSE,na="NA")


# recode pheno as plink for the logistic regression:
colnames(out_pheno)[3]<-"pheno"
out_pheno$pheno[which(out_pheno$pheno==1)]<-2
out_pheno$pheno[which(out_pheno$pheno==0)]<-1
table(out_pheno$pheno)

fwrite(out_pheno,file=paste0(out_prefix,"_logistic.pheno"),sep=" ",quote=FALSE,na="NA",col.names=T)


# create an upated version of the fam file, setting to -9 the phenotype data:
fam<-fam[which(fam$FID %in% dat$FID),]

fwrite(fam,file=paste0(out_prefix,".fam"),sep=" ",quote=FALSE,na="NA")

# table(fam$FID==out_pheno$FID)
# table(fam$FID==out_covar$FID)

q("no")