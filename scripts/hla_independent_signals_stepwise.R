# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)

# # singularity exec iibdgc_postprocess_10_singularity.sif


# MEM=5000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

# Forward stepwise conditional analysis: repeatedly runs the
# hla_independent_signals.R / hla_independent_metaanalysis.R logic, each
# round conditioning on every lead allele selected so far, and adds the
# most significant remaining allele to the conditioning set as long as its
# meta-analysis p-value is below pvalue_threshold. Stops once no allele
# remains below threshold (or after max_rounds, as a safety cap).
#
# Round 1 conditions on nothing, so it reproduces the unconditional
# hla_association.R / hla_metaanalysis.R scan and re-discovers the primary
# lead allele; round 2 onwards is equivalent to one manual
# hla_independent_signals.R + hla_independent_metaanalysis.R cycle.
#
# Phenotype/covariate/loco/HLA data are loaded once per array and reused
# across every round, rather than re-reading from lustre each time one
# more lead allele is added to the conditioning set.

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

suppressPackageStartupMessages({
    library(data.table)
    library(meta)
    library(doMC)
    library(foreach)
    library(dplyr)
})

registerDoMC(4)

args <- commandArgs(T)
if (length(args) < 3) {
    stop("Usage: hla_independent_signals_stepwise.R <ancestry> <digitnum> <pheno> [pvalue_threshold] [max_rounds]")
}
anc_ref <- as.character(args[1])
digitnum <- as.double(args[2])
pheno <- as.character(args[3])
pval_threshold <- if (length(args) >= 4) as.double(args[4]) else 5e-8
max_rounds <- if (length(args) >= 5) as.integer(args[5]) else 15

# # # To test:
# anc_ref<-"Broad"
# digitnum<-"4"
# pheno<-"uc"
# pval_threshold<-5e-8
# max_rounds<-5

print(anc_ref)
print(digitnum)
print(pheno)
print(pval_threshold)
print(max_rounds)

# "illuminaexome" - excluded due to low imputation prob
arrays<-c("bioresource","affymetrix6","humanomniexpress","affymetrix500","humancoreexome","humanomni1","quad610","gsa")

# no CD cases on HumanOmniExpress (australia_omniexome): UC only
if (pheno=="cd") {
    arrays<-setdiff(arrays,"humanomniexpress")
}

## ---------------------------------------------------------------------
## 1- load phenotypes, covariates, loco scores and HLA alleles once per
##    array (as in hla_independent_signals.R); cached and reused across
##    every stepwise round below
## ---------------------------------------------------------------------

load_array <- function(array) {

    print(array)

    if (array=="bioresource") {
        path<-"/path/to/ibdgwas_bioresource/"
        phe<-fread(paste0(path,"/username/phenotype_data/freeze_20230428/pheno_",pheno,"_eur_interval_ibdbioresource"))
        cov<-fread(paste0(path,"/username/phenotype_data/freeze_20230428/covariates_eur_interval_ibdbioresource"))
        loco<-as.data.frame(t(fread(paste0(path,"/username/analysis/regenie/",pheno,"/interval_ibdbioresource_step1_nolongLD_no_freq_discrep_",pheno,"_eur_sex_PCs_1.loco"))))
        hla_all<-as.data.frame(fread(file=paste0(path,"HLA/Dec22/",anc_ref,"_",digitnum,"D.csv")))
        var_ids<-colnames(hla_all)[grep("HLA",colnames(hla_all))]
        hla_all$cohort<-array
        hla_all<-hla_all[,c("sample_id","ancestry","cohort",var_ids)]
        

    } else {
        cov<-fread(paste0(path_gwas,"post_imputation/2022/",array,"/phenotype_data/",array,"_all_studies_merged_eur_all_covariate_sex_PCs"))
        phe<-fread(paste0(path_gwas,"post_imputation/2022/",array,"/phenotype_data/",array,"_all_studies_merged_eur_all_phenotype_",pheno))
        loco<-as.data.frame(t(fread(paste0(path_gwas,"post_imputation/2022/analysis/regenie/",array,"/",pheno,"/",array,"_eur_all_step1_",pheno,"_eur_sex_PCs_1.loco"))))
        hla_all<-as.data.frame(fread(file=paste0(path_gwas,"HLA/result/",anc_ref,"_",digitnum,"D.csv")))
    }


    # subset by MAF 1%
    counts <- nrow(hla_all)-(hla_all %>% summarise_all(~ sum(is.na(.))))
    freq<-colSums(hla_all[,4:ncol(hla_all)],na.rm=T)/(2*counts[,4:ncol(counts)])
    summary(freq)

    var_to_retain<-names(freq[which(freq>0.01 & freq<0.99)])

    hla_all<-hla_all[,c("sample_id","ancestry","cohort",var_to_retain)]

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

    ## HLA alleles

    hla_all<-hla_all[which(hla_all$sample_id %in% phe$IID),]
    hla_all<-hla_all[,colnames(hla_all)[!(colnames(hla_all) %in% c("ancestry","cohort"))]]

    dat<-merge(phe,hla_all,by.x="IID",by.y="sample_id")
    dat<-as.data.frame(dat)

    # columns 4:ncol(phe) are the phenotype (first) + covariates + loco
    # scores, in that order (see hla_independent_signals.R); everything
    # after ncol(phe) is an HLA allele dosage/carrier column
    covariate_cols<-colnames(dat)[4:ncol(phe)]
    allele_cols<-colnames(dat)[(ncol(phe)+1):ncol(dat)]

    list(dat=dat,covariate_cols=covariate_cols,allele_cols=allele_cols)
}

array_data<-setNames(lapply(arrays,load_array),arrays)

## ---------------------------------------------------------------------
## 2- test one allele, conditional on the current set of lead alleles
##    (generalises hla_independent_signals.R to any number of lead
##    alleles, selected by name rather than by column position)
## ---------------------------------------------------------------------

fit_one <- function(dat,covariate_cols,lead_alleles,test_allele) {

    # a lead allele may not exist as a column for every array (e.g. a rare
    # allele untyped on a smaller array); condition only on the ones this
    # array actually has
    lead_here<-intersect(lead_alleles,colnames(dat))

    tmp<-dat[,c(covariate_cols,lead_here,test_allele)]
    colnames(tmp)[1]<-"pheno"
    colnames(tmp)[ncol(tmp)]<-"var"
    if (length(lead_here)>0) {
        lead_idx<-(length(covariate_cols)+1):(length(covariate_cols)+length(lead_here))
        colnames(tmp)[lead_idx]<-paste0("lead_var",seq_along(lead_here))
    }

    # fill results for no calls
    if (all(names(table(tmp$var))=="0")) {
        return(data.table(allele=test_allele,beta=NA_real_,se=NA_real_,pvalue=NA_real_))
    }

    predictors<-setdiff(colnames(tmp),"pheno")
    f<-as.formula(paste("pheno ~ ",paste(predictors,collapse=" + ")))

    model<-tryCatch(glm(f,data=tmp,family=binomial),error=function(e) NULL)

    # extract by coefficient name, not row position: if a lead allele (or
    # any covariate) is aliased/collinear within this array, glm() silently
    # drops its row from summary(model)$coefficients, which would otherwise
    # shift a positional index and misattribute another term's stats to "var"
    if (is.null(model) || !"var" %in% rownames(summary(model)$coefficients)) {
        return(data.table(allele=test_allele,beta=NA_real_,se=NA_real_,pvalue=NA_real_))
    }

    coefs<-summary(model)$coefficients
    data.table(allele=test_allele,beta=coefs["var","Estimate"],se=coefs["var","Std. Error"],pvalue=coefs["var","Pr(>|z|)"])

}

# fits every selected lead allele together in one glm, so each allele's beta
# is mutually adjusted for all the other independent signals at once, rather
# than only for the ones selected before it (as in the stepwise rounds above)
fit_joint <- function(dat,covariate_cols,lead_alleles) {

    lead_here<-intersect(lead_alleles,colnames(dat))

    if (length(lead_here)==0) {
        return(data.table(allele=character(0),beta=numeric(0),se=numeric(0),pvalue=numeric(0)))
    }

    tmp<-dat[,c(covariate_cols,lead_here)]
    colnames(tmp)[1]<-"pheno"
    lead_idx<-(length(covariate_cols)+1):(length(covariate_cols)+length(lead_here))
    colnames(tmp)[lead_idx]<-paste0("lead_var",seq_along(lead_here))

    predictors<-setdiff(colnames(tmp),"pheno")
    f<-as.formula(paste("pheno ~ ",paste(predictors,collapse=" + ")))

    model<-tryCatch(glm(f,data=tmp,family=binomial),error=function(e) NULL)

    if (is.null(model)) {
        return(data.table(allele=lead_here,beta=NA_real_,se=NA_real_,pvalue=NA_real_))
    }

    coefs<-summary(model)$coefficients

    rbindlist(lapply(seq_along(lead_here),function(i){
        term<-paste0("lead_var",i)
        # as in fit_one: a lead allele aliased/collinear with another one in
        # this array (e.g. undetected LD) is silently dropped by glm() and
        # gets NA here rather than a misattributed coefficient
        if (!term %in% rownames(coefs)) {
            return(data.table(allele=lead_here[i],beta=NA_real_,se=NA_real_,pvalue=NA_real_))
        }
        data.table(allele=lead_here[i],beta=coefs[term,"Estimate"],se=coefs[term,"Std. Error"],pvalue=coefs[term,"Pr(>|z|)"])
    }))

}

## ---------------------------------------------------------------------
## 3- meta-analyse one round's per-array results (fixed-effect, as in
##    hla_metaanalysis.R / hla_independent_metaanalysis.R)
## ---------------------------------------------------------------------

run_meta <- function(beta,se,array) {

    keep <- !is.na(beta)
    n_keep <- sum(keep)

    if (n_keep==0) {
        return(list(beta_meta=NA_real_,se_meta=NA_real_,pvalue_meta=NA_real_,het_pvalue_meta=NA_real_))
    }

    if (n_keep==1) {
        # heterogeneity is undefined with a single contributing array; report
        # its estimate directly instead of calling metagen(), which returns
        # pval.Q as a logical NA (not numeric) when there is nothing to test
        # for heterogeneity - mixed with numeric pval.Q from other alleles
        # that have >=2 contributing arrays, that breaks the by=allele rbind
        b<-beta[keep]; s<-se[keep]
        return(list(beta_meta=as.double(b),se_meta=as.double(s),pvalue_meta=as.double(2*pnorm(-abs(b/s))),het_pvalue_meta=NA_real_))
    }

    fixed <- metagen(TE = beta[keep],
                    seTE = se[keep],
                    studlab = array[keep],
                    common = TRUE,
                    random = FALSE, control=list(maxiter=1000))

    list(beta_meta=as.double(fixed$TE.common),se_meta=as.double(fixed$seTE.common),pvalue_meta=as.double(fixed$pval.common),het_pvalue_meta=as.double(fixed$pval.Q))
}

## ---------------------------------------------------------------------
## 4- forward stepwise selection: keep conditioning on the current best
##    remaining allele until nothing is left below pval_threshold
## ---------------------------------------------------------------------

lead_alleles<-character(0)
selected<-data.table(round=integer(0),allele=character(0),beta_meta=numeric(0),se_meta=numeric(0),pvalue_meta=numeric(0),het_pvalue_meta=numeric(0))
primary_meta<-NULL # round 1's unconditional meta-analysis, kept for the final joint-model output
round<-0

repeat {

    round<-round+1

    if (round>max_rounds) {
        warning(paste0("Reached max_rounds (",max_rounds,") with alleles still below threshold; stopping"))
        break
    }

    print(paste0("Round ",round,": conditioning on ",if(length(lead_alleles)==0) "none (primary scan)" else paste(lead_alleles,collapse=", ")))

    dat_round<-rbindlist(lapply(names(array_data),function(array){

        ad<-array_data[[array]]
        candidate_alleles<-setdiff(ad$allele_cols,lead_alleles)

        if (length(candidate_alleles)==0) return(NULL)

        res<-foreach(test_allele=candidate_alleles,.combine=rbind) %dopar% {
            fit_one(ad$dat,ad$covariate_cols,lead_alleles,test_allele)
        }

        res<-as.data.table(res)
        res$array<-array
        res

    }),use.names=TRUE,fill=TRUE)

    dat_round_meta<-dat_round[,run_meta(beta,se,array),by=allele]

    fwrite(dat_round_meta,paste0(path_gwas,"HLA/metaanalysis/",anc_ref,"_",pheno,"_",digitnum,"D_stepwise_round",round,".tsv.gz"),
    col.names=T,row.names=F,quote=F,sep="\t")

    # round 1 conditions on nothing, so this is every allele's original,
    # unconditional effect size - saved here so it can be reported alongside
    # each selected allele's joint (mutually-adjusted) effect at the end
    if (round==1) {
        primary_meta<-copy(dat_round_meta)
    }

    dat_round_meta<-dat_round_meta[!is.na(pvalue_meta)]

    if (nrow(dat_round_meta)==0) {
        print("No remaining alleles with a valid meta-analysis p-value; stopping")
        break
    }

    # # only retain those with no significant meta heterogeneity
    # dat_round_meta_tmp<-dat_round_meta[which(dat_round_meta$het_pvalue_meta>1E-3),]
    # best<-dat_round_meta_tmp[which.min(pvalue_meta)]

    best<-dat_round_meta[which.min(pvalue_meta)]


    if (best$pvalue_meta >= pval_threshold) {
        print(paste0("Best remaining allele ",best$allele," has p = ",best$pvalue_meta," >= threshold ",pval_threshold,"; stopping"))
        break
    }

    print(paste0("Adding independent lead variant: ",best$allele," (p = ",best$pvalue_meta,")"))

    selected<-rbind(selected,data.table(round=round,allele=best$allele,beta_meta=best$beta_meta,se_meta=best$se_meta,pvalue_meta=best$pvalue_meta,het_pvalue_meta=best$het_pvalue_meta))
    lead_alleles<-c(lead_alleles,best$allele)

}

fwrite(selected,paste0(path_gwas,"HLA/metaanalysis/",anc_ref,"_",pheno,"_",digitnum,"D_stepwise_selected_lead_alleles.tsv.gz"),
col.names=T,row.names=F,quote=F,sep="\t")

## ---------------------------------------------------------------------
## 5- final joint model: fit all selected lead alleles together in a
##    single glm per array (mutually adjusted for each other, not just for
##    the alleles selected before them), then meta-analyse that joint
##    effect across arrays
## ---------------------------------------------------------------------


if (length(lead_alleles)==0) {

    print("No independent lead alleles were selected; skipping the joint model")

} else {

    print(paste0("Fitting the final joint model with all ",length(lead_alleles)," selected lead alleles together: ",paste(lead_alleles,collapse=", ")))

    dat_joint<-rbindlist(lapply(names(array_data),function(array){

        ad<-array_data[[array]]
        res<-fit_joint(ad$dat,ad$covariate_cols,lead_alleles)

        if (nrow(res)==0) return(NULL)

        res$array<-array
        res

    }),use.names=TRUE,fill=TRUE)

    dat_joint_meta<-dat_joint[,run_meta(beta,se,array),by=allele]
    setnames(dat_joint_meta,
        c("beta_meta","se_meta","pvalue_meta","het_pvalue_meta"),
        c("beta_meta_joint_conditional","se_meta_joint_conditional","pvalue_meta_joint_conditional","het_pvalue_meta_joint_conditional"))

    # add each allele's original, unconditional effect (round 1's primary
    # scan) alongside its joint (mutually-adjusted) effect, for comparison
    unconditional<-primary_meta[allele %in% lead_alleles,.(allele,beta_unconditional=beta_meta,se_unconditional=se_meta,pvalue_unconditional=pvalue_meta,het_pvalue_unconditional=het_pvalue_meta)]
    dat_joint_meta<-merge(dat_joint_meta,unconditional,by="allele",all.x=TRUE)

    # record the stepwise round each allele was added at, so the joint
    # (mutually-adjusted) output can be read alongside its selection order
    dat_joint_meta<-merge(dat_joint_meta,selected[,.(allele,round)],by="allele",all.x=TRUE)


    fwrite(dat_joint_meta,paste0(path_gwas,"HLA/metaanalysis/",anc_ref,"_",pheno,"_",digitnum,"D_stepwise_joint_meta.tsv.gz"),
    col.names=T,row.names=F,quote=F,sep="\t")

}


q("no")
