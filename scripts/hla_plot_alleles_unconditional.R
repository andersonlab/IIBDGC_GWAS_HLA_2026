# Author: Laura Fachal, Wellcome Sanger Institute (ORCID: 0000-0002-7256-9752)

# hla_plot_alleles_unconditional.R - README step 8.
#
# One figure per phenotype with every gene in it: the unconditional association
# of every 4-digit classical allele (round 1 of hla_independent_signals_stepwise.R,
# README step 7), -log10 p by gene, the top allele labelled. Writes
# plots/HLA_figure_alleles_<pheno>.png.
#
# Replaces hla_plot_results.R (now in deprecated/ (not in the public repo)), which plotted every stepwise
# round and the per-gene amino acid searches informed by them.
#
# Usage: Rscript hla_plot_alleles_unconditional.R <ancestry> <digitnum> <pheno> [pvalue_threshold]

# # singularity exec iibdgc_postprocess_10_singularity.sif   # 15 or later: ggbreak

# MEM=2000
# bsub -Is -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" R

path_gwas<-"/path/to/ibdgwas/IIBDGC/"

library(data.table)
library(ggplot2)
if (!requireNamespace("ggbreak", quietly=TRUE)) {
    stop("ggbreak not installed - install.packages('ggbreak')")
}


args <- commandArgs(T)
if (length(args) < 3) {
    stop("Usage: hla_plot_alleles_unconditional.R <ancestry> <digitnum> <pheno> [pvalue_threshold]")
}

anc_ref<-as.character(args[1])
digitnum<-as.numeric(args[2])
pheno<-as.character(args[3])

# # # To test:
# anc_ref<-"European"
# digitnum<-"4"
# pheno<-"uc"
# pval_threshold<-5e-8

if (length(args) > 3) {
    pval_threshold<-as.numeric(args[4])
}

pval_threshold <- if (length(args) >= 4) as.double(args[4]) else 5e-8

print(anc_ref)
print(digitnum)
print(pheno)

# Split y axis (ggbreak::scale_y_break). When the top hit dwarfs everything else
# (DRB1*01:03 at -log10 p ~92 in cd and ~140 in uc, the next ones below ~27 and
# ~65), a linear axis squeezes every other significant allele into the bottom of
# the panel. The axis is then split: a lower segment from 0 to a round-number cut
# just above the remaining points, and an upper segment, TOP_BAND of the lower
# one's height, around the top hit only. A panel is split only when the top hit
# is more than SQUASH_RATIO times the next highest point.
SQUASH_RATIO<-2
TOP_BAND<-0.5

cols<-c("#A40000FF", "#16317DFF", "#007E2FFF", "#FFCD12FF", "#B86092FF", "#721B3EFF", "#00B7A7FF", "grey")

# Only the unconditional scan is plotted: round 1 of hla_independent_signals_stepwise.R
# (README step 7), which conditions on nothing. The later rounds of the allele
# stepwise search, and the per-gene amino acid searches informed by it
# (hla_aa_independent_signals_stepwise_informed_by_alleles.R, deprecated - even
# its round 1 conditions on the other genes' lead alleles), are no longer used:
# fine-mapping is the formal amino acid analysis (hla_fine_mapping_README.md).
read_unconditional<-function(){
  file<-paste0(path_gwas,"HLA/metaanalysis/",anc_ref,"_",pheno,"_",digitnum,"D_stepwise_round1.tsv.gz")
  if(!file.exists(file)) stop("no unconditional scan for ",pheno,": ",file," (README step 7)")
  dat<-fread(file,head=T)
  dat<-dat[!is.na(dat$pvalue_meta),]
  dat$gene<-gsub("\\*.*","",gsub("HLA-4D-","",dat$allele))
  dat$label<-ifelse(dat$pvalue_meta==min(dat$pvalue_meta),gsub("HLA-4D-","",dat$allele),NA)
  # direction of effect: beta_meta is the log odds ratio per copy of the allele
  dat$effect<-factor(ifelse(dat$beta_meta>0, "risk", "protective"), levels=c("risk", "protective"))
  dat
}

make_panel<-function(dat, title, subtitle, gene_cols, all_genes){
  if(is.null(dat) || nrow(dat)==0) return(ggplot()+theme_void())

  y<- -log10(dat$pvalue_meta)
  y<-y[is.finite(y)]
  top<-max(y)
  rest<-if(length(y)>1) max(y[-which.max(y)]) else 0

  split<-rest>0 && top>SQUASH_RATIO*rest
  if(split){
    # lower segment up to a round number just above the remaining points; the
    # upper one centred on the top hit, wide enough that the point is not clipped
    cut<-max(pretty(c(0, rest*1.1), n=4))
    d<-max(2, 0.15*top)
    upper<-max(cut+1, top-d)
    y_scale<-scale_y_continuous(limits=c(0, top+d), breaks=pretty(c(0, cut), n=4))
  } else {
    y_scale<-scale_y_continuous(limits=ceiling(c(0, top*1.5)))
  }

  p<-ggplot(dat, aes(x=gene, y=-log10(pvalue_meta), color=gene, fill=gene, shape=effect)) +
    geom_point(
      position=position_jitter(width=.2, seed=0),
      size=3, alpha=.5
    ) +
    # beside the point rather than above it, so it stays inside the upper segment
    geom_text(
      aes(label=ifelse(is.na(label), NA, paste0(label, "  "))),
      position=position_jitter(width=.2, seed=0),
      color="black", hjust=1, vjust=0.5, fontface="bold", na.rm=TRUE, size=2.5
    ) +
    geom_hline(yintercept=-log10(pval_threshold), linetype="dotted", color="grey") +
    scale_color_manual(values=gene_cols, limits=all_genes, drop=FALSE, guide="none") +
    scale_fill_manual(values=gene_cols, limits=all_genes, drop=FALSE, guide="none") +
    scale_x_discrete(expand=expansion(add=0.5)) +
    scale_shape_manual(
      values=c(risk=24, protective=25), drop=FALSE, name=NULL,
      labels=c(risk="risk (beta > 0)", protective="protective (beta < 0)"),
      guide=guide_legend(override.aes=list(fill="grey60", color="grey40", alpha=1, size=2))
    ) +
    y_scale +
    labs(title=title, subtitle=subtitle, x="Gene", y=expression(-log[10](italic(p)))) +
    theme_classic() +
    # ggbreak draws a second y axis on the right; keep only the left one
    theme(axis.text.y.right=element_blank(), axis.ticks.y.right=element_blank(), axis.line.y.right=element_blank())
  if(split) p<-p + ggbreak::scale_y_break(c(cut, upper), scales=TOP_BAND, ticklabels=round(top), space=0.1)
  p
}

dat<-read_unconditional()
all_genes<-sort(unique(dat$gene))
gene_cols<-setNames(rep(cols, length.out=length(all_genes)), all_genes)

cat(sprintf("%s %s: %d alleles, %d below %g\n", anc_ref, pheno, nrow(dat), sum(dat$pvalue_meta<pval_threshold), pval_threshold))

ggsave(
  paste0("~/git/IIBDGC_GWAS_HLA_2026/plots/HLA_figure_alleles_",pheno,".png"),
  make_panel(dat, paste0("Classical alleles - ",toupper(pheno)), "marginal association", gene_cols, all_genes) +
    theme(legend.position="right", legend.text=element_text(size=7), legend.key.size=unit(3, "mm"), legend.margin=margin(0, 0, 0, -4)),
  width = 70,
  height = 30,
  dpi = 400,
  units = c("mm"),
  limitsize = T,scale=2
)

q("no")
