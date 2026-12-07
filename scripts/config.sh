# Author: Laura Fachal
# Institution: Wellcome Sanger Institute
# ORCID: https://orcid.org/0000-0002-7256-9752
#
# config.sh - shared settings for README.md and hla_fine_mapping_README.md.
#
# Sourced at the top of their code blocks, so the study lists, paths and
# ancestries are written in one place:
#
#   source /path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts/config.sh

path_gwas=/path/to/ibdgwas/IIBDGC/
scripts=/path/to/user/git/IIBDGC_GWAS_HLA_2026/scripts
fm=${path_gwas}HLA/result/fine_mapping

anc_samples=(eur noneur)

# Every study extracted and lifted over (README steps 1-2). niddk_old_gwas is
# listed here only: it goes through steps 1-2 but is not used from step 4 on.
studies_all=(all_hce niddk_old_gwas australia_omniexome gwas1 gwas2 pittsburgh_gsa spain_gsa italy_gsa kiel_austria_sibdcs_gsa netherlands_gsa slovenia_gsa sweden_gsa niddk_broad_gsa niddk_feinstein_gsa basque_gsa lithuania_gsa belgium_louis_gsa belgium_franchimont_gsa belgium_vermeire_gsa prism_nfe_gsa prism_nfe_gwas finland_illugwas german_affy6_old_gwas norway_affy6_old_gwas belgium_inf1_old_gwas belgium_inf2_old_gwas swedish_uc_old_gwas mccauley_gsa ccfa_gsa cedars_gsa bernstein_gsa farkkila_gsa franchimont_gsa franke_gsa helmsley_prism_gsa helmsley_xavier_prism_gsa hyams_protect_gsa lewis_sparc_gsa mccauley_new_gsa mcgovern_gsa moayyedi_imagine_gsa newberry_share_gsa niddk_cho_gsa niddk_duerr_gsa niddk_rioux_gsa niddk_silverberg_gsa palotie_hus_gsa pekow_share_gsa rioux_igenomed_gsa sands_msccr_gsa stampfer_gsa vermeire_gsa weersma_gsa xavier_prism_gsa xavier_share_gsa)

# The studies imputed and analysed: HIBAG (step 4), HLA-TAPAS (step 5), the
# cross-study merge (5.3, 5.4) and amino acid fine-mapping. studies_all less
# niddk_old_gwas.
#
# NOTE: README step 4 used to say "excluded: niddk_old_gwas,
# belgium_inf1_old_gwas, belgium_inf2_old_gwas, swedish_uc_old_gwas", but the
# last three have been in this list in every copy of it (README steps 4, 5.1,
# 5.2 and fine-mapping 0.1, 0.2), so they were imputed and merged. Unresolved -
# the list is kept as it was run.
studies=(all_hce australia_omniexome gwas1 gwas2 pittsburgh_gsa spain_gsa italy_gsa kiel_austria_sibdcs_gsa netherlands_gsa slovenia_gsa sweden_gsa niddk_broad_gsa niddk_feinstein_gsa basque_gsa lithuania_gsa belgium_louis_gsa belgium_franchimont_gsa belgium_vermeire_gsa prism_nfe_gsa prism_nfe_gwas finland_illugwas german_affy6_old_gwas norway_affy6_old_gwas belgium_inf1_old_gwas belgium_inf2_old_gwas swedish_uc_old_gwas mccauley_gsa ccfa_gsa cedars_gsa bernstein_gsa farkkila_gsa franchimont_gsa franke_gsa helmsley_prism_gsa helmsley_xavier_prism_gsa hyams_protect_gsa lewis_sparc_gsa mccauley_new_gsa mcgovern_gsa moayyedi_imagine_gsa newberry_share_gsa niddk_cho_gsa niddk_duerr_gsa niddk_rioux_gsa niddk_silverberg_gsa palotie_hus_gsa pekow_share_gsa rioux_igenomed_gsa sands_msccr_gsa stampfer_gsa vermeire_gsa weersma_gsa xavier_prism_gsa xavier_share_gsa)
