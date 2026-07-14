rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/PRS-regression")

library(dplyr)
library(tidyr)
library(data.table)
library(nlme)
library(broom.mixed)
library(R2MLwiN)

options(MLwiN_path = "C:/Program Files/MLwiN v3.13/mlwin.exe")

df <- readRDS(paste0(filestore,"df_with_straw_full.rds"))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))

ids_with_epds <- tmp %>%
  group_by(aln) %>%
  summarise(has_non_na_epds = any(!is.na(epds_binary_with_meds)), .groups = "drop") %>%
  filter(has_non_na_epds) %>%
  pull(aln) # Extract the IDs

tmp <- tmp %>% filter(aln %in% ids_with_epds) %>%
  select(aln,time_point,date,age,epds_prorated,epds_binary_with_meds,epds_binary_with_meds_broad,stage)

# Format all variables
colnames(tmp)

# Numeric variables
tmp$epds_prorated <- as.numeric(tmp$epds_prorated)
tmp$epds_binary_with_meds <- as.numeric(tmp$epds_binary_with_meds)
tmp$epds_binary_with_meds_broad <- as.numeric(tmp$epds_binary_with_meds_broad)
tmp$age <- as.numeric(tmp$age)

# Add in PCAs
pcs <- fread(paste0(filestore,"prs_v2/data.eigenvec"))
colnames(pcs) <- c("aln","IID",paste0("PC_",seq(1,ncol(pcs)-2,1)))
pcs <- pcs %>% select(aln,paste0("PC_",1:10))
pcs$aln <- sub("M$", "", pcs$aln)
pcs$aln <- as.numeric(pcs$aln)

tmp <- tmp %>% left_join(pcs)

# Format results
results <- as.data.frame(matrix(ncol = 5,nrow = 0))
colnames(results) <- c("prs_p_value","n_snps","OR","ci","P")

# Add in PRS
prs_p_value <- c("5_e_-08","1_e_-06","1_e_-04","1_e_-03","1_e_-02","0_05","0_1","0_2","0_3","0_4","0_5","1")
prs_colname <- c("5e-08","1e-06","0.0001","0.001","0.01","0.05","0.1","0.2","0.3","0.4","0.5","1")
prs_nsnp <- c("5e-08","1e-06","1e-04","0.001","0.01","0.05","0.1","0.2","0.3","0.4","0.5","1")

tmp_peri <- tmp %>% filter(stage == "menopause_transition")

for(i in 1:12){
  nsnp <- fread(paste0(filestore,"prs_v2/prs_scores_",prs_p_value[i],".prsice"))
  
  prs <- fread(paste0(filestore,"prs_v2/prs_scores_",prs_p_value[i],".all_score"))
  replace <- prs_colname[i]
  
  prs <- prs %>% select(FID,paste0("Pt_",replace)) %>% rename("aln" = "FID",
                                               "prs" = paste0("Pt_",replace))
  
  prs$aln <- gsub("M$","",prs$aln)
  prs$aln <- as.numeric(prs$aln)
  tmp_peri <- tmp_peri %>% left_join(prs)
  
  # Run model
  model <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + prs
                    + age
                    + PC_1 + PC_2 + PC_3 + PC_4 +
                      PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10
                    + (1 | aln),
                    D = "Binomial",
                    data = tmp_peri)
  
  coefs <- model@FP[2] 
  se <- sqrt(diag(model@FP.cov))[2]
  z_values <- coefs / se
  p_values <- 2 * (1 - pnorm(abs(z_values)))
  ci_lower = round(exp(as.numeric(model@FP[2] - 1.96 * se)),2)
  ci_upper = round(exp(as.numeric(model@FP[2] + 1.96 * se)),2)
  ci <- paste0(ci_lower, "-",ci_upper)
 
  results <- rbind(results, data.frame(
    prs_p_value = replace,
    n_snps = nsnp$Num_SNP[which(nsnp$Threshold == prs_nsnp[i])],
    OR = round(exp(as.numeric(model@FP[2])),2),
    ci = ci,
    P = as.numeric(p_values)))
  
  tmp_peri$prs <- NULL
  
}


write.csv(results,"results/supp-table-prs-regression-all-p-values-peri.csv",row.names = F)

tmp_post <- tmp %>% filter(stage == "post_menopause")

# Format results
results <- as.data.frame(matrix(ncol = 5,nrow = 0))
colnames(results) <- c("prs_p_value","n_snps","OR","ci","P")

for(i in 1:12){
  nsnp <- fread(paste0(filestore,"prs_v2/prs_scores_",prs_p_value[i],".prsice"))
  
  prs <- fread(paste0(filestore,"prs_v2/prs_scores_",prs_p_value[i],".all_score"))
  replace <- prs_colname[i]
  
  prs <- prs %>% select(FID,paste0("Pt_",replace)) %>% rename("aln" = "FID",
                                                              "prs" = paste0("Pt_",replace))
  
  prs$aln <- gsub("M$","",prs$aln)
  prs$aln <- as.numeric(prs$aln)
  tmp_post <- tmp_post %>% left_join(prs)
  
  # Run model
  model <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + prs
                    + age
                    + PC_1 + PC_2 + PC_3 + PC_4 +
                      PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10
                    + (1 | aln),
                    D = "Binomial",
                    data = tmp_post)
  
  coefs <- model@FP[2] 
  se <- sqrt(diag(model@FP.cov))[2]
  z_values <- coefs / se
  p_values <- 2 * (1 - pnorm(abs(z_values)))
  ci_lower = round(exp(as.numeric(model@FP[2] - 1.96 * se)),2)
  ci_upper = round(exp(as.numeric(model@FP[2] + 1.96 * se)),2)
  ci <- paste0(ci_lower, "-",ci_upper)
  
  results <- rbind(results, data.frame(
    prs_p_value = replace,
    n_snps = nsnp$Num_SNP[which(nsnp$Threshold == prs_nsnp[i])],
    OR = round(exp(as.numeric(model@FP[2])),2),
    ci = ci,
    P = as.numeric(p_values)))
  
  tmp_post$prs <- NULL
  
}


write.csv(results,"results/supp-table-prs-regression-all-p-values-post.csv",row.names = F)

