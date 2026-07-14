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

df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

tmp <- tmp %>% select(aln,time_point,date,age,epds_prorated,epds_binary_with_meds,epds_binary_with_meds_broad,stage)

# Format all variables
colnames(tmp)

# Numeric variables
tmp$epds_prorated <- as.numeric(tmp$epds_prorated)
tmp$epds_binary_with_meds <- as.numeric(tmp$epds_binary_with_meds)
tmp$epds_binary_with_meds_broad <- as.numeric(tmp$epds_binary_with_meds_broad)
tmp$age <- as.numeric(tmp$age)

# Add in PRS
prs <- fread(paste0(filestore,"prs_v2/prs_scores_0_1.all_score"))
prs <- prs %>% select(FID,Pt_0.1) %>% rename("aln" = "FID",
                                             "prs" = "Pt_0.1")
prs$aln <- gsub("M$","",prs$aln)
prs$aln <- as.numeric(prs$aln)
tmp <- tmp %>% left_join(prs)

# Add in PCAs
pcs <- fread(paste0(filestore,"prs_v2/data.eigenvec"))
colnames(pcs) <- c("aln","IID",paste0("PC_",seq(1,ncol(pcs)-2,1)))
pcs <- pcs %>% select(aln,paste0("PC_",1:10))
pcs$aln <- sub("M$", "", pcs$aln)
pcs$aln <- as.numeric(pcs$aln)

tmp <- tmp %>% left_join(pcs)

tmp <- tmp %>% select(aln,prs,epds_binary_with_meds,age,PC_1,PC_2,PC_3,PC_4,PC_5,PC_6,PC_7,PC_8,PC_9,PC_10,stage)
tmp <- tmp[complete.cases(tmp),]
length(unique(tmp$aln))

tmp_peri <- tmp %>% filter(stage == "menopause_transition")
tmp_post <- tmp %>% filter(stage == "post_menopause")

ever_depression <- tmp_peri %>%
  group_by(aln) %>%
  summarise(ever_depression = as.integer(any(epds_binary_with_meds == 1)))

table(ever_depression$ever_depression)
prop.table(table(ever_depression$ever_depression))

ever_depression <- tmp_post %>%
  group_by(aln) %>%
  summarise(ever_depression = as.integer(any(epds_binary_with_meds == 1)))

table(ever_depression$ever_depression)
prop.table(table(ever_depression$ever_depression))

results <- as.data.frame(matrix(ncol = 5,nrow = 0))
colnames(results) <- c("model","effect","ci","p","n")

# Run model for perimenopause
model <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + prs
                  + age
                  + PC_1 + PC_2 + PC_3 + PC_4 +
                    PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10
                  + (1 | aln),
                  D = "Binomial",
                  data = tmp_peri)
model

coefs <- model@FP[2] 
se <- sqrt(diag(model@FP.cov))[2]
z_values <- coefs / se
p_values <- 2 * (1 - pnorm(abs(z_values)))

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "peri",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_values,3)),
  n = model@Hierarchy[5]
))

# Run model for postmenopause
model <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + prs
                  + age
                  + PC_1 + PC_2 + PC_3 + PC_4 +
                    PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10
                  + (1 | aln),
                  D = "Binomial",
                  data = tmp_post)
model

coefs <- model@FP[2] 
se <- sqrt(diag(model@FP.cov))[2]
z_values <- coefs / se
p_values <- 2 * (1 - pnorm(abs(z_values)))

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "post",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_values,3)),
  n = model@Hierarchy[5]
))


write.csv(results,"results/main_prs_results.csv",row.names = F)
