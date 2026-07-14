# IV analysis
rm(list = ls())

library(OneSampleMR)
library(dplyr)
library(data.table)

source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/One-sample-MR")

df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Has an age at menopause
df_age_meno <- df %>% filter(!is.na(age_menopause) & age_menopause >=40)
length(unique(df_age_meno$aln))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df_age_meno %>% filter(stage %in% c("menopause_transition","post_menopause"))
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

tmp <- tmp %>% filter(age - age_menopause<=8) %>%
  select(aln,age_menopause,epds_binary_with_meds,stage)

# Only perimenopause timepoints
tmp_peri <- tmp %>% filter(stage == "menopause_transition")

tmp_peri$epds_binary_any <- NA_integer_

for (i in unique(tmp_peri$aln)) {
  
  tmp2 <- tmp_peri %>% filter(aln == i)
  epds <- ifelse(any(tmp2$epds_binary_with_meds == 1),1,0)
  tmp_peri$epds_binary_any[which(tmp_peri$aln == i)] <- epds
}

tmp_peri$epds_binary_with_meds <- NULL
tmp_peri <- tmp_peri %>% distinct()

# Only postmenopause timepoints
tmp_post <- tmp %>% filter(stage == "post_menopause") 

tmp_post$epds_binary_any <- NA_integer_

for (i in unique(tmp_post$aln)) {
  
  tmp2 <- tmp_post %>% filter(aln == i)
  epds <- ifelse(any(tmp2$epds_binary_with_meds == 1),1,0)
  tmp_post$epds_binary_any[which(tmp_post$aln == i)] <- epds
}

tmp_post$epds_binary_with_meds <- NULL
tmp_post <- tmp_post %>% distinct()

# Add in PRS
prs <- fread(paste0(filestore,"prs_v2/prs_scores_5_e_-08.all_score"))
prs <- prs %>% select(FID,"Pt_5e-08") %>% rename("aln" = "FID",
                                                 "prs" = "Pt_5e-08")
prs$aln <- gsub("M$","",prs$aln)
prs$aln <- as.numeric(prs$aln)

tmp_peri <- tmp_peri %>% left_join(prs)
tmp_post <- tmp_post %>% left_join(prs)

# Add in PCAs
pcs <- fread(paste0(filestore,"prs_v2/data.eigenvec"))
colnames(pcs) <- c("aln","IID",paste0("PC_",seq(1,ncol(pcs)-2,1)))
pcs <- pcs %>% select(aln,paste0("PC_",1:10))
pcs$aln <- sub("M$", "", pcs$aln)
pcs$aln <- as.numeric(pcs$aln)

pcs <- pcs %>%
  mutate(across(c(PC_1,PC_2,PC_3,PC_4,PC_5,PC_6,PC_7,PC_8,PC_9,PC_10), ~ round(.x, 5)))

tmp_peri <- tmp_peri %>% left_join(pcs)
tmp_peri <- tmp_peri[complete.cases(tmp_peri),]

tmp_post <- tmp_post %>% left_join(pcs)
tmp_post <- tmp_post[complete.cases(tmp_post),]

table(tmp_peri$epds_binary_any)
prop.table(table(tmp_peri$epds_binary_any))

table(tmp_post$epds_binary_any)
prop.table(table(tmp_post$epds_binary_any))

results <- as.data.frame(matrix(ncol = 5,nrow = 0))
colnames(results) <- c("model","effect","ci","p","n")

# Run model for perimenopause
formula_fit <- as.formula(paste("epds_binary_any ~ age_menopause + PC_1 + PC_2 + PC_3 + PC_4 + PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10 | prs + PC_1 + PC_2 + PC_3 + PC_4 + PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10"))
tsri_fit <- tsri(formula_fit, data = tmp_peri, link = "logit")
summary(tsri_fit)

s <- summary(tsri_fit)

coefs <- s$smry$coefficients[14,1]
se <- s$smry$coefficients[14,2]
p_value <- s$smry$coefficients[14,4]

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "peri",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_value,3)),
  n = nrow(tmp_peri)
))

# Run model for postmenopause
formula_fit <- as.formula(paste("epds_binary_any ~ age_menopause + PC_1 + PC_2 + PC_3 + PC_4 + PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10 | prs + PC_1 + PC_2 + PC_3 + PC_4 + PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10"))
tsri_fit <- tsri(formula_fit, data = tmp_post, link = "logit")
summary(tsri_fit)

s <- summary(tsri_fit)

coefs <- s$smry$coefficients[14,1]
se <- s$smry$coefficients[14,2]
p_value <- s$smry$coefficients[14,4]

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "post",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_value,3)),
  n = nrow(tmp_post)
))

write.csv(results,"results/main_one-sample-mr-results.csv",row.names = F)

