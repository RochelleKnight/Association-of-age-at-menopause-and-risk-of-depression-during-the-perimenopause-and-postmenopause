# F-statistic calculation
rm(list = ls())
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

tmp_all <- tmp %>% filter(age - age_menopause<=8) %>%
  select(aln,age_menopause,epds_binary_with_meds)

tmp_all$epds_binary_any <- NA_integer_

for (i in unique(tmp_all$aln)) {
  
  tmp2 <- tmp_all %>% filter(aln == i)
  epds <- ifelse(any(tmp2$epds_binary_with_meds == 1),1,0)
  tmp_all$epds_binary_any[which(tmp_all$aln == i)] <- epds
}

tmp_all$epds_binary_with_meds <- NULL
tmp_all <- tmp_all %>% distinct()

# Add in PRS
prs <- fread(paste0(filestore,"prs_v2/prs_scores_5_e_-08.all_score"))
prs <- prs %>% select(FID,"Pt_5e-08") %>% rename("aln" = "FID",
                                                 "prs" = "Pt_5e-08")
prs$aln <- gsub("M$","",prs$aln)
prs$aln <- as.numeric(prs$aln)

tmp_all <- tmp_all %>% left_join(prs)

# Add in PCAs
pcs <- fread(paste0(filestore,"prs_v2/data.eigenvec"))
colnames(pcs) <- c("aln","IID",paste0("PC_",seq(1,ncol(pcs)-2,1)))
pcs <- pcs %>% select(aln,paste0("PC_",1:10))
pcs$aln <- sub("M$", "", pcs$aln)
pcs$aln <- as.numeric(pcs$aln)

pcs <- pcs %>%
  mutate(across(c(PC_1,PC_2,PC_3,PC_4,PC_5,PC_6,PC_7,PC_8,PC_9,PC_10), ~ round(.x, 5)))

tmp_all <- tmp_all %>% left_join(pcs)
tmp_all <- tmp_all[complete.cases(tmp_all),]


# Fit the null model with just the PCs
model <- lm(age_menopause ~ prs + PC_1 + PC_2 + PC_3 + PC_4 +
                   PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10, data = tmp_all)


r2 <- summary(model)$r.squared
summary(model)

(r2*(nrow(tmp_all)-2))/(1-r2)

