rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(dplyr)
library(tidyr)
library(data.table)

df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Has an age at menopause
df <- df %>% filter(!is.na(age_menopause) & age_menopause >=40)
length(unique(df$aln))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

tmp <- tmp %>% select(aln,time_point,date,age,epds_binary_with_meds,age_menopause,ethnicity,age_menarche,
                      social_class,education,material_hardship,social_support,smoking_status,bmi,alcohol_intake,stage)

tmp <- tmp[which(tmp$age - tmp$age_menopause<=8),]

tmp_complete <- tmp[complete.cases(tmp),]
length(unique(tmp_complete$aln))

tmp_peri <- tmp_complete %>% filter(stage == "menopause_transition")
tmp_post <- tmp_complete %>% filter(stage == "post_menopause")


tmp_peri %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )

tmp_post %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )


age_meno <- tmp_peri %>% select(aln,age_menopause) %>% distinct()
mean(age_meno$age_menopause)
sd(age_meno$age_menopause)

age_meno <- tmp_post %>% select(aln,age_menopause) %>% distinct()
mean(age_meno$age_menopause)
sd(age_meno$age_menopause)


# PRS regression
df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

tmp <- tmp %>% select(aln,time_point,date,age,epds_binary_with_meds,stage)

# Add in PRS
prs <- fread(paste0(filestore,"prs_v2/prs_scores_0_1.all_score"))
prs <- prs %>% select(FID,Pt_0.1) %>% rename("aln" = "FID",
                                             "prs" = "Pt_0.1")
prs$aln <- gsub("M$","",prs$aln)
prs$aln <- as.numeric(prs$aln)
tmp <- tmp %>% left_join(prs)

tmp_complete <- tmp[complete.cases(tmp),]
length(unique(tmp_complete$aln))

tmp_complete %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )

tmp_peri <- tmp_complete %>% filter(stage == "menopause_transition")
tmp_post <- tmp_complete %>% filter(stage == "post_menopause")
length(unique(tmp_peri$aln))
length(unique(tmp_post$aln))

tmp_peri %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )

tmp_post %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )


# One-sample MR
df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Has an age at menopause
df_age_meno <- df %>% filter(!is.na(age_menopause) & age_menopause >=40)
length(unique(df_age_meno$aln))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df_age_meno %>% filter(stage %in% c("menopause_transition","post_menopause"))
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

tmp <- tmp %>% filter(age - age_menopause<=8) %>%
  select(aln,age_menopause,epds_binary_with_meds,stage)

# Add in PRS
prs <- fread(paste0(filestore,"prs_v2/prs_scores_5_e_-08.all_score"))
prs <- prs %>% select(FID,"Pt_5e-08") %>% rename("aln" = "FID",
                                                 "prs" = "Pt_5e-08")
prs$aln <- gsub("M$","",prs$aln)
prs$aln <- as.numeric(prs$aln)

tmp <- tmp %>% left_join(prs)

tmp_complete <- tmp[complete.cases(tmp),]
length(unique(tmp_complete$aln))

tmp_peri <- tmp_complete %>% filter(stage == "menopause_transition")
tmp_post <- tmp_complete %>% filter(stage == "post_menopause")
length(unique(tmp_peri$aln))
length(unique(tmp_post$aln))

tmp_peri %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )

tmp_post %>%
  count(aln) %>%                     # count rows per ID
  summarise(
    mean_rows = mean(n),
    sd_rows = sd(n)
  )

