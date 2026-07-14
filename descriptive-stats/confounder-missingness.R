rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(dplyr)
library(tidyr)
library(data.table)
library(nlme)
library(broom.mixed)
library(R2MLwiN)

options(MLwiN_path = "C:/Program Files/MLwiN v3.13/mlwin.exe")

df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Has an age at menopause
df <- df %>% filter(!is.na(age_menopause) & age_menopause >=40)
length(unique(df$aln))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))

ids_with_epds <- tmp %>%
  group_by(aln) %>%
  summarise(has_non_na_epds = any(!is.na(epds_binary_with_meds)), .groups = "drop") %>%
  filter(has_non_na_epds) %>%
  pull(aln) # Extract the IDs

tmp <- tmp %>% filter(aln %in% ids_with_epds) %>%
  select(aln,time_point,date,age,epds_binary_with_meds,age_menopause,ethnicity,age_menarche,
         social_class,education,material_hardship,social_support,smoking_status,bmi,alcohol_intake,stage)

tmp <- tmp[which(tmp$age - tmp$age_menopause<=8),]

# Missing baseline confounders
tmp1 <- tmp %>% 
  filter(!is.na(date) & !is.na(epds_binary_with_meds)) %>%
  select(aln,ethnicity,social_class,education,age_menarche) %>% distinct()

length(unique(tmp1$aln))

missing_pct <- sapply(tmp1, function(x) mean(is.na(x)) * 100)
missing_df <- data.frame(
  Variable = names(missing_pct),
  Missing_Percentage = round(missing_pct, 2)
)

row.names(missing_df) <- NULL

# Missing timevarying confounders
tmp2 <- tmp %>% 
  filter(!is.na(date) & !is.na(epds_binary_with_meds)) %>%
  select(epds_binary_with_meds,material_hardship,social_support,smoking_status,bmi,alcohol_intake) 

missing_pct_2 <- sapply(tmp2, function(x) mean(is.na(x)) * 100)
missing_df_2 <- data.frame(
  Variable = names(missing_pct_2),
  Missing_Percentage = round(missing_pct_2, 2)
)

row.names(missing_df_2) <- NULL

missing_df <- rbind(missing_df,missing_df_2)

# Number removed due to missingness
tmp4 <- tmp %>% select(aln,date,age_menopause,epds_binary_with_meds,
                      ethnicity,social_class,education,age_menarche,
                      material_hardship,social_support,smoking_status,bmi,alcohol_intake)

tmp4 <- tmp4[complete.cases(tmp4),]

length(unique(tmp$aln))
length(unique(tmp4$aln))
length(unique(tmp$aln)) - length(unique(tmp4$aln))

write.csv(missing_df, "descriptive-stats/tables/confounder_missingness.csv", row.names = F)

