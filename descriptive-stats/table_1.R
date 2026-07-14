# Table 1
rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(dplyr)
library(tableone)

df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))

# Order variables
df$social_class <- factor(df$social_class,
                          levels = c("1","2","3","4","5","6"))

df$age_menarche <- factor(df$age_menarche,
                          levels = c("8_11_yrs","12_14_yrs","15_older_yrs"))


df$education <- factor(df$education,
                       levels = c("CSE_vocational_or_less","O_level","A-level_or_greater"))

df$smoking_status <- factor(df$smoking_status,
                             levels = c("Never","Ever","Current"))

df$alcohol_intake <- factor(df$alcohol_intake,
                             levels = c("Never or ≤4 times/month","2–3 times/week","≥ 4 times/week"))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

# Observational ids
ids <- readRDS(paste0(filestore,"observational_ids.rds"))

tmp_obs <- tmp %>% filter(aln %in% ids) %>%
  select(aln,time_point,date,age,epds_binary_with_meds,age_menopause,ethnicity,age_menarche,
         social_class,education,material_hardship,social_support,smoking_status,bmi,alcohol_intake,stage)

tmp_obs <- tmp_obs[complete.cases(tmp_obs),]

tmp_obs <- tmp_obs[which(tmp_obs$age - tmp_obs$age_menopause<=8),]

ever_depression <- tmp_obs %>%
  group_by(aln) %>%
  summarise(ever_depression = as.integer(any(epds_binary_with_meds == 1)))

table(ever_depression$ever_depression)

tmp_obs <- tmp_obs %>% left_join(ever_depression)

tmp_baseline <- tmp_obs %>% 
  group_by(aln) %>% 
  slice_min(date)  


cat_vars <- c("ethnicity", "social_class", "education","age_menarche","ever_depression")

# Create Table 1 (one row per id assumed)
table1 <- CreateTableOne(vars = c("ever_depression","age_menopause","ethnicity", "social_class", "age_menarche", "education",
                                  "alcohol_intake","smoking_status","material_hardship","social_support","bmi"),
                         data = tmp_baseline,
                         factorVars = cat_vars)

print(table1, showAllLevels = TRUE)
write.csv(print(table1, showAllLevels = TRUE), "tables/table1_observational.csv")

# PRS ids
ids <- readRDS(paste0(filestore,"prs_ids.rds"))

tmp_prs <- tmp %>% filter(aln %in% ids) %>%
  select(aln,time_point,date,age,epds_binary_with_meds,age_menopause,ethnicity,age_menarche,
         social_class,education,material_hardship,social_support,smoking_status,bmi,alcohol_intake,stage)


tmp_baseline <- tmp_prs %>% 
  group_by(aln) %>% 
  slice_min(date)  


cat_vars <- c("ethnicity", "social_class", "education","age_menarche")

# Create Table 1 (one row per id assumed)
table1 <- CreateTableOne(vars = c("age_menopause","ethnicity", "social_class", "age_menarche", "education",
                                  "alcohol_intake","smoking_status","material_hardship","social_support","bmi"),
                         data = tmp_baseline,
                         factorVars = cat_vars)

print(table1, showAllLevels = TRUE)
write.csv(print(table1, showAllLevels = TRUE), "tables/table1_prs.csv")

# One-sample MR ids
ids <- readRDS(paste0(filestore,"mr_ids.rds"))

tmp_mr <- tmp %>% filter(aln %in% ids) %>%
  select(aln,time_point,date,age,epds_binary_with_meds,age_menopause,ethnicity,age_menarche,
         social_class,education,material_hardship,social_support,smoking_status,bmi,alcohol_intake,stage)

length(unique(tmp_mr$aln))

tmp_baseline <- tmp_mr %>% 
  group_by(aln) %>% 
  slice_min(date)  


cat_vars <- c("ethnicity", "social_class", "education","age_menarche")

# Create Table 1 (one row per id assumed)
table1 <- CreateTableOne(vars = c("age_menopause","ethnicity", "social_class", "age_menarche", "education",
                                  "alcohol_intake","smoking_status","material_hardship","social_support","bmi"),
                         data = tmp_baseline,
                         factorVars = cat_vars)

print(table1, showAllLevels = TRUE)
write.csv(print(table1, showAllLevels = TRUE), "tables/table1_mr.csv")


