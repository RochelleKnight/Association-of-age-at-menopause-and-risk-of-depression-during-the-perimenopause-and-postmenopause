rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(dplyr)
library(tidyr)
library(data.table)

# Has at least one EPDS response
epds_colnames <- c("g","h","k","l","n","r","t","v","y","covid_v","mb")
epds_long <- readRDS(paste0(filestore,"antidepressant_use.rds"))

epds_long <- epds_long %>% filter(time_point %in% epds_colnames)
epds_long <- epds_long %>% filter(!is.na(epds_binary_with_meds))

# Has at least one EPDS
length(unique(epds_long$aln))

# Has an age at menopause
fmp <- readRDS(paste0(filestore,"fmp_df.rds"))
fmp <- fmp %>% filter(!is.na(age_menopause))
length(fmp$aln)

# Has both measures
id1 <- unique(epds_long$aln) 
id2 <- fmp$aln
length(intersect(id1, id2))  

ids <- intersect(id1,id2)

fmp <- fmp %>% filter(aln %in% ids)
length(which(fmp$age_menopause <40))

fmp <- fmp %>% filter(!is.na(age_menopause) & age_menopause >=40)
ids <- fmp$aln

# Observational analysis
df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))
length(unique(df$aln))

# Has an age at menopause
df <- df %>% filter(aln %in% ids)
length(unique(df$aln))

df <- df %>% filter(!is.na(epds_binary_with_meds))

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

length(unique(df$aln)) - length(unique(tmp$aln))

tmp2 <- tmp[which(tmp$age - tmp$age_menopause<=8),]
length(unique(tmp$aln)) - length(unique(tmp2$aln))
length(unique(tmp2$aln))

# STRAW analysis
straw <- readRDS(paste0(filestore,"straw_stages.rds"))

# Read in df with repeat EPDS measures
df <- readRDS(paste0(filestore,"analysis_df_full.rds"))
length(unique(df$aln))
table(df$age_menopause)

# Censor those who have had surgical menopause
surgical_menopause <- readRDS(paste0(filestore,"whole_cohort_surgical_menopause.rds"))

df <- df %>% left_join(surgical_menopause)
unique(df$exclude_participant)

# Exclude those participants who reported surgical menopause but gave no date or age at surgery
df <- df %>% filter(exclude_participant == 0)

# Censor all timepoints that follow surgical menopause
replace <- which(df$date >= df$periods_stopped_surgery_date)
colnames <- colnames(df)
colnames <- colnames[-which(colnames %in% c("aln","time_point","age_menopause","fmp","ethnicity","social_class","education","age_menarche","ever_hrt",
                                            "periods_stopped_surgery","periods_stopped_surgery_date","periods_stopped_surgery_age"))]

df[replace,colnames] <- NA

replace <- which(df$age >= df$periods_stopped_surgery_age)
df[replace,colnames] <- NA

df[,c("periods_stopped_surgery","periods_stopped_surgery_date","periods_stopped_surgery_age","exclude_participant")] <- NULL

df <- df %>% filter(!is.na(epds_prorated))
length(unique(df$aln))

