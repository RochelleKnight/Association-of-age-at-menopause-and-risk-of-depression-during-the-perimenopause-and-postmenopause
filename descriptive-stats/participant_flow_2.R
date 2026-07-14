rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(dplyr)
library(tidyr)
library(data.table)

# Has at least one EPDS response
epds_colnames <- c("g","h","k","l","n","r","t","v","y","covid_v","mb")
epds <- read.csv(paste0(filestore,"epds_prorated_scores.csv"))
epds <- epds %>% select(aln,paste0("epds_prorated_",epds_colnames))

# Replace -1 with NA across all columns
epds <- epds %>%
  mutate(across(paste0("epds_prorated_",epds_colnames), ~ replace(., . == -1, NA)))

epds_long <- epds %>%
  pivot_longer(
    cols = starts_with("epds_prorated_"), # Columns to pivot
    names_to = "time_point",                      
    values_to = "epds_prorated"  
  )%>%
  mutate(time_point = (gsub("epds_prorated_", "", time_point)))

epds_long <- epds_long %>% filter(!is.na(epds_prorated))

# Has at least one EPDS
length(unique(epds_long$aln))

# STRAW analysis
straw1 <- readRDS(paste0(filestore,"straw_stages.rds"))
straw2 <- readRDS(paste0(filestore,"all_timepoints_with_straw.rds"))
straw2 <- straw2 %>% filter(!is.na(stage))
straw_ids <- unique(c(straw1$aln,straw2$aln))
length(straw_ids)

# Has menopausal stage
length(straw_ids)

# Has genotype data
prs <- fread(paste0(filestore,"prs_v2/prs_scores_0_1.all_score"))
prs <- prs %>% select(FID,Pt_0.1) %>% rename("aln" = "FID",
                                             "prs" = "Pt_0.1")
prs$aln <- gsub("M$","",prs$aln)
prs$aln <- as.numeric(prs$aln)

id1 <- unique(epds_long$aln)
id2 <- straw_ids
id3 <- prs$aln


# Has all three measures available
length(intersect(intersect(id1, id2), id3))
ids <- intersect(intersect(id1, id2), id3)

# Read in df with repeat EPDS measures
df <- readRDS(paste0(filestore,"analysis_df_full.rds"))
length(unique(df$aln))

df <- df %>% filter(aln %in% ids)
length(unique(df$aln))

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

# Censored for surgical menopause
ids <- unique(df$aln)

# PRS analysis
df <- readRDS(paste0(filestore,"df_with_straw_full_age_meno.rds"))
df <- df %>% filter(aln %in% ids)
df <- df %>% filter(!is.na(epds_binary_with_meds))

# Has at least one peri- or post-menopause EPDS measure
tmp <- df %>% filter(stage %in% c("menopause_transition","post_menopause"))

ids_with_epds <- tmp %>%
  group_by(aln) %>%
  summarise(has_non_na_epds = any(!is.na(epds_binary_with_meds)), .groups = "drop") %>%
  filter(has_non_na_epds) %>%
  pull(aln) # Extract the IDs

tmp <- tmp %>% filter(aln %in% ids_with_epds) %>%
  select(aln,age,epds_binary_with_meds,stage)


length(unique(df$aln)) - length(unique(tmp$aln))
length(unique(tmp$aln))

# MR analyses
# Has an age at menopause
fmp <- readRDS(paste0(filestore,"fmp_df.rds"))
fmp <- fmp %>% filter(!is.na(age_menopause))

ids_anm <- fmp$aln
id1 <- unique(tmp$aln)

fmp <- fmp %>% select(aln,age_menopause)
tmp <- tmp %>% left_join(fmp) %>% filter(!is.na(age_menopause))
length(unique(tmp$aln))
length(unique(tmp$aln[which(tmp$age_menopause < 40)]))

tmp <- tmp %>% filter(age_menopause >=40)

tmp2 <- tmp %>% filter(age - age_menopause <= 8)
length(unique(tmp$aln)) - length(unique(tmp2$aln))
