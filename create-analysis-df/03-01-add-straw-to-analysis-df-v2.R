# Add in STRAW categories
rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

options(MLwiN_path = "C:/Program Files/MLwiN v3.13/mlwin.exe")

# Read in df with repeat EPDS measures
df <- readRDS(paste0(filestore,"analysis_df_full_age_meno.rds"))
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

length(unique(df$aln))
nrow(df)/14
table(df$time_point)

# Read in STRAW df (based on LMP algorithm timepoints)
straw_long <- readRDS(paste0(filestore,"all_timepoints_with_straw.rds"))
table(straw_long$stage)

straw_long <- straw_long %>% select(aln,time_point,stage) %>%
  rename(timepoint_name = time_point)

df <- df %>% left_join(straw_long)

table(df$stage)
saveRDS(df, paste0(filestore,"df_with_straw_full_age_meno.rds"))

