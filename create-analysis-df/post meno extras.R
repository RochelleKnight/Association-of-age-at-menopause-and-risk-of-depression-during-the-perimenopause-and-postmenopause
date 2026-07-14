# Add in STRAW categories
rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(lubridate)
library(dplyr)

df <- readRDS(paste0(filestore,"cohort_lmp_variables.rds"))
df <- df %>% select(aln,t4804,V4804,Y5083)

date_ages <- readRDS(paste0(filestore,"date_age_attendance.rds"))
date <- date_ages %>% select(aln,paste0("date_",c("t","v","y")))

df <- df %>% left_join(date)
df$date_post_meno <- NA_Date_

replace <- which(df$t4804 == 1)
df$date_post_meno[replace] <- df$date_t[replace]

replace <- which(df$V4804 == 1 & is.na(df$date_post_meno))
df$date_post_meno[replace] <- df$date_v[replace]

replace <- which(df$Y5083 == 1 & is.na(df$date_post_meno))
df$date_post_meno[replace] <- df$date_y[replace]

length(which(!is.na(df$date_post_meno)))

