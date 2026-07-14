rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(tableone)
library(dplyr)

# Full sample
df <- readRDS(paste0(filestore,"analysis_df_full.rds"))
observational_ids <- readRDS(paste0(filestore,"observational_ids.rds"))
prs_ids <- readRDS(paste0(filestore,"prs_ids.rds"))
mr_ids <- readRDS(paste0(filestore,"1smr_ids.rds"))

# Order variables
df$social_class <- factor(df$social_class,
                          levels = c("1","2","3","4","5","6"))

df$age_menarche <- factor(df$age_menarche,
                          levels = c("8_11_yrs","12_14_yrs","15_older_yrs"))


df$education <- factor(df$education,
                       levels = c("CSE_vocational_or_less","O_level","A-level_or_greater"))

df$anm_available <- 0
df$anm_available[which(df$aln %in% observational_ids)] <- 1
df$anm_available[which(df$aln %in% prs_ids)] <- 1
df$anm_available[which(df$aln %in% mr_ids)] <- 1

df <- df %>% select(aln,date,age,ethnicity,social_class,education,age_menarche,
                    material_hardship,social_support,smoking_status,bmi,alcohol_intake,anm_available)

df <- df[complete.cases(df), ]
length(unique(df$aln))

dup_baseline_dates <- df %>%
  group_by(aln) %>%
  mutate(first_date = min(date, na.rm = TRUE)) %>%
  filter(date == first_date) %>%      # keep only baseline records
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

dup_rows <- df %>%
  group_by(aln) %>%
  mutate(first_date = min(date, na.rm = TRUE)) %>%
  filter(date == first_date) %>%
  filter(n() > 1) %>%
  arrange(aln, date)

dup_rows <- dup_rows %>% 
  group_by(aln) %>% 
  slice_max(age)

dup_rows_1$first_date <- NULL

df <- anti_join(df, dup_rows)

df_baseline <- df %>% 
  group_by(aln) %>% 
  slice_min(date)

df_baseline <- df_baseline %>% select(aln,ethnicity,social_class,age_menarche,education,alcohol_intake,smoking_status,
                                      material_hardship,social_support,bmi,alcohol_intake,anm_available)

cat_vars <- c("ethnicity", "social_class", "education","age_menarche","smoking_status","alcohol_intake")

# Create Table 1 (one row per id assumed)
table1 <- CreateTableOne(vars = c("ethnicity", "social_class", "age_menarche", "education","alcohol_intake","smoking_status",
                                  "material_hardship","social_support","bmi"),
                         data = df_baseline,
                         factorVars = cat_vars,
                         strata = "anm_available")

print(table1, showAllLevels = TRUE)
write.csv(print(table1, showAllLevels = TRUE), "tables/table1_population_comparison.csv")

