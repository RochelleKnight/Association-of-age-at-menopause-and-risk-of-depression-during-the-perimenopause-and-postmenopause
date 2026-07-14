### History of antidepressants
rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/create-analysis-df")

library(haven)
library(dplyr)
library(tidyr)

# Load cohort data set
df <- read_dta(paste0(filestore,"cohort.dta"))
df <- as.data.frame(df)

# Questionnaire F
table(df$f063, useNA = "always")
unique(df$f063)

df <- df %>% mutate(history_antidepressants_f = case_when(f063 %in% c(1,2,3) ~ 1,
                                                        f063 == 4 ~ 0, 
                                                        TRUE ~ NA_integer_))

# Questionnaire G
table(df$g049, useNA = "always")
unique(df$g049)

df <- df %>% mutate(history_antidepressants_g = case_when(g049 %in% c(1,2,3) ~ 1,
                                                          g049 == 4 ~ 0, 
                                                          TRUE ~ NA_integer_))

# Questionnaire H
table(df$h039, useNA = "always")
unique(df$h039)

df <- df %>% mutate(history_antidepressants_h = case_when(h039 %in% c(1,2,3) ~ 1,
                                                          h039 == 4 ~ 0, 
                                                          TRUE ~ NA_integer_))

# Questionnaire J
table(df$j044, useNA = "always")
unique(df$j044)

df <- df %>% mutate(history_antidepressants_j = case_when(j044 %in% c(1,2,3) ~ 1,
                                                          j044 == 4 ~ 0, 
                                                          TRUE ~ NA_integer_))

# Questionnaire K
table(df$k1044, useNA = "always")
unique(df$k1044)

df <- df %>% mutate(history_antidepressants_k = case_when(k1044 %in% c(1,2,3) ~ 1,
                                                          k1044 == 4 ~ 0, 
                                                          TRUE ~ NA_integer_))

# Questionnaire L
table(df$l3044, useNA = "always")
unique(df$l3044)

df <- df %>% mutate(history_antidepressants_l = case_when(l3044 %in% c(1,2,3) ~ 1,
                                                          l3044 == 4 ~ 0, 
                                                          TRUE ~ NA_integer_))

# Questionnaire P
table(df$p1054, useNA = "always")
unique(df$p1054)

df <- df %>% mutate(history_antidepressants_p = case_when(p1054 %in% c(1,2,3) ~ 1,
                                                          p1054 == 4 ~ 0, 
                                                          TRUE ~ NA_integer_))

df1 <- df %>% select(aln,starts_with("history_antidepressants_"))

df1 <- df1 %>%
  pivot_longer(
    cols = starts_with("history_antidepressants_"), # Columns to pivot
    names_to = "time_point",                      
    values_to = "history_antidepressants"  
  )%>%
  mutate(time_point = (gsub("history_antidepressants_", "", time_point)))

# Add in STRAW
straw <- readRDS(paste0(filestore,"all_timepoints_with_straw.rds"))
straw <- straw %>% select(aln,time_point,stage)
df1 <- df1 %>% left_join(straw)

df1$stage[which(df1$time_point == "f" & is.na(df1$stage))] <- "reproductive"

# Filter to just reproductive timepoints
df1 <- df1 %>% filter(stage == "reproductive")

tmp <- df1 %>%
  group_by(aln) %>%
  summarise(
    history_reproductive_antidepressants = case_when(
      any(history_antidepressants == 1, na.rm = TRUE) ~ 1,
      any(history_antidepressants == 0, na.rm = TRUE) ~ 0,
      TRUE ~ NA_integer_
    )
  )

table(tmp$history_reproductive_antidepressants)
colnames(tmp) <- c("aln","history_reproductive_antidepressants")

saveRDS(tmp,paste0(filestore,"history_antidepressants.rds"))
