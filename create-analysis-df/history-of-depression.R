# History of depression
rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/create-analysis-df")

library(haven)
library(dplyr)
library(tidyr)

# Load cohort data set
df <- read_dta(paste0(filestore,"cohort.dta"))
df <- as.data.frame(df)

# Questionnaire D
table(df$d171)
unique(df$d171)

df <- df %>% mutate(history_depression_d = case_when(d171 %in% c(1,2) ~ 1,
                                                     d171 == 3 ~ 0,
                                                     TRUE ~ NA_integer_))

# Questionnaire N
table(df$n1061)
unique(df$n1061)

df <- df %>% mutate(history_depression_n = case_when(n1061 %in% c(1,2) ~ 1,
                                                     n1061 == 3 ~ 0,
                                                     TRUE ~ NA_integer_))

# Questionnaire R
table(df$r2021)
unique(df$r2021)

df <- df %>% mutate(history_depression_r = case_when(r2021 %in% c(1,2) ~ 1,
                                                     r2021 == 3 ~ 0,
                                                     TRUE ~ NA_integer_))

# Long format history of depression
df1 <- df %>% select(aln,history_depression_d,history_depression_n,history_depression_r)

df1 <- df1 %>%
  pivot_longer(
    cols = starts_with("history_depression_"), # Columns to pivot
    names_to = "time_point",                      
    values_to = "history_depression"  
  )%>%
  mutate(time_point = (gsub("history_depression_", "", time_point)))


# EPDS timepoints
colnames <- c("g","h","j","k","l","n","p","r","s","t","v","y","covid_v","mb")

epds_long <- readRDS(paste0(filestore,"antidepressant_use.rds"))
epds_long <- epds_long %>% filter(time_point %in% colnames) %>% select(aln,time_point,epds_binary)

tmp <- as.data.frame(matrix(nrow = length(unique(epds_long$aln))))
tmp$V1 <- unique(epds_long$aln)
colnames(tmp) <- "aln"
tmp$time_point <- "d"
tmp$epds_binary <- NA_integer_

epds_long <- rbind(epds_long,tmp)
epds_long <- epds_long %>% left_join(df1)

saveRDS(epds_long,paste0(filestore,"history_depression_timepoints.rds"))

# Add in STRAW
straw <- readRDS(paste0(filestore,"all_timepoints_with_straw.rds"))
straw <- straw %>% select(aln,time_point,stage)
epds_long <- epds_long %>% left_join(straw)

epds_long$stage[which(epds_long$time_point == "d")] <- "reproductive"

# Filter to just reproductive timepoints
epds_long <- epds_long %>% filter(stage == "reproductive")


epds_long <- epds_long %>% mutate(history_depression_variable = case_when(epds_binary == 1 | history_depression == 1 ~ 1,
                                                                          epds_binary == 0 | history_depression == 0 ~ 0,
                                                                          TRUE ~ NA_integer_))

table(epds_long$history_depression_variable)

# History of depression variable: either a history at a reproductive time point or at questionnaire D
tmp <- epds_long %>%
  group_by(aln) %>%
  summarise(
    history_reproductive_depression = case_when(
      any(history_depression_variable == 1, na.rm = TRUE) ~ 1,
      any(history_depression_variable == 0, na.rm = TRUE) ~ 0,
      TRUE ~ NA_integer_
    )
  )

table(tmp$history_reproductive_depression)
saveRDS(tmp,paste0(filestore,"history_depression.rds"))
