rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause")

library(dplyr)
library(tidyr)
library(data.table)

colnames <- c("g","h","j","k","l","n","p","r","s","t","v","y","covid_v","mb")

epds_long <- readRDS(paste0(filestore,"antidepressant_use.rds"))
epds_long <- epds_long %>% filter(time_point %in% colnames)

epds_long[,c("antidepressant","antidepressant_broad")] <- NULL

date_ages <- readRDS(paste0(filestore,"date_age_attendance.rds"))

date <- date_ages %>% select(aln,paste0("date_",colnames))

date_long <- date %>%
  pivot_longer(
    cols = starts_with("date_"), # Columns to pivot
    names_to = "time_point",                      
    values_to = "date"  
  )%>%
  mutate(time_point = (gsub("date_", "", time_point)))

age <- date_ages %>% select(aln,paste0("age_",colnames))
age_long <- age %>%
  pivot_longer(
    cols = starts_with("age_"), # Columns to pivot
    names_to = "time_point",                      
    values_to = "age"  
  )%>%
  mutate(time_point = (gsub("age_", "", time_point)))


df_long <- date_long %>% left_join(age_long)
df_long <- df_long %>% left_join(epds_long)

# Add in age at menopause and FMP variables

fmp <- readRDS(paste0(filestore,"fmp_df.rds"))
fmp <- fmp %>% select(aln, age_menopause, fmp)

df_long <- df_long %>% left_join(fmp)

# Read in confounders
confounders <- readRDS(paste0(filestore,"confounders.rds"))
date_ages <- readRDS(paste0(filestore,"date_age_attendance.rds"))

# Baseline confounders
baseline_confounders <- confounders %>% select(aln,ethnicity,social_class,education,age_menarche,history_depression_d,history_reproductive_depression,history_reproductive_antidepressants,ever_hrt)

df_long <- df_long %>% left_join(baseline_confounders)

# Time-varying confounders
setDT(df_long)

#### Material hardship
material_hardship <- confounders %>% select(aln,paste0("material_hardship_",c("c","f","g","h","k","m","t"))) %>%
  left_join(date_ages %>% select(aln,paste0("date_",c("c","f","g","h","k","m","t"))))

material_hardship <- material_hardship %>%
  mutate(across(
    all_of(paste0("material_hardship_", c("c", "f", "g", "h", "k", "m", "t"))),
    ~ as.numeric(haven::zap_labels(.))
  ))

# Material hardship timevarying
material_hardship_long <- material_hardship %>%
  pivot_longer(
    cols = starts_with(c("material_hardship_", "date_")),
    names_to = c(".value", "time_point"),
    names_pattern = "^(.*)_(.*)$"
  )

rm(material_hardship)

# Convert to data.table for speed
setDT(material_hardship_long)

# Perform a rolling join to find the closest date <= df_long$date
# Ensure `material_hardship_long` is sorted by `aln` and `date` for the join
material_hardship_long <- material_hardship_long[which(!is.na(material_hardship_long$date) & !is.na(material_hardship_long$material_hardship)),]
setkey(material_hardship_long, aln, date)

# Perform a rolling join
df_long[, material_hardship := material_hardship_long[df_long, 
                                                      on = .(aln, date <= date), 
                                                      mult = "last", 
                                                      x.material_hardship]]

which(!is.na(df_long$date) & is.na(df_long$material_hardship))

#### Social support
social_support_cols <- colnames(confounders)[grep("social_support",colnames(confounders))]
social_support_cols <- gsub("social_support_","",social_support_cols)

social_support <- confounders %>% select(aln,paste0("social_support_",social_support_cols)) %>%
  left_join(date_ages %>% select(aln,paste0("date_",social_support_cols)))

social_support <- social_support %>%
  mutate(across(
    all_of(paste0("social_support_", social_support_cols)),
    ~ as.numeric(haven::zap_labels(.))
  ))

# Social support time-varying
social_support_long <- social_support %>%
  pivot_longer(
    cols = starts_with(c("social_support_", "date_")),
    names_to = c(".value", "time_point"),
    names_pattern = "^(.*)_(.*)$"
  )

rm(social_support)

# Convert to data.table for speed
setDT(social_support_long)

# Perform a rolling join to find the closest date <= df_long$date
# Ensure `social_support_long` is sorted by `aln` and `date` for the join
social_support_long <- social_support_long[which(!is.na(social_support_long$date) & !is.na(social_support_long$social_support)),]
setkey(social_support_long, aln, date)

# Perform a rolling join
df_long[, social_support := social_support_long[df_long, 
                                                on = .(aln, date <= date), 
                                                mult = "last", 
                                                social_support]]

which(!is.na(df_long$date) & is.na(df_long$social_support))

#### Smoking status
smoking_status_cols <- colnames(confounders)[grep("smoking_status_(?!current|ever|never)", colnames(confounders), perl = TRUE)]
smoking_status_cols <- smoking_status_cols[-which(smoking_status_cols == "smoking_status_l_weekday" | smoking_status_cols == "smoking_status_l_weekend")]
smoking_status_cols <- gsub("smoking_status_","",smoking_status_cols)

smoking_status <- confounders %>% select(aln,paste0("smoking_status_",smoking_status_cols)) %>%
  left_join(date_ages %>% select(aln,paste0("date_",smoking_status_cols)))

# Smoking status time-varying
smoking_status_long <- smoking_status %>%
  pivot_longer(
    cols = starts_with(c("smoking_status_", "date_")),
    names_to = c(".value", "time_point"),
    names_pattern = "^(.*)_(.*)$"
  )

rm(smoking_status)

# Sense check smoking status
for(i in unique(smoking_status_long$aln)){
  smoking_min <- smoking_status_long$date[which(smoking_status_long$aln == i
                       & smoking_status_long$smoking_status %in% c("Current","Ever"))]
  
  if(length(smoking_min) > 0 ){
    smoking_min <- min(smoking_min, na.rm = T)
    replace <- which(smoking_status_long$aln == i
                     & smoking_status_long$smoking_status == "Never"
                     & smoking_status_long$date > smoking_min)
    
    smoking_status_long$smoking_status[replace] <- "Ever"
    
    replace <- which(smoking_status_long$aln == i
                     & is.na(smoking_status_long$smoking_status)
                     & smoking_status_long$date > smoking_min)
    
    smoking_status_long$smoking_status[replace] <- "Ever"
  }
}

# Convert to data.table for speed
setDT(smoking_status_long)

# Perform a rolling join to find the closest date <= df_long$date
# Ensure `smoking_status_long` is sorted by `aln` and `date` for the join
smoking_status_long <- smoking_status_long[which(!is.na(smoking_status_long$date) & !is.na(smoking_status_long$smoking_status)),]
setkey(smoking_status_long, aln, date)

# Perform a rolling join
df_long[, smoking_status := smoking_status_long[df_long, 
                                                on = .(aln, date <= date), 
                                                mult = "last", 
                                                smoking_status]]

which(!is.na(df_long$date) & is.na(df_long$smoking_status))

#### BMI
bmi_cols <- colnames(confounders)[grep("bmi_", colnames(confounders))]
bmi_cols
bmi_cols <- gsub("bmi_","",bmi_cols)

bmi <- confounders %>% select(aln,paste0("bmi_",bmi_cols)) %>%
  left_join(date_ages %>% select(aln,paste0("date_",bmi_cols)))

# BMI time-varying
bmi_long <- bmi %>%
  pivot_longer(
    cols = starts_with(c("bmi_", "date_")),
    names_to = c(".value", "time_point"),
    names_pattern = "^(.*)_(.*)$"
  )

rm(bmi)

# Convert to data.table for speed
setDT(bmi_long)

# Perform a rolling join to find the closest date <= df_long$date
# Ensure `bmi_long` is sorted by `aln` and `date` for the join
bmi_long <- bmi_long[which(!is.na(bmi_long$date) & !is.na(bmi_long$bmi)),]
setkey(bmi_long, aln, date)

# Perform a rolling join
df_long[, bmi := bmi_long[df_long,
                          on = .(aln, date <= date), 
                          mult = "last", 
                          bmi]]
                                               
which(!is.na(df_long$date) & is.na(df_long$bmi))

#### Alcohol intake
alcohol_intake_cols <- colnames(confounders)[grep("alcohol_intake_", colnames(confounders))]
alcohol_intake_cols
alcohol_intake_cols <- gsub("alcohol_intake_","",alcohol_intake_cols)

alcohol_intake <- confounders %>% select(aln,paste0("alcohol_intake_",alcohol_intake_cols)) %>%
  left_join(date_ages %>% select(aln,paste0("date_",alcohol_intake_cols)))


# Alcohol intake time-varying
alcohol_intake_long <- alcohol_intake %>%
  pivot_longer(
    cols = starts_with(c("alcohol_intake_", "date_")),
    names_to = c(".value", "time_point"),
    names_pattern = "^(.*)_(.*)$"
  )

rm(alcohol_intake)

# Convert to data.table for speed
setDT(alcohol_intake_long)

# Perform a rolling join to find the closest date <= df_long$date
# Ensure `alcohol_intake_long` is sorted by `aln` and `date` for the join
alcohol_intake_long <- alcohol_intake_long[which(!is.na(alcohol_intake_long$date) & !is.na(alcohol_intake_long$alcohol_intake)),]
setkey(alcohol_intake_long, aln, date)

# Perform a rolling join
df_long[, alcohol_intake := alcohol_intake_long[df_long,
                                               on = .(aln, date <= date), 
                                               mult = "last", 
                                               alcohol_intake]]

which(!is.na(df_long$date) & is.na(df_long$alcohol_intake))

#### HRT
hrt_cols <- colnames(confounders)[grep("hrt_", colnames(confounders))]
hrt_cols
hrt_cols <- gsub("hrt_","",hrt_cols)

hrt <- confounders %>% select(aln,paste0("hrt_",hrt_cols)) %>%
  left_join(date_ages %>% select(aln,paste0("date_",hrt_cols)))

hrt_long <- hrt %>%
  pivot_longer(
    cols = starts_with(c("hrt_", "date_")),
    names_to = c(".value", "time_point"),
    names_pattern = "^(.*)_(.*)$"
  )

rm(hrt)

# Convert to data.table for speed
setDT(hrt_long)

# Perform a rolling join to find the closest date <= df_long$date
# Ensure `hrt_long` is sorted by `aln` and `date` for the join
hrt_long <- hrt_long[-which(is.na(hrt_long$date)),]
setkey(hrt_long, aln, date)

# Perform a rolling join
df_long[, hrt := hrt_long[df_long,
                          on = .(aln, date <= date), 
                          mult = "last", 
                          hrt]]

which(!is.na(df_long$date) & is.na(df_long$hrt))

saveRDS(hrt_long, paste0(filestore,"hrt_long_format.rds"))

saveRDS(df_long, paste0(filestore,"df_full_all_depression.rds"))


# Analysis df for age at menopause analysis
# Fix timepoints
# Number timepoints from 1 - 14 and ensure they are date ordered

#df_long <- readRDS(paste0(filestore,"df_full_all_depression.rds"))

df_long_age_meno <- df_long %>% 
  rename(timepoint_name =  time_point)

tmp <- df_long_age_meno %>% filter(!is.na(date)) 

tmp_ordered <- tmp %>% arrange(aln,date)

violating_ids <- unique(tmp$aln[which(tmp$time_point != tmp_ordered$time_point)])


df_long_age_meno$time_point <- rep(1:14,length(unique(df_long_age_meno$aln)))

for(i in violating_ids){
  tmp <- df_long_age_meno %>% filter(aln == i & !is.na(date)) %>% arrange(date)
  
  replace <- sort(tmp$time_point,decreasing = FALSE)
  tmp$time_point <- replace
  
  df_long_age_meno <- df_long_age_meno[-which(df_long_age_meno$aln == i & df_long_age_meno$time_point %in% replace),]
  
  df_long_age_meno <- rbind(df_long_age_meno,tmp)
}

df_long_age_meno <- df_long_age_meno %>% arrange(aln,time_point)%>%
  relocate(time_point, .after = aln)


saveRDS(df_long_age_meno, paste0(filestore,"analysis_df_full_age_meno.rds"))

