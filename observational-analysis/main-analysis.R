rm(list = ls())
source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/observational-analysis")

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
tmp <- tmp %>% filter(!is.na(epds_binary_with_meds))

tmp <- tmp %>% select(aln,time_point,date,age,epds_binary_with_meds,age_menopause,ethnicity,age_menarche,
         social_class,education,material_hardship,social_support,smoking_status,bmi,alcohol_intake,stage)


# Format all variables
colnames(tmp)

# Numeric variables
#tmp$epds_prorated <- as.numeric(tmp$epds_prorated)
tmp$epds_binary_with_meds <- as.numeric(tmp$epds_binary_with_meds)
#tmp$epds_binary_with_meds_broad <- as.numeric(tmp$epds_binary_with_meds_broad)

tmp$age_menopause <- as.numeric(tmp$age_menopause)
tmp$material_hardship <- as.numeric(tmp$material_hardship)
tmp$social_support <- as.numeric(tmp$social_support)
tmp$bmi <- as.numeric(tmp$bmi)
tmp$age <- as.numeric(tmp$age)

# Factor variables
tmp$ethnicity <- factor(tmp$ethnicity,
                            levels = c("White","Non_white"))

tmp$social_class <- factor(tmp$social_class,
                               levels = c("1","2","3","4","5","6"))

tmp$education <- factor(tmp$education,
                            levels = c("CSE_vocational_or_less","O_level","A-level_or_greater"))

tmp$age_menarche <- factor(tmp$age_menarche,
                               levels = c("8_11_yrs","12_14_yrs","15_older_yrs"))

tmp$smoking_status <- factor(tmp$smoking_status,
                                 levels = c("Never","Ever","Current"))

tmp$alcohol_intake <- factor(tmp$alcohol_intake,
                                 levels = c("Never or ≤4 times/month","2–3 times/week","≥ 4 times/week"))

tmp$stage <- factor(tmp$stage,
                    levels = c("menopause_transition","post_menopause"))

# Restrict to postmenopausal timepoints within 8 years of menopause
tmp <- tmp[which(tmp$age - tmp$age_menopause<=8),]
length(unique(tmp$aln))

tmp <- tmp[complete.cases(tmp)]
length(unique(tmp$aln))
saveRDS(unique(tmp$aln),paste0(filestore,"observational_ids.rds"))
table(tmp$stage)

ever_depression <- tmp %>%
  group_by(aln) %>%
  summarise(ever_depression = as.integer(any(epds_binary_with_meds == 1)))

table(ever_depression$ever_depression)

tmp_peri <- tmp %>% filter(stage == "menopause_transition")
tmp_post <- tmp %>% filter(stage == "post_menopause")

ever_depression <- tmp_peri %>%
  group_by(aln) %>%
  summarise(ever_depression = as.integer(any(epds_binary_with_meds == 1)))

table(ever_depression$ever_depression)
prop.table(table(ever_depression$ever_depression))

ever_depression <- tmp_post %>%
  group_by(aln) %>%
  summarise(ever_depression = as.integer(any(epds_binary_with_meds == 1)))

table(ever_depression$ever_depression)
prop.table(table(ever_depression$ever_depression))

# Run analyses for perimenopause
results <- as.data.frame(matrix(ncol = 5,nrow = 0))
colnames(results) <- c("model","effect","ci","p","n")

model_unadj <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + age_menopause
                  + (1 | aln),
                  D = "Binomial",
                  data = tmp_peri)

model_unadj
exp(model_unadj@FP)

coefs <- model_unadj@FP[2]
se <- sqrt(diag(model_unadj@FP.cov))[2]
z_values <- coefs / se
p_values <- 2 * (1 - pnorm(abs(z_values)))

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "peri_unadjusted",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_values,3)),
  n = model_unadj@Hierarchy[5]
))


model <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + age_menopause + age 
                  + ethnicity + social_class + education + age_menarche
                  + material_hardship + social_support + smoking_status + bmi + alcohol_intake
                  + (1 | aln),
                  D = "Binomial",
                  data = tmp_peri)

coefs <- model@FP[2]
se <- sqrt(diag(model@FP.cov))[2]
z_values <- coefs / se
p_values <- 2 * (1 - pnorm(abs(z_values)))

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "peri_adjusted",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_values,3)),
  n = model@Hierarchy[5]
))


# Run for postmenopause
model_unadj <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + age_menopause
                        + (1 | aln),
                        D = "Binomial",
                        data = tmp_post)

model_unadj
exp(model_unadj@FP)

coefs <- model_unadj@FP[2]
se <- sqrt(diag(model_unadj@FP.cov))[2]
z_values <- coefs / se
p_values <- 2 * (1 - pnorm(abs(z_values)))

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "post_unadjusted",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_values,3)),
  n = model_unadj@Hierarchy[5]
))


model <- runMLwiN(logit(epds_binary_with_meds) ~ 1 + age_menopause + age 
                  + ethnicity + social_class + education + age_menarche
                  + material_hardship + social_support + smoking_status + bmi + alcohol_intake
                  + (1 | aln),
                  D = "Binomial",
                  data = tmp_post)

coefs <- model@FP[2]
se <- sqrt(diag(model@FP.cov))[2]
z_values <- coefs / se
p_values <- 2 * (1 - pnorm(abs(z_values)))

ci_lower <- round(exp(as.numeric(coefs - 1.96 * se)),2)
ci_upper <- round(exp(as.numeric(coefs + 1.96 * se)),2)
ci <- paste0(ci_lower,", ",ci_upper)

results <- rbind(results, data.frame(
  model = "post_adjusted",
  effect = as.numeric(round(exp(coefs),2)),
  ci = ci,
  p = as.numeric(round(p_values,3)),
  n = model@Hierarchy[5]
))


write.csv(results,"results/main_observational_results.csv",row.names = F)
