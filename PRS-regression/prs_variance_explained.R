library(data.table)
library(dplyr)
library(tidyverse)
library(ggplot2)

rm(list = ls())

source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd(paste0(filestore,"/prs_v2"))

# Get principal components
pcs <- fread(paste0(filestore,"prs/data.eigenvec"))
colnames(pcs) <- c("aln","IID",paste0("PC_",seq(1,ncol(pcs)-2,1)))
pcs <- pcs %>% select(aln,paste0("PC_",1:10))
pcs$aln <- sub("M$", "", pcs$aln)
pcs$aln <- as.numeric(pcs$aln)

# Get phenotype data
dat <- readRDS(paste0(filestore,"analysis_df_full.rds"))
dat <- dat %>% select(aln,age_menopause) %>% distinct %>% filter(!is.na(age_menopause))
dat <- dat %>% left_join(pcs, by = c("aln"= "aln"))

# Get PRS
files <- list.files(path = ".", pattern = "\\.all_score$", full.names = TRUE)

for(i in files){
  tmp <- fread(i)
  
  if(i != "./prs_scores_1.all_score"){
    tmp <- tmp %>% select(-c("Pt_1","IID"))
  }else{
    tmp <- tmp %>% select(-"IID")
  }
  
  tmp$FID <- sub("M$", "", tmp$FID)
  tmp$FID <- as.numeric(tmp$FID)
  
  dat <- dat %>% left_join(tmp, by = c("aln"="FID"))

}

dat_clean <- dat %>% filter(!is.na(PC_1)) 

# Fit the null model with just the PCs
model_null <- lm(age_menopause ~ PC_1 + PC_2 + PC_3 + PC_4 +
                PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10, data = dat_clean)

null.r2 <- summary(model_null)$r.squared
summary(model_null)$coefficients

results <- map_dfr(names(dat_clean)[-(1:12)], function(threshold) {
  model <- lm(age_menopause ~ dat_clean[[threshold]] + PC_1 + PC_2 + PC_3 + PC_4 +
                PC_5 + PC_6 + PC_7 + PC_8 + PC_9 + PC_10, data = dat_clean)
  
  tibble(
    threshold = threshold,
    r_squared = summary(model)$r.squared - null.r2,
    beta = coef(model)[2],
    se = summary(model)$coefficients[2,2],
    p_value = summary(model)$coefficients[2,4]
  )
})

# Format results
results$threshold <- gsub("Pt_","",results$threshold)
results$threshold <- factor(results$threshold, levels = c("5e-08","1e-06","0.0001","0.001",
                                                          "0.01","0.05","0.1","0.2","0.3","0.4",
                                                          "0.5","1"))

# Format P-value output
results$tidy_p <- formatC(results$p_value, format = "e", digits = 1)
results$tidy_p <- sub("e", "*x*10^", results$tidy_p)

results <- results[order(results$threshold),]

ggplot(results, aes(x = threshold, y = r_squared)) +
  # Specify that we want to print p-value on top of the bars
  geom_text(
    aes(label = paste(tidy_p)),
    vjust = -1.5,
    hjust = 0,
    angle = 45,
    cex = 4,
    parse = T
  )  +
  # Specify the range of the plot, *1.25 to provide enough space for the p-values
  scale_y_continuous(limits = c(0, max(results$r_squared) * 1.25)) +
  # Specify the axis labels
  xlab(expression(italic(P) - value ~ threshold ~ (italic(P)[T]))) +
  ylab(expression(paste("PRS model fit:  ", R ^ 2))) +
  # Draw a bar plot
  geom_bar(aes(fill = -log10(p_value)), stat = "identity") +
  # Specify the colors
  scale_fill_gradient2(
    low = "dodgerblue",
    high = "firebrick",
    mid = "dodgerblue",
    midpoint = 1e-4,
    name = bquote(atop(-log[10] ~ model, italic(P) - value),)
  ) +
  # Some beautification of the plot
  theme_classic() + theme(
    axis.title = element_text(face = "bold", size = 18),
    axis.text = element_text(size = 14),
    legend.title = element_text(face = "bold", size =
                                  18),
    legend.text = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust =
                                 1)
  )

setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/PRS-regression")
ggsave("results/Variance explained by PRS - all p values v2.png", width = 11.69, height = 8.27)
write.csv(results,"prs_variance_expalained.csv", row.names = F)


