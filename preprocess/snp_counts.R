source("~/PhD/file_paths_for_scripts/menopause_variables_script.R")
setwd(filestore)
library(data.table)
library(dplyr)

# Number of mothers with genetic data
ids <- read.table("data.fam",header = FALSE)
ids <- ids %>% filter(grepl("M$",V1))
length(unique(ids$V1))

# Number of mothers who have withdrawn consent
woc <- read.table("all_individuals_to_exclude.txt",header = FALSE)
i <- which(ids$V1 %in% woc$V1)

ids_woc <- ids[!ids$V1 %in% woc$V1, ]

# Only keep non-related individuals from the mothers cohort
incl <- read.table("inclusion_list.txt", header=FALSE)
keep <- which(ids_woc$V1 %in%incl$V1)
remove <- which(!ids_woc$V1 %in%incl$V1)

ids_clean <- ids_woc[ids_woc$V1 %in% incl$V1, ]

# Number of SNPs in ALSPAC data
snps <- fread("data.bim",header = F)
length(unique(snps$V2))

# Number of SNPs in both GWAS and ALSPAC data
gwas <- fread("reprogen_ANM_clean.txt.gz",header = T)
length(unique(gwas$SNP))
