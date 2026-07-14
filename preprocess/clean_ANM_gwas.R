library(data.table)
library(dplyr)

setwd("~/GitHub/Association-of-age-at-menopause-and-risk-of-depression-during-the-perimenopause-and-postmenopause/preprocess")

dat <- fread("reprogen_ANM_201K_170621.txt.gz")

# Check for duplicated SNPs
# No duplicated SNPs
length(unique(dat$SNP))
length(dat$SNP[duplicated(dat$SNP)])

# Remove ambiguous SNPs
dat$allele_pair <- paste(dat$Effect_Allele,dat$Other_Allele,sep = "/")

unique(dat$allele_pair)
ambiguous <- c("a/t", "t/a", "c/g", "g/c")

dat_clean <- dat[!dat$allele_pair %in% ambiguous, ]
length(which(dat$allele_pair %in% ambiguous)) #1,848,512
length(unique(dat_clean$SNP)) #SNPs in cleaned dataset

# Rename SNPs to be in RSID form
# Use SNPs from target data which have both RSID and chr:bp
bim <- fread("data.QC.bim", header = FALSE)
colnames(bim) <- c("chr","SNP","cm","bp","A1","A2")
bim$chr_bp <- paste0("chr",bim$chr,":",bim$bp)
bim <- bim %>% select(chr_bp,SNP) %>% rename(SNP_rsid = SNP)

dat_clean <- dat_clean %>% 
  left_join(bim, by = c("SNP" = "chr_bp"))

dat_clean$SNP <- NULL


dat_clean <- rename(dat_clean, BETA = Effect, A1 = Effect_Allele, A2 = Other_Allele, P = Pval, SNP = SNP_rsid)

dat_clean <- dat_clean %>% 
  select(SNP,BETA,A1,A2,P) %>% 
  filter(!is.na(SNP)) %>%
  mutate(P = as.numeric(P),
         A1 = toupper(A1),
         A2 = toupper(A2))

fwrite(dat_clean, "reprogen_ANM_clean.txt.gz", sep = "\t", compress = "gzip", col.names = TRUE,quote = FALSE, na = "NA")

