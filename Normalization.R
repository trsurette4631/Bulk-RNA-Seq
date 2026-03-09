setwd("S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Combination 23-0210 + 23-0212")


if (!require("readxl", quietly = TRUE))
  install.packages("readxl")

if (!require("xlsx", quietly = TRUE))
  install.packages("xlsx")

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("edgeR")

library(edgeR)
library(openxlsx)
library(readxl)

lib <- read_excel("Combined RawCounts (23-0210 + 23-0212).xlsx")

eset <- as.matrix(read_excel("Combined RawCounts (23-0210 + 23-0212), NA Removed.xlsx"))


eset2 <- calcNormFactors(eset,method = "TMM")
openxlsx::write.xlsx(merge(lib$ENSEMBLE_ID,
                           cpm(eset,normalized.lib.sizes = T,log = T),by = 0),
                     file = "ENSEMBLE_ID.TMM.Norm.CPM.Genes.xlsx")

eset2 <- calcNormFactors(eset,method = "TMM")
openxlsx::write.xlsx(merge(lib$SYMBOL,
                 cpm(eset,normalized.lib.sizes = T,log = T),by = 0),
           file = "SYMBOL.TMM.Norm.CPM.Genes.xlsx")

eset2 <- calcNormFactors(eset,method = "TMM")
openxlsx::write.xlsx(merge(lib$ENTREZID,
                           cpm(eset,normalized.lib.sizes = T,log = T),by = 0),
                     file = "ENTREZID.TMM.Norm.CPM.Genes.xlsx")

eset2 <- calcNormFactors(eset,method = "TMM")
openxlsx::write.xlsx(merge(lib$DESCRIPTION,
                           cpm(eset,normalized.lib.sizes = T,log = T),by = 0),
                     file = "DESCRIPTION.TMM.Norm.CPM.Genes.xlsx")

eset2 <- calcNormFactors(eset,method = "TMM")
openxlsx::write.xlsx(merge(lib$TYPE,
                           cpm(eset,normalized.lib.sizes = T,log = T),by = 0),
                     file = "TYPE.TMM.Norm.CPM.Genes.xlsx")

# Combine xcel Files Manually