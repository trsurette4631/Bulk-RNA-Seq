setwd("S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Order 23-0212/Analysis/Analysis")

wd <- "S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Order 23-0212/Analysis/Analysis"

library(openxlsx)

library(dplyr)

main_list <- read.xlsx("TSUedit_TMM.Norm.CPM.Genes.xlsx")

CAM_list <- read.xlsx("CAM List (For Ann_Ager).xlsx")

Target_ENTREZID <- data.frame(CAM_list$`#entrezID`)

gene_symbols <- CAM_list$"symbol"

filtered_genes <- main_list %>%
  mutate(Gene_type = case_when(main_list$SYMBOL %in%
  unlist(gene_symbols)~"CAM",TRUE~"Other"
)
)

write.xlsx(filtered_genes,"S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Order 23-0212/Analysis/Analysis")

labeled_list <- read.xlsx("CAM_Labeled_List.xlsx")

CAM <- dplyr::filter(labeled_list, Gene_type %in% c("CAM"))

write.xlsx(CAM,wd)
