######################################
rm(list=ls())
library(GSVA)
library(clusterProfiler)
library(enrichplot)
library(tidyverse)
library(ggrepel)
library(cowplot)
setwd("E:/work/250324_sleep/10_enrichment/enrichment/cell type/")
load("E:/work/250324_sleep/10_enrichment/dea/result/DEGs_c1_train.rda")
load("E:/work/250324_sleep/10_enrichment/dea/result/DEGs_c2_train.rda")
load("E:/work/250324_sleep/10_enrichment/dea/result/DEGs_c3_train.rda")

cell.type<-read.table("data/immunemarker.txt",sep = "\t",header = T)
cell.type<-cell.type[,c(2,1)]

#################################
#################################c1
ge = DEGs_result_c1$logFC
names(ge) = rownames(DEGs_result_c1)
ge = sort(ge,decreasing = T)
head(ge)

set.seed(123)
GSEA_cell_type_c1<-GSEA(ge, TERM2GENE =cell.type,
                     nPerm=1000,
                     verbose=FALSE,by="fgsea",
                     pAdjustMethod="BH",
                     pvalueCutoff=1, 
                     seed = TRUE)

save(GSEA_cell_type_c1,file="result/GSEA_cellType_c1.rda")

output_c1<-GSEA_cell_type_c1@result
write.csv(output_c1, file="result/GSEA_cellType_c1.csv")

#################################
#################################c2
ge = DEGs_result_c2$logFC
names(ge) = rownames(DEGs_result_c2)
ge = sort(ge,decreasing = T)
head(ge)

set.seed(123)
GSEA_cell_type_c2<-GSEA(ge, TERM2GENE =cell.type,
                     nPerm=1000,
                     verbose=FALSE,by="fgsea",
                     pAdjustMethod="BH",
                     pvalueCutoff=1, 
                     seed = TRUE)

save(GSEA_cell_type_c2,file="result/GSEA_cellType_c2.rda")

output_c2<-GSEA_cell_type_c2@result
write.csv(output_c2, file="result/GSEA_cellType_c2.csv")


#################################
#################################c3
ge = DEGs_result_c3$logFC
names(ge) = rownames(DEGs_result_c3)
ge = sort(ge,decreasing = T)
head(ge)

set.seed(123)
GSEA_cell_type_c3<-GSEA(ge, TERM2GENE =cell.type,
                     nPerm=1000,
                     verbose=FALSE,by="fgsea",
                     pAdjustMethod="BH",
                     pvalueCutoff=1, 
                     seed = TRUE)

save(GSEA_cell_type_c3,file="result/GSEA_cellType_c3.rda")

output_c3<-GSEA_cell_type_c3@result
write.csv(output_c3, file="result/GSEA_cellType_c3.csv")



