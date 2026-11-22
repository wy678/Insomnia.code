########################################################
#####KEGG
rm(list=ls())
library(clusterProfiler)
library(ggplot2)
library(ggthemes)
library(stringr)
library(dplyr)
library(ggthemes)
library(R.utils)#KEGG需要
R.utils::setOption("clusterProfiler.download.method","auto")#KEGG需要
setwd("E:/work/250324_sleep/10_enrichment/enrichment/kegg/")
load("E:/work/250324_sleep/10_enrichment/dea/result/DEGs_c1_train.rda")
load("E:/work/250324_sleep/10_enrichment/dea/result/DEGs_c2_train.rda")
load("E:/work/250324_sleep/10_enrichment/dea/result/DEGs_c3_train.rda")
gene1 <- rownames(DEGs_result_c1)[which(DEGs_result_c1$adj.P.Val<0.05 & abs(DEGs_result_c1$logFC)>1)]
gene2 <- rownames(DEGs_result_c2)[which(DEGs_result_c2$adj.P.Val<0.05 & abs(DEGs_result_c2$logFC)>1)]
gene3 <- rownames(DEGs_result_c3)[which(DEGs_result_c3$adj.P.Val<0.05 & abs(DEGs_result_c3$logFC)>1)]
gene12 <- intersect(gene1, gene2)
gene13 <- intersect(gene1, gene3)
gene23 <- intersect(gene2, gene3)
gene123 <- union(gene12, union(gene13, gene23))

gene1_uni <- setdiff(gene1, gene123)
gene2_uni <- setdiff(gene2, gene123)
gene3_uni <- setdiff(gene3, gene123)


#####c1
eg_sig1 <- bitr(gene1_uni, 
               fromType="SYMBOL", 
               toType=c("ENTREZID",'SYMBOL'),
               OrgDb="org.Hs.eg.db")

kegg_sig1 <- enrichKEGG(eg_sig1$ENTREZID,
                       organism = 'hsa',
                       keyType = 'kegg', 
                       pvalueCutoff = 0.05,
                       pAdjustMethod = 'BH', 
                       qvalueCutoff = 0.2, 
                       minGSSize = 5, 
                       maxGSSize = 1500)
dim(kegg_sig1)
save(kegg_sig1, file = "result/kegg_sigAll_c1_train.rda")



#####c2
eg_sig2 <- bitr(gene2_uni, 
                fromType="SYMBOL", 
                toType=c("ENTREZID",'SYMBOL'),
                OrgDb="org.Hs.eg.db")

kegg_sig2 <- enrichKEGG(eg_sig2$ENTREZID,
                        organism = 'hsa',
                        keyType = 'kegg', 
                        pvalueCutoff = 0.05,
                        pAdjustMethod = 'BH', 
                        qvalueCutoff = 0.2, 
                        minGSSize = 5, 
                        maxGSSize = 1500)
dim(kegg_sig2)
save(kegg_sig2, file = "result/kegg_sigAll_c2_train.rda")



#####全部显著KEGG
eg_sig3 <- bitr(gene3_uni, 
                fromType="SYMBOL", 
                toType=c("ENTREZID",'SYMBOL'),
                OrgDb="org.Hs.eg.db")

kegg_sig3 <- enrichKEGG(eg_sig3$ENTREZID,
                        organism = 'hsa',
                        keyType = 'kegg', 
                        pvalueCutoff = 0.05,
                        pAdjustMethod = 'BH', 
                        qvalueCutoff = 0.2, 
                        minGSSize = 5, 
                        maxGSSize = 1500)
dim(kegg_sig3)
save(kegg_sig3, file = "result/kegg_sigAll_c3_train.rda")