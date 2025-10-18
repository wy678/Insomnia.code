
###################################
rm(list=ls())
library(clusterProfiler) # 富集分析R包
library(stringr) # 标签换行
library(AnnotationDbi)
library(org.Hs.eg.db) # 参考物种的基因注释数据库hg19
library(DOSE)
library(ggplot2) # 绘图
library(ggrepel) 
library(ggthemes)
setwd("E:/work/250324_sleep/10_enrichment/enrichment/go/")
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


#########c1
eg_sig1 <- bitr(gene1_uni, 
               fromType="SYMBOL", 
               toType=c("ENTREZID",'SYMBOL'),
               OrgDb="org.Hs.eg.db")

##ALL(MF、BP、CC)
go_sig1 <- enrichGO(gene = eg_sig1$ENTREZID, 
                   OrgDb = org.Hs.eg.db, 
                   ont='ALL',
                   pAdjustMethod = 'BH',
                   pvalueCutoff = 0.05, 
                   qvalueCutoff = 0.2,
                   keyType = 'ENTREZID',
                   readable = T)
dim(go_sig1)
save(go_sig1, file = "result/go_sigAll_c1_train.rda")


#########c2
eg_sig2 <- bitr(gene2_uni, 
                fromType="SYMBOL", 
                toType=c("ENTREZID",'SYMBOL'),
                OrgDb="org.Hs.eg.db")

##ALL(MF、BP、CC)
go_sig2 <- enrichGO(gene = eg_sig2$ENTREZID, 
                    OrgDb = org.Hs.eg.db, 
                    ont='ALL',
                    pAdjustMethod = 'BH',
                    pvalueCutoff = 0.05, 
                    qvalueCutoff = 0.2,
                    keyType = 'ENTREZID',
                    readable = T)
dim(go_sig2)
save(go_sig2, file = "result/go_sigAll_c2_train.rda")



#########c3
eg_sig3 <- bitr(gene3_uni, 
                fromType="SYMBOL", 
                toType=c("ENTREZID",'SYMBOL'),
                OrgDb="org.Hs.eg.db")

##ALL(MF、BP、CC)
go_sig3 <- enrichGO(gene = eg_sig3$ENTREZID, 
                    OrgDb = org.Hs.eg.db, 
                    ont='ALL',
                    pAdjustMethod = 'BH',
                    pvalueCutoff = 0.05, 
                    qvalueCutoff = 0.2,
                    keyType = 'ENTREZID',
                    readable = T)
dim(go_sig3)
save(go_sig3, file = "result/go_sigAll_c3_train.rda")
