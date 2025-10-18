#######################################################1
rm(list = ls())
library(limma)

setwd('E:/work/250324_sleep/10_enrichment/dea')
load('E:/work/250324_sleep/1_data_prepare/data/train.rda')
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')
c1 <- rownames(consensusCluster)[consensusCluster$cluster==1]
c2 <- rownames(consensusCluster)[consensusCluster$cluster==2]
c3 <- rownames(consensusCluster)[consensusCluster$cluster==3]

expMat <- expTrain[, c(c2, c3, c1)]
expMat <- expMat[-which(apply(expMat, 1, sd)==0), ]
label <- data.frame(group = rep(c('cluster23', 'cluster1'), times = c(length(c2)+length(c3), length(c1))), row.names = c(c2, c3, c1))

#####差异分析
sampleType <- factor(label$group, levels = c('cluster23', "cluster1"))
design <- model.matrix(~ sampleType)
fit <- lmFit(expMat, design)
fit <- eBayes(fit)
DEGs_result_c1 <- topTable(fit, coef=2, n=Inf)
save(DEGs_result_c1, file = 'result/DEGs_c1_train.rda')

#######################################################2
rm(list = ls())
library(limma)

setwd('E:/work/250324_sleep/10_enrichment/dea')
load('E:/work/250324_sleep/1_data_prepare/data/train.rda')
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')
c1 <- rownames(consensusCluster)[consensusCluster$cluster==1]
c2 <- rownames(consensusCluster)[consensusCluster$cluster==2]
c3 <- rownames(consensusCluster)[consensusCluster$cluster==3]

expMat <- expTrain[, c(c1, c3, c2)]
expMat <- expMat[-which(apply(expMat, 1, sd)==0), ]
label <- data.frame(group = rep(c('cluster13', 'cluster2'), times = c(length(c1)+length(c3), length(c2))), row.names = c(c1, c3, c2))

#####差异分析
sampleType <- factor(label$group, levels = c('cluster13', "cluster2"))
design <- model.matrix(~ sampleType)
fit <- lmFit(expMat, design)
fit <- eBayes(fit)
DEGs_result_c2 <- topTable(fit, coef=2, n=Inf)
save(DEGs_result_c2, file = 'result/DEGs_c2_train.rda')

#######################################################3
rm(list = ls())
library(limma)

setwd('E:/work/250324_sleep/10_enrichment/dea')
load('E:/work/250324_sleep/1_data_prepare/data/train.rda')
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')
c1 <- rownames(consensusCluster)[consensusCluster$cluster==1]
c2 <- rownames(consensusCluster)[consensusCluster$cluster==2]
c3 <- rownames(consensusCluster)[consensusCluster$cluster==3]

expMat <- expTrain[, c(c1, c2, c3)]
expMat <- expMat[-which(apply(expMat, 1, sd)==0), ]
label <- data.frame(group = rep(c('cluster12', 'cluster3'), times = c(length(c1)+length(c2), length(c3))), row.names = c(c1, c2, c3))

#####差异分析
sampleType <- factor(label$group, levels = c('cluster12', "cluster3"))
design <- model.matrix(~ sampleType)
fit <- lmFit(expMat, design)
fit <- eBayes(fit)
DEGs_result_c3 <- topTable(fit, coef=2, n=Inf)
save(DEGs_result_c3, file = 'result/DEGs_c3_train.rda')