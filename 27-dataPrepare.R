#训练集数据
rm(list=ls())
setwd("E:/work/250324_sleep/")

load('1_data_prepare/data/train.rda')
load("2_delta_rank/result/epm_train_scale.rda")
epm_train <- t(epm_train)
load("3_cox/result/brca_coxoutput.rda")
sig_pair <- rownames(coxoutput)[which(coxoutput$pvalue<0.00001)]
sigMat <- cbind(phenoTrain[rownames(epm_train), 55:56], epm_train[, match(sig_pair, colnames(epm_train))])
colnames(sigMat)[1:2] <- c('OS.time', 'OS')
if(length(which(sigMat$OS.time == 0))!=0){
	sigMat <- sigMat[-which(sigMat$OS.time == 0), ]
}


sigTrainAll <- sigMat
sigTrainAll <- apply(sigTrainAll, 2, as.numeric)
sigTrainAll <- as.data.frame(sigTrainAll)
rownames(sigTrainAll) <- rownames(sigMat)
save(sigTrainAll, file = "20_machine_learning/data/sigTrainAll.rda")


#################################################################
#测试集数据
rm(list=ls())
load('1_data_prepare/data/test.rda')
load("2_delta_rank/result/epm_test_scale.rda")
epm_test <- t(epm_test)
load("3_cox/result/brca_coxoutput.rda")
sig_pair <- rownames(coxoutput)[which(coxoutput$pvalue<0.00001)]

sigTestAll <- cbind(phenoTest[rownames(epm_test), 55:56], epm_test[, match(sig_pair, colnames(epm_test))])
sigTestAll <- apply(sigTestAll, 2, as.numeric)
sigTestAll <- as.data.frame(sigTestAll)
rownames(sigTestAll) <- rownames(epm_test)
colnames(sigTestAll)[1:2] <- c('OS.time', 'OS')
if(length(which(sigTestAll$OS.time == 0))!=0){
	sigTestAll <- sigTestAll[-which(sigTestAll$OS.time == 0), ]
}
save(sigTestAll, file = "20_machine_learning/data/sigTestAll.rda")


testAll <- cbind(phenoTest[rownames(epm_test), 55:56], epm_test)
testAll <- apply(testAll, 2, as.numeric)
testAll <- as.data.frame(testAll)
rownames(testAll) <- rownames(epm_test)
colnames(testAll)[1:2] <- c('OS.time', 'OS')
if(length(which(testAll$OS.time == 0))!=0){
	testAll <- testAll[-which(testAll$OS.time == 0), ]
}
save(testAll, file = "20_machine_learning/data/testAll.rda")

#将sigTrainAll和testAll存入同一个列表中
load("20_machine_learning/data/sigTrainAll.rda")
brca <- list(train = sigTrainAll, test = testAll)
save(brca, file = "20_machine_learning/data/brca_train_test.rda")

#在paste函数中需要替换的'KEGG'和'REACTOME'后面添加下划线
#相当于1-pancreatic_GSEA.R文件，进行数据准备，1-pancreatic_GSEA.R文件进行了如下操作:
	# 将生存时间和生存状态进行整合，并删除数据中生存时间为0的样本
	# 对样本进行随机抽样，划分训练集合测试集
	# 对训练集进行单因素cox回归分析，并从训练集中抽取与预后显著相关的特征
	# 将训练集和测试集放入列表