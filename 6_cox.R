rm(list = ls())
setwd('E:/work/250324_sleep/3_cox/')

load('E:/work/250324_sleep/1_data_prepare/data/train.rda')
load('E:/work/250324_sleep/2_delta_rank/result/epm_train_scale.rda')
brca <- epm_train
brca <- cbind(phenoTrain[colnames(brca), 55:56], t(brca))
brca <- na.omit(brca)
brca$OS_days <- as.numeric(brca$OS_days)
brca$OS_event <- as.numeric(brca$OS_event)

library(survival)
coxoutput <- NULL
for (i in 3:ncol(brca)) {
  cox<-coxph(Surv(OS_days, OS_event)~as.numeric(brca[, i]) > median(as.numeric(brca[, i])), data = brca)
  coxSummary = summary(cox)
  coxoutput = rbind.data.frame(coxoutput,
                               data.frame(Term = colnames(brca)[i],
                                          HR = as.numeric(coxSummary$coefficients[,"exp(coef)"]),
                                          z = as.numeric(coxSummary$coefficients[,"z"]),
                                          pvalue = as.numeric(coxSummary$coefficients[,"Pr(>|z|)"]),
                                          lower = as.numeric(coxSummary$conf.int[,3]),
                                          upper = as.numeric(coxSummary$conf.int[,4]),
                                          stringsAsFactors = F))
}
head(coxoutput)
rownames(coxoutput) <- coxoutput[, 1]
save(coxoutput, file = "result/brca_coxoutput.rda")
