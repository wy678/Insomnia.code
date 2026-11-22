rm(list = ls())
library(tidyverse)
library(Biobase)

setwd('E:/work/250324_sleep/1_data_prepare/')

load('./data/SCANB.9206.rda')
load('./data/SCANB.normal.rda')
scanbT <- exprs(SCANB.9206) %>% as.data.frame()
phenoT <- pData(SCANB.9206)
scanbN <- exprs(SCANB.normal) %>% as.data.frame()
phenoN <- pData(SCANB.normal)
scanbT <- log(scanbT+1, 2)
scanbN <- log(scanbN+1, 2)

trainS <- rownames(phenoT)[intersect(which(phenoT$Training.set), 
                                     intersect(which(!is.na(phenoT$OS_days)), 
                                               which(!is.na(phenoT$OS_event))))]

testS <- rownames(phenoT)[intersect(which(phenoT$Test.set), 
                                    intersect(which(!is.na(phenoT$OS_days)), 
                                              which(!is.na(phenoT$OS_event))))]

expTrain <- scanbT[, trainS]
phenoTrain <- phenoT[trainS, ]

expTest <- scanbT[, testS]
phenoTest <- phenoT[testS, ]

save(expTrain, phenoTrain, file = './data/train.rda')
save(expTest, phenoTest, file = './data/test.rda')
save(scanbN, phenoN, file ='./data/normal.rda')