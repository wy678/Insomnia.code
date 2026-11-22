rm(list = ls())

library(tidyverse)
setwd('E:/work/250324_sleep/2_delta_rank/')

source('代码/2_rank.method.R')

## 表达谱数据
load('E:/work/250324_sleep/1_data_prepare/data/normal.rda')
load('E:/work/250324_sleep/1_data_prepare/data/train.rda')
load('E:/work/250324_sleep/1_data_prepare/data/test.rda')
load('data/sleep_net.rda')
string <- sleepNet[, 1:2]

## 计算正常样本均值向量
nmean <- apply(scanbN, 1, mean) %>% as.data.frame()
rownames(nmean) <- rownames(scanbN); colnames(nmean) <- 'mean'

## 计算rank矩阵
rm_train <- rank.matrix(expTrain)
rm_test <- rank.matrix(expTest)
rm_normal <- rank.matrix(scanbN)
rm_mean <- rank.matrix(nmean)

## 计算delta rank矩阵
p_x <- cbind(rm_normal, rm_mean, rm_train, rm_test)

drm <- delta.rank(string, p_x, 66, 7983)
drm_mean <- drm[[2]]
drm_normal <- drm[[3]]
drm_tumor <- drm[[4]]

## 计算边扰动矩阵epm
epm_normal <- EPm(drm_mean, drm_normal); rownames(epm_normal) <- paste(drm[[1]][, 1], drm[[1]][, 2], sep = '|')
epm_tumor <- EPm(drm_mean, drm_tumor); rownames(epm_tumor) <- paste(drm[[1]][, 1], drm[[1]][, 2], sep = '|')

## 特征归一化
epm_ns <- epm_normal %>% t() %>% scale() %>% t()
epm_ts <- epm_tumor %>% t() %>% scale() %>% t()

epm_train <- epm_ts[, 1:5571]
epm_test <- epm_ts[, 5572:7983]


# epm_nts <- cbind(epm_normal, epm_tumor) %>% t() %>% scale() %>% t()
# epm_ns <- epm_nts[, 1:66]
# epm_train <- epm_nts[, 67:5637]
# epm_test <- epm_nts[, 5638:7983]

save(epm_ns, file = 'result/epm_normal_scale.rda')
save(epm_train, file = 'result/epm_train_scale.rda')
save(epm_test, file = 'result/epm_test_scale.rda')


