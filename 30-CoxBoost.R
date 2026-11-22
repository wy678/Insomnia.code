
########################################
rm(list=ls())
library(survival)
library(randomForestSRC)
library(glmnet)
library(plsRcox)
library(superpc)
library(gbm)
library(survivalsvm)
library(dplyr)
library(tibble)
library(BART)
library(CoxBoost)
library(snowfall)
setwd("E:/work/250324_sleep/20_machine_learning")

load("data/machine_select.rda") #组合模型中的第一个模型筛选出来的特征
load("data/machine_learning_result.rda") #组合模型的C-index
load("data/RS_train_test.rda") #组合模型的预测结果
rf_nodesize <- 5
seed <- 1

##################### 

a<-c("","RSF + ","Lasso + ","SetpCox[both] + ","SetpCox[backward] + ")

for (i in 1:length(est_dd_all)) {
  est_dd <- est_dd_all[[i]]
  val_dd_list <- val_dd_list_all[[i]]
  pre_var <- colnames(est_dd)[-c(1:2)]
  
  ##################################
  #### 4-1.CoxBoost ####
  ##################################
  
  set.seed(seed)
  pen <- optimCoxBoostPenalty(est_dd[,'OS.time'],est_dd[,'OS'],as.matrix(est_dd[,-c(1,2)]),
                              trace=TRUE,start.penalty=500,parallel = T) #寻找惩罚值
  cv.res <- cv.CoxBoost(est_dd[,'OS.time'],est_dd[,'OS'],as.matrix(est_dd[,-c(1,2)]),
                        maxstepno=500,K=10,type="verweij",penalty=pen$penalty) #通过K折交叉验证找到最佳的boosting步数
  fit <- CoxBoost(est_dd[,'OS.time'],est_dd[,'OS'],as.matrix(est_dd[,-c(1,2)]),
                  stepno=cv.res$optimal.step,penalty=pen$penalty)
  rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=as.numeric(predict(fit,newdata=x[,-c(1,2)], newtime=x[,1], newstatus=x[,2], type="lp")))})
  rs_train<-as.data.frame(rs$train$RS)
  colnames(rs_train)<-paste0(a[i],'CoxBoost')
  RS_train<-cbind(RS_train,rs_train)
  rs_test<-as.data.frame(rs$test$RS)
  colnames(rs_test)<-paste0(a[i],'CoxBoost')
  RS_test<-cbind(RS_test,rs_test)
  
  cc<- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
    rownames_to_column('ID')
  cc$Model <- paste0(a[i],'CoxBoost')
  result <- rbind(result,cc)
}

save(result,file = "data/machine_learning_result_all.rda")
save(RS_test,RS_train,file = "data/RS_train_test_all.rda")


#CoxBoost适用于具有大量预测因子的模型