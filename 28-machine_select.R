
##################################################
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
setwd("E:/work/250324_sleep/20_machine_learning")
load('data/brca_train_test.rda')

##############################
mm <- lapply(brca, function(x){
  x<-rownames_to_column(x,var = "ID") #提取数据框的列名，新加一列
  x[,-c(1:3)] <- scale(x[,-c(1:3)])
  x$OS.time<-as.double(x$OS.time)
  x$OS<-as.double(x$OS)
  return(x)})

##################################
#### 准备工作 ####
##################################

result <- data.frame() #没有使用到
est_data <- mm[[1]]
val_data_list <- mm
pre_var <- colnames(est_data)[-c(1:3)]
est_dd <- est_data[,c('OS.time','OS',pre_var)]
rownames(est_dd) <- est_data$ID
val_dd_list <- lapply(val_data_list,function(x){x[,c('ID','OS.time','OS',pre_var)]})

rf_nodesize <- 5
seed <- 1

#####################RSF随机生存森林
set.seed(seed)
fit <- rfsrc(Surv(OS.time, OS)~., data = est_dd,  
             ntree = 1000,nodesize = rf_nodesize,    
             splitrule = 'logrank',
             importance = T,
             proximity = T,
             forest = T,
             seed = seed)

RSF<-fit[["importance"]][order(fit[["importance"]],decreasing = T)][1:ceiling((ncol(est_data)-3)/2)] %>% names() #保留一半的特征
est_dd_RSF <- est_data[,c('OS.time','OS',RSF)]
val_dd_list_RSF <- lapply(val_data_list,function(x){x[,c('OS.time','OS',RSF)]})

#####################lasso

x1 <- as.matrix(est_dd[,pre_var])
x2 <- as.matrix(Surv(est_dd$OS.time,est_dd$OS))

set.seed(seed)
alpha=1
fit = cv.glmnet(x1, x2,family = "cox",alpha=alpha,nfolds = 10)

pdf('result/lasso/lasso_plot.pdf',width = 8,height = 6)
par(family= "serif",font = 2)
plot(fit)
dev.off()

pdf('result/lasso/lasso_matplot.pdf',width = 8,height = 6)
par(family= "serif",font = 2)
matplot(log(fit$lambda), t(fit[["glmnet.fit"]][["beta"]]),xlab = "Log lambda", ylab = "Coefficients",
        type="l", main=NULL, lwd=2)
dev.off()

a<-coef(fit,s=fit$lambda.min) %>% summary() %>% data.frame()
est_dd_lasso <- est_data[,c('OS.time','OS',pre_var[a[,1]])]
val_dd_list_lasso <- lapply(val_data_list,function(x){x[,c('OS.time','OS',pre_var[a[,1]])]})




#####################StepCox.

a<-c("est_dd_both","val_dd_list_both","est_dd_backward","val_dd_list_backward")

for (direction in c("both", "backward")) {
  fit <- step(coxph(Surv(OS.time,OS)~.,est_dd),direction = direction)
  rid <- names(coef(fit))
  if(direction == "both"){
    rid = gsub('`', '', rid)
    assign(paste0(a[1]),est_data[,c('OS.time','OS',rid)])  #assign函数为环境中的变量赋值
    assign(paste0(a[2]),lapply(val_data_list,function(x){x[,c('OS.time','OS',rid)]}))
  }
  if(direction == "backward"){
    rid = gsub('`', '', rid)
    assign(paste0(a[3]),est_data[,c('OS.time','OS',rid)])
    assign(paste0(a[4]),lapply(val_data_list,function(x){x[,c('OS.time','OS',rid)]}))
  }
}

est_dd_all<-list(all=est_dd,RSF=est_dd_RSF,lasso=est_dd_lasso,
                 StepCox_both=est_dd_both,StepCox_backward=est_dd_backward)
val_dd_list_all<-list(all=val_dd_list,RSF=val_dd_list_RSF,lasso=val_dd_list_lasso,
                      StepCox_both=val_dd_list_both,StepCox_backward=val_dd_list_backward)

save(est_dd_all,val_dd_list_all,file = "data/machine_select2.rda")
