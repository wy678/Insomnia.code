options(warn = 1)

#############################################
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
#library(CoxBoost)
setwd("E:/work/250324_sleep/20_machine_learning")
load("data/machine_select.rda")

result <- data.frame()
rf_nodesize <- 5
seed <- 1

##################### 

a<-c("","RSF + ","Lasso + ","StepCox[both] + ","StepCox[backward] + ")

RS_train<-data.frame(val_dd_list_all$all$train$OS.time,val_dd_list_all$all$train$OS)
colnames(RS_train)<-c('OS.time','OS')
RS_test<-data.frame(val_dd_list_all$all$test$OS.time,val_dd_list_all$all$test$OS)
colnames(RS_test)<-c('OS.time','OS')

for (i in 1:length(est_dd_all)) {
  est_dd <- est_dd_all[[i]]
  val_dd_list <- val_dd_list_all[[i]]
  pre_var <- colnames(est_dd)[-c(1:2)]
  
  ##################################
  #### 1-1.RSF ####
  ##################################
  print(paste(i, 'RSF', sep = '+'))

  set.seed(seed)
  fit <- rfsrc(Surv(OS.time,OS)~.,data = est_dd,
               ntree = 1000,nodesize = rf_nodesize,##该值建议多调整  
               splitrule = 'logrank',
               importance = T,
               proximity = T,
               forest = T,
               seed = seed)
  rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=predict(fit,newdata = x)$predicted)}) #目标变量的预测值
  rs_train<-as.data.frame(rs$train$RS)
  colnames(rs_train)<-paste0(a[i],'RSF')
  RS_train<-cbind(RS_train,rs_train)
  rs_test<-as.data.frame(rs$test$RS)
  colnames(rs_test)<-paste0(a[i],'RSF')
  RS_test<-cbind(RS_test,rs_test)
  
  cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
    rownames_to_column('ID') #concordance函数用于提取C-index
  cc$Model <- paste0(a[i],'RSF')
  result <- rbind(result,cc)
  
  
  
  ##################################
  #### 2-1.Enet ####
  ##################################
  print(paste(i, 'Enet', sep = '+'))

  x1 <- as.matrix(est_dd[,pre_var])
  x2 <- as.matrix(Surv(est_dd$OS.time,est_dd$OS))
  
  for (alpha in seq(0,1,0.1)) {
    print(paste(i, 'Enet', alpha, sep = "+"))
    set.seed(seed)
    fit = cv.glmnet(x1, x2,family = "cox",alpha=alpha,nfolds = 10)
    rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=as.numeric(predict(fit,type='link',newx=as.matrix(x[,-c(1,2)]),s=fit$lambda.min)))})
    rs_train<-as.data.frame(rs$train$RS)
    colnames(rs_train)<-paste0(a[i],'Enet','[α=',alpha,']')
    RS_train<-cbind(RS_train,rs_train)
    rs_test<-as.data.frame(rs$test$RS)
    colnames(rs_test)<-paste0(a[i],'Enet','[α=',alpha,']')
    RS_test<-cbind(RS_test,rs_test)
    
    cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
      rownames_to_column('ID')
    cc$Model <- paste0(a[i],'Enet','[α=',alpha,']')
    result <- rbind(result,cc)
   
  }
  lasso<-coef(fit,s=fit$lambda.min)
  
  ##################################
  #### 3-1.StepCox ####
  ##################################
  print(paste(i, 'stepCox', sep = '+'))

  for (direction in c("both", "backward", "forward")) {
    print(paste(i, 'stepcox', direction, sep = "+"))
    fit <- step(coxph(Surv(OS.time,OS)~.,est_dd),direction = direction)
    rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=predict(fit,type = 'risk',newdata = x))})
    rs_train<-as.data.frame(rs$train$RS)
    colnames(rs_train)<-paste0(a[i],'StepCox','[',direction,']')
    RS_train<-cbind(RS_train,rs_train)
    rs_test<-as.data.frame(rs$test$RS)
    colnames(rs_test)<-paste0(a[i],'StepCox','[',direction,']')
    RS_test<-cbind(RS_test,rs_test)
    
    cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
      rownames_to_column('ID')
    cc$Model <- paste0(a[i],'StepCox','[',direction,']')
    result <- rbind(result,cc)
    
  }
  
  ##################################
  #### 5.plsRcox####
  ##################################
  print(paste(i, 'plsRcox', sep = '+'))

  set.seed(seed)
  cv.plsRcox.res=cv.plsRcox(list(x=est_dd[,pre_var],time=est_dd$OS.time,status=est_dd$OS),nt=10,verbose = FALSE)
  fit <- plsRcox(est_dd[,pre_var],time=est_dd$OS.time,event=est_dd$OS,nt=as.numeric(cv.plsRcox.res[5]))
  rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=as.numeric(predict(fit,type="lp",newdata=x[,-c(1,2)])))})
  rs_train<-as.data.frame(rs$train$RS)
  colnames(rs_train)<-paste0(a[i],'plsRcox')
  RS_train<-cbind(RS_train,rs_train)
  rs_test<-as.data.frame(rs$test$RS)
  colnames(rs_test)<-paste0(a[i],'plsRcox')
  RS_test<-cbind(RS_test,rs_test)
  
  cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
    rownames_to_column('ID')
  cc$Model <- paste0(a[i],'plsRcox')
  result <- rbind(result,cc)
  
  
  ##################################
  #### 6.superpc####
  ##################################
  print(paste(i, 'superpc', sep = '+'))

  data <- list(x=t(est_dd[,-c(1,2)]),y=est_dd$OS.time,censoring.status=est_dd$OS,featurenames=colnames(est_dd)[-c(1,2)])
  set.seed(seed)
  fit <- superpc.train(data = data,type = 'survival',s0.perc = 0.5) #default
  cv.fit <- superpc.cv(fit,data,n.threshold = 20,#default 
                       n.fold = 10,
                       n.components=3,
                       min.features=5,
                       max.features=nrow(data$x),
                       compute.fullcv= TRUE,
                       compute.preval=TRUE)
  rs <- lapply(val_dd_list,function(w){
    test <- list(x=t(w[,-c(1,2)]),y=w$OS.time,censoring.status=w$OS,featurenames=colnames(w)[-c(1,2)])
    ff <- superpc.predict(fit,data,test,threshold = cv.fit$thresholds[which.max(cv.fit[["scor"]][1,])],n.components = 1)
    rr <- as.numeric(ff$v.pred)
    rr2 <- cbind(w[,1:2],RS=rr)
    return(rr2)
  })
  rs_train<-as.data.frame(rs$train$RS)
  colnames(rs_train)<-paste0(a[i],'SuperPC')
  RS_train<-cbind(RS_train,rs_train)
  rs_test<-as.data.frame(rs$test$RS)
  colnames(rs_test)<-paste0(a[i],'SuperPC')
  RS_test<-cbind(RS_test,rs_test)
  
  cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
    rownames_to_column('ID')
  cc$Model <- paste0(a[i],'SuperPC')
  result <- rbind(result,cc)
  
  ##################################
  #### 7.GBM ####
  ##################################
  print(paste(i, 'GBM', sep = '+'))

  set.seed(seed)
  fit <- gbm(formula = Surv(OS.time,OS)~.,data = est_dd,distribution = 'coxph',
             n.trees = 10000,
             interaction.depth = 3,
             n.minobsinnode = 10,
             shrinkage = 0.001,
             cv.folds = 10,n.cores = 6)
  # find index for number trees with minimum CV error
  best <- which.min(fit$cv.error)
  set.seed(seed)
  fit <- gbm(formula = Surv(OS.time,OS)~.,data = est_dd,distribution = 'coxph',
             n.trees = best,
             interaction.depth = 3,
             n.minobsinnode = 10,
             shrinkage = 0.001,
             cv.folds = 10,n.cores = 8)
  rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=as.numeric(predict(fit,x,n.trees = best,type = 'link')))})
  rs_train<-as.data.frame(rs$train$RS)
  colnames(rs_train)<-paste0(a[i],'GBM')
  RS_train<-cbind(RS_train,rs_train)
  rs_test<-as.data.frame(rs$test$RS)
  colnames(rs_test)<-paste0(a[i],'GBM')
  RS_test<-cbind(RS_test,rs_test)
  
  cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
    rownames_to_column('ID')
  cc$Model <- paste0(a[i],'GBM')
  result <- rbind(result,cc)
  
  ##################################
  #### 8.survivalsvm ####
  ##################################
  print(paste(i, 'survivalsvm', sep = '+'))

  fit = survivalsvm(Surv(OS.time,OS)~., data= est_dd, gamma.mu = 1)
  
  rs <- lapply(val_dd_list,function(x){cbind(x[,1:2],RS=as.numeric(predict(fit, x)$predicted))})
  rs_train<-as.data.frame(rs$train$RS)
  colnames(rs_train)<-paste0(a[i],'survival-SVM')
  RS_train<-cbind(RS_train,rs_train)
  rs_test<-as.data.frame(rs$test$RS)
  colnames(rs_test)<-paste0(a[i],'survival-SVM')
  RS_test<-cbind(RS_test,rs_test)
  
  cc <- data.frame(Cindex=sapply(rs,function(x){as.numeric(summary(coxph(Surv(OS.time,OS)~RS,x))$concordance[1])}))%>%
    rownames_to_column('ID')
  cc$Model <- paste0(a[i],'survival-SVM')
  result <- rbind(result,cc)
  
  print(i)
}

save(result,file = "data/machine_learning_result.rda")
save(RS_test,RS_train,file = "data/RS_train_test.rda")



#superpc.cv：该函数使用交叉验证的形式来估计监督主成分中的最优特征阈值