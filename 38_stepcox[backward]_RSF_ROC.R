
###########################################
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
library(survivalROC)
library(survcomp)
library(Hmisc)
#library(CoxBoost)
setwd("E:/work/250324_sleep/20_machine_learning")
load("data/machine_select.rda") #第一层机器学习算法结果

result <- data.frame()
rf_nodesize <- 5
seed <- 1

est_dd <- est_dd_all[["StepCox_backward"]]
val_dd_list <- val_dd_list_all[["StepCox_backward"]]
pre_var <- colnames(est_dd)[-c(1:2)]


set.seed(seed)
fit <- rfsrc(Surv(OS.time,OS)~.,data = est_dd,
             ntree = 1000,nodesize = rf_nodesize,##该值建议多调整  
             splitrule = 'logrank',
             importance = T,
             proximity = T,
             forest = T,
             seed = seed)


est_dd_predict <- est_dd_all[["StepCox_backward"]]
pred_cox = predict(fit,est_dd_predict[,3:ncol(est_dd_predict)])

pred_cox <- pred_cox[["predicted"]]  #和步骤3中预测的结果相同


### 特征重要性
vs.pbc<-var.select(object=fit,conservative="high")
topvars<-vs.pbc$topvars

raw.imp<-fit$importance

normalize<-function(x){
  return((x-min(x))/(max(x)-min(x)))}
rel.imp <- normalize(raw.imp)

imp.res <- data.frame(gene = names(raw.imp),
                      raw.importance = raw.imp,
                      rel.importance = rel.imp,
                      stringsAsFactors = F)

rel.imp.sel<-rel.imp
rel.imp.sel<-sort(rel.imp.sel)
rel.imp.sel

pdf(file="result/stepcox[backward]_RSF/train_stepcox[backward]_RSF.pdf", width=10, height=7.3)

xrange <- range(pretty(range(rel.imp.sel)))
yrange <- c(1,length(rel.imp.sel))
par(bty = "o", mgp = c(1.5,.33,0), mar = c(3,20,1,2), las = 1, tcl = -.25)
par(family="serif")
plot(NULL,NULL,
     xlim = xrange,
     ylim = yrange,
     xlab = "Variable Relative Importance",
     ylab = "",
     yaxt = "n",
     las = 1)
axis(side = 2,at = 1:length(rel.imp.sel),names(rel.imp.sel))
for (i in 1:length(rel.imp.sel)) {
  lines(c(xrange[1],rel.imp.sel[i]),
        c(i,i),
        lwd = 2.5,
        col = "steelblue")
}
dev.off()
###


################绘制ROC曲线
library(survivalROC)
library(timeROC)
library(survival)
library(ggplot2)

time_roc_res <- timeROC(T = est_dd_predict$OS.time,  #时间依赖ROC曲线
                        delta = est_dd_predict$OS,
                        marker = pred_cox,
                        #关于marker后的“-”，若为保护性因素（得分越高，OS越好），应添加；
                        #若为风险因素（得分越高，OS越差），应舍去。
                        cause = 1,  #事件结局
                        weighting="marginal",
                        times = c(1 * 365, 3 * 365, 5 * 365),
                        #若time的单位是月，此处应*12，若单位是天，此处应*365
                        ROC = TRUE,
                        iid = TRUE)  #iid为TRUE保存置信区间

time_roc_res$AUC
confint(time_roc_res, level = 0.95)$CI_AUC#看一眼各自的可信区间
#提取建模结果
time_ROC_df <- data.frame(TP_1year = time_roc_res$TP[, 1],
                          FP_1year = time_roc_res$FP[, 1],
                          TP_3year = time_roc_res$TP[, 2],
                          FP_3year = time_roc_res$FP[, 2],
                          TP_5year = time_roc_res$TP[, 3],
                          FP_5year = time_roc_res$FP[, 3])

#4.ggplot函数作图
p1 <- ggplot(data = time_ROC_df) +
  geom_line(aes(x = FP_1year, y = TP_1year), size = 1, color = "#BC3C29FF") +
  geom_line(aes(x = FP_3year, y = TP_3year), size = 1, color = "#0072B5FF") +
  geom_line(aes(x = FP_5year, y = TP_5year), size = 1, color = "#E18727FF") +
  geom_abline(slope = 1, intercept = 0, color = "grey", size = 1.5, linetype = 2) +
  theme_bw(base_size=12) +
  annotate("text",
           x = 0.75, y = 0.25, size = 6,
           label = paste0("AUC at 1 years = ", 
                          sprintf("%.3f", time_roc_res$AUC[[1]])), 
           color = "#BC3C29FF", family = 'serif', fontface = 'bold') +#添加注释，下同
  annotate("text",
           x = 0.75, y = 0.15, size = 6,
           label = paste0("AUC at 3 years = ", 
                          sprintf("%.3f", time_roc_res$AUC[[2]])), 
           color = "#0072B5FF", family = 'serif', fontface = 'bold') +#添加注释，下同
  annotate("text",
           x = 0.75, y = 0.05, size = 6,
           label = paste0("AUC at 5 years = ", 
                          sprintf("%.3f", time_roc_res$AUC[[3]])), 
           color = "#E18727FF", family = 'serif', fontface = 'bold') +#添加注释
  labs(x = "False positive rate", y = "True positive rate") +#添加x轴和y轴的标题
  ggtitle('Time-dependent ROC curve of StepCox_backward+RSF on training set')+#添加ROC曲线的标题
  theme(plot.title = element_text(size=16,family="serif",color="black",face="bold",hjust=0.5), #plot.title设置标题格式
        axis.text.y=element_text(size=14,family="serif",color="black",face="bold"),
        axis.text.x=element_text(size=14,family="serif",color="black",face="bold"),
        axis.title.x = element_text(size=15,family="serif",color="black",face= "bold", margin = margin(c(15, 0, 0, 0))),
        axis.title.y = element_text(size=15,family="serif",color="black",face= "bold", margin = margin(c(0, 15, 0, 0))))
p1

backward_RSF_ROC <- p1
ggsave("result/stepcox[backward]_RSF/stepcox[backward]_RSF_ROC.pdf",width=8,height=8,units="in")
save(backward_RSF_ROC,file="result/stepcox[backward]_RSF/stepcox[backward]_RSF_ROC.rda")

