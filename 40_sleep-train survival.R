
################################################
rm(list=ls())
library(survminer)
library(survival)
library(survcomp)
library(prodlim)
library(ggplot2)
library(RColorBrewer)
library(MetBrewer)
setwd('E:/work/250324_sleep/21_risk_score_survival/')
load('E:/work/250324_sleep/20_machine_learning/data/RS_train_test_all.rda')
data<-cbind(RS_train$OS.time,RS_train$OS,RS_train$`StepCox[backward] + RSF`)
colnames(data)<-c("times","status","risk_score")
data<-as.data.frame(data)
data$risk_score<-as.numeric(as.character(data$risk_score))
data$times<-data$times/30


sur.cut <- surv_cutpoint(data,time="times",event="status",variables="risk_score",minprop=0.2)
summary(sur.cut)
sur.cat <- surv_categorize(sur.cut)
head(sur.cat)
sur.cat <- as.data.frame(sur.cat)
sur.cat$risk_score <- factor(sur.cat$risk_score, levels = c('low', 'high'))
fit1 <- survfit(Surv(times, status) ~risk_score, data = sur.cat)  
Bcox<-coxph(Surv(times, status)~risk_score, data = sur.cat)
summcph<-summary(Bcox)
summcph
summcph$sctest[3]
#mypalette<-brewer.pal(8,"Dark2")[c(5,6)]
#mypalette<-met.brewer("VanGogh2")[c(1,5)]
mypalette<-c("#63B2EE", "#F8CB7F")
p1<-ggsurvplot(fit1,legend.title="Group",
               main="Overall survival",
               legend.labs=c("Low","High"),
               pval=F, conf.int = T,#
               risk.table =T, # Add risk table
               #risk.table.col = "strata", # Change risk table color by groups
               linetype = "strata", # Change line type by groups
               palette = c("#63B2EE", "#F8CB7F"),
               surv.median.line = "hv", # Specify median survival
               ggtheme=theme_survminer(base_size=12,base_family="serif",
                                       font.main=c(14, "bold","black"),
                                       font.submain= c(13, "bold", "black"),
                                       font.caption = c(14, "bold", "black"),
                                       font.x=c(14, "bold", "black"),font.legend = c(14,"bold"),
                                       font.y=c(14, "bold", "black"),
                                       font.tickslab=c(13, "bold")))

p2<-p1+labs(x="Month")
p3<-p2$plot+ # ggtitle("Kaplan-Meier Curve based on risk score grouping in train set")+
  theme(plot.title=element_text(size=15,family="serif",color="black",face="bold",hjust=0.5 ))
p4<-p3+annotate("text", x=23.5, y=0.2, label="P<2.00e-16 ",color="black",cex=5) +  #计算得到p值为0，改为P-value<2.20e-16
  annotate("text", x=23.5, y=0.3, label="HR(high risk score)=124.3",color="black",cex=5)
p5<-p2$table+theme(legend.position="none")
p6<-ggarrange(p4,p5,heights=c(5,1.8),ncol=1,nrow=2, align = "v")
p6
sleep_train_rs<-p6
save(sleep_train_rs,file="result/survival/sleep_train_rs.rda")
ggsave("result/survival/sleep_train_rs.pdf",width=7,height=6)

#################################


