
#####################################################
rm(list=ls())
library(survminer)
library(survival)
library(ggplot2)
library(RColorBrewer)
setwd("E:/work/250324_sleep/9_time_matrics/")
load("E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda")
load("E:/work/250324_sleep/1_data_prepare/data/train.rda")

consensusData <- phenoTrain[rownames(consensusCluster), 53:54]
consensusData$cc <- consensusCluster[, 1]
consensusData$DRFi_days <- as.numeric(round(consensusData$DRFi_days/30, 1))
consensusData$DRFi_event <- as.numeric(consensusData$DRFi_event)
consensusData$cc <- factor(as.character(consensusData$cc), levels = c("1", "2", "3"))
consensusData <- na.omit(consensusData)

fit<-survfit(Surv(`DRFi_days`, `DRFi_event`)~cc, data = consensusData)
Bcox<-coxph(Surv(`DRFi_days`, `DRFi_event`)~cc, data = consensusData)
summcph<-summary(Bcox)
summcph
summcph$sctest[3]

p1<-ggsurvplot(fit,legend.title="Subtype",
               main="times",
               legend.labs = paste0(paste0('Cluster ', 1:3, sep = ""), '   ', sep = ""),
               pval=F, conf.int = T,
               risk.table =T, # Add risk table
               #risk.table.col = "strata", # Change risk table color by groups
               linetype = "strata", # Change line type by groups
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'), 
               surv.median.line = "hv", # Specify median survival
               ggtheme=theme_survminer(base_size=13,base_family="serif",
                                       font.main=c(15, "bold","black"),
                                       font.submain= c(14, "bold", "black"),
                                       font.caption = c(14, "bold", "black"),
                                       font.x=c(15, "bold", "black"),font.legend = c(16,"bold"),
                                       font.y=c(15, "bold", "black"),
                                       font.tickslab=c(14, "bold")))

p2<-p1+labs(x="Month")
p3<-p2$plot+ggtitle("Distant recurrence-free interval of training cohort")+
  theme(plot.title=element_text(size=15,family="serif",color="black",face="bold",hjust=0.5))
p4<-p3+annotate("text", x=50, y=0.25, label="P=6.34e-13",color="black",cex=6)
p5<-p2$table+theme(legend.position="none")
p6<-ggarrange(p4,p5,heights=c(5,1.8),ncol=1,nrow=2, align = "v")
p6
survival_cc<-p6
ggsave("E:/work/250324_sleep/9_time_matrics/result/DRFi/DRFi_curve_train.pdf",width = 6,height = 6)
save(survival_cc,file="E:/work/250324_sleep/9_time_matrics/result/DRFi/DRFi_curve_train.rda")
#####################################





#####################################################
rm(list=ls())
library(survminer)
library(survival)
library(ggplot2)
library(RColorBrewer)
setwd("E:/work/250324_sleep/9_time_matrics/")
load("E:/work/250324_sleep/6_cc/test/result/consensus_3_cluster.rda")
load("E:/work/250324_sleep/1_data_prepare/data/test.rda")

consensusData <- phenoTest[rownames(consensusCluster), 53:54]
consensusData$cc <- consensusCluster[, 1]
consensusData$DRFi_days <- as.numeric(round(consensusData$DRFi_days/30, 1))
consensusData$DRFi_event <- as.numeric(consensusData$DRFi_event)
consensusData$cc <- factor(as.character(consensusData$cc), levels = c("1", "2", "3"))
consensusData <- na.omit(consensusData)

fit<-survfit(Surv(`DRFi_days`, `DRFi_event`)~cc, data = consensusData)
Bcox<-coxph(Surv(`DRFi_days`, `DRFi_event`)~cc, data = consensusData)
summcph<-summary(Bcox)
summcph
summcph$sctest[3]

p1<-ggsurvplot(fit,legend.title="Subtype",
               main="times",
               legend.labs = paste0(paste0('Cluster ', 1:3, sep = ""), '   ', sep = ""),
               pval=F, conf.int = T,
               risk.table =T, # Add risk table
               #risk.table.col = "strata", # Change risk table color by groups
               linetype = "strata", # Change line type by groups
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'), 
               surv.median.line = "hv", # Specify median survival
               ggtheme=theme_survminer(base_size=13,base_family="serif",
                                       font.main=c(15, "bold","black"),
                                       font.submain= c(14, "bold", "black"),
                                       font.caption = c(14, "bold", "black"),
                                       font.x=c(15, "bold", "black"),font.legend = c(16,"bold"),
                                       font.y=c(15, "bold", "black"),
                                       font.tickslab=c(14, "bold")))

p2<-p1+labs(x="Month")
p3<-p2$plot+ggtitle("Distant recurrence-free interval of testing cohort")+
  theme(plot.title=element_text(size=15,family="serif",color="black",face="bold",hjust=0.5))
p4<-p3+annotate("text", x=50, y=0.25, label="P=3.83e-12",color="black",cex=6)
p5<-p2$table+theme(legend.position="none")
p6<-ggarrange(p4,p5,heights=c(5,1.8),ncol=1,nrow=2, align = "v")
p6
survival_cc<-p6
ggsave("E:/work/250324_sleep/9_time_matrics/result/DRFi/DRFi_curve_test.pdf",width = 6,height = 6)
save(survival_cc,file="E:/work/250324_sleep/9_time_matrics/result/DRFi/DRFi_curve_test.rda")
#####################################