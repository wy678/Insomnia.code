
#####################################
rm(list=ls())
setwd("E:/work/250324_sleep/15_estimate/train/")
load("data/estimateScore.rda")
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')

label <- consensusCluster

esti<-estimateScore[[1]]
sample<-rownames(esti)
bbb1<-cbind(sample,esti)

bb=data.frame(label)
sample<-rownames(bb)
bbb2<-cbind(sample,bb)

MerMat=merge(bbb1,bbb2,by="sample")
data1<-MerMat[,c(2:7)]
colnames(data1)<-c("CYT","Stromal score",
                   "Immune score","ESTIMATE score","Tumor purity","Cluster")

#-------------------------------------------------------------------------
library(reshape2)
library(ggpmisc)
library(ggpubr)
library(cowplot)
library(ggplot2)
library(dplyr)
require(magrittr)
library(forcats)
library(Hmisc)
library(scales)

data1$Cluster[which(data1$Cluster == 1)]<-"Cluster 1"
data1$Cluster[which(data1$Cluster == 2)]<-"Cluster 2"
data1$Cluster[which(data1$Cluster == 3)]<-"Cluster 3"
rownames(data1)<-MerMat$sample

plotAA <- melt(data1, id = "Cluster")
colnames(plotAA) <- c("Subtype", "variable", "value")
plotAA <- data.frame(plotAA)
plotAA <- na.omit(plotAA)
plotAA$Subtype <- factor(plotAA$Subtype, levels = c('Cluster 1', 'Cluster 2', 'Cluster 3'))
plotAA$variable <- as.character(plotAA$variable)
plotAA$value <- as.numeric(plotAA$value)
head(plotAA)
str(plotAA)
datA <- plotAA

## 
j = 1
geneMat <- unique(datA$variable)
dataA <- datA[which(datA[,2] == geneMat[j]), ]

p1 <- ggviolin(dataA, "Subtype", "value", 
               fill = "Subtype", #小提琴内部颜色对应的数据列
               color = "Subtype", #小提琴边框颜色对应的数据列  有时候这里会用默认即black，
               trim = T, 
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'),  #小提琴自定义颜色
               legend = "right", #图例添加在图的右侧
               legend.title = " ",#图例的标题
               font.legend = c(20, "plain", "black"), #图例字体的大小/样式/颜色
               font.y = 30,  #y轴标题字体大小
               font.tickslab = c(30,"plain","black"), #x轴 y轴刻度大小/样式/颜色
               add = FALSE,  #叠加箱线图
               add.params = list(   
                 fill = "white", #设置箱线图内部颜色
                 color = "black",  #设置箱线图边框
                 width = 0.2,   #箱线图的宽度
                 linetype = 1)) +
  # facet_wrap(~variable,nrow=2,scales = "free")+
  geom_boxplot(width=0.2,notch=TRUE) + 
  labs(x = 'Subtype', #设置x轴标题
       y = geneMat[j])+ #设置y轴标题
       # title = NULL) + #设置图片的标题
  scale_y_log10() + 
  stat_compare_means(method="kruskal.test",label.x.npc = 0.1,label.y.npc = 0.99) + 
  theme(axis.title.y = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.title.x = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.text.y=element_text(size=11,family="serif",color="black",face="plain"), 
        axis.text.x=element_text(size=11,family="serif",color="black",face="bold"),
        legend.title=element_text(size=11,family="serif",color="black",face="bold"),
        legend.text=element_text(size=12,family="serif",color="black",face="bold"),
        legend.position = 'none', 
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
        # strip.background = element_rect(fill="#E0E0E0"), 
        # strip.text.x=element_text(size=17,colour="black",face="bold",family="serif")
  )
p1


##
j = 2
geneMat <- unique(datA$variable)
dataB <- datA[which(datA[,2] == geneMat[j]), ]

p2 <- ggviolin(dataB, "Subtype", "value", 
               fill = "Subtype", #小提琴内部颜色对应的数据列
               color = "Subtype", #小提琴边框颜色对应的数据列  有时候这里会用默认即black，
               trim = T, 
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'),  #小提琴自定义颜色
               legend = "right", #图例添加在图的右侧
               legend.title = " ",#图例的标题
               font.legend = c(20, "plain", "black"), #图例字体的大小/样式/颜色
               font.y = 30,  #y轴标题字体大小
               font.tickslab = c(30,"plain","black"), #x轴 y轴刻度大小/样式/颜色
               add = FALSE,  #叠加箱线图
               add.params = list(   
                 fill = "white", #设置箱线图内部颜色
                 color = "black",  #设置箱线图边框
                 width = 0.2,   #箱线图的宽度
                 linetype = 1)) +
  # facet_wrap(~variable,nrow=2,scales = "free")+
  geom_boxplot(width=0.2,notch=TRUE) + 
  labs(x = 'Subtype', #设置x轴标题
       y = geneMat[j])+ #设置y轴标题
       # title = NULL) + #设置图片的标题
  stat_compare_means(method="kruskal.test",label.x.npc = 0.1,label.y.npc = 0.99) + 
  theme(axis.title.y = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.title.x = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.text.y=element_text(size=11,family="serif",color="black",face="plain"), 
        axis.text.x=element_text(size=11,family="serif",color="black",face="bold"),
        legend.title=element_text(size=11,family="serif",color="black",face="bold"),
        legend.text=element_text(size=12,family="serif",color="black",face="bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
        # strip.background = element_rect(fill="#E0E0E0"), 
        # strip.text.x=element_text(size=17,colour="black",face="bold",family="serif")
  )
p2


##
j = 3
geneMat <- unique(datA$variable)
dataC <- datA[which(datA[,2] == geneMat[j]), ]

p3 <- ggviolin(dataC, "Subtype", "value", 
               fill = "Subtype", #小提琴内部颜色对应的数据列
               color = "Subtype", #小提琴边框颜色对应的数据列  有时候这里会用默认即black，
               trim = T, 
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'),  #小提琴自定义颜色
               legend = "right", #图例添加在图的右侧
               legend.title = " ",#图例的标题
               font.legend = c(20, "plain", "black"), #图例字体的大小/样式/颜色
               font.y = 30,  #y轴标题字体大小
               font.tickslab = c(30,"plain","black"), #x轴 y轴刻度大小/样式/颜色
               add = FALSE,  #叠加箱线图
               add.params = list(   
                 fill = "white", #设置箱线图内部颜色
                 color = "black",  #设置箱线图边框
                 width = 0.2,   #箱线图的宽度
                 linetype = 1)) +
  # facet_wrap(~variable,nrow=2,scales = "free")+
  geom_boxplot(width=0.2,notch=TRUE) + 
  labs(x = 'Subtype', #设置x轴标题
       y = geneMat[j])+ #设置y轴标题
       # title = NULL) + #设置图片的标题
  stat_compare_means(method="kruskal.test",label.x.npc = 0.1,label.y.npc = 0.99) + 
  theme(axis.title.y = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.title.x = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.text.y=element_text(size=11,family="serif",color="black",face="plain"), 
        axis.text.x=element_text(size=11,family="serif",color="black",face="bold"),
        legend.title=element_text(size=11,family="serif",color="black",face="bold"),
        legend.text=element_text(size=12,family="serif",color="black",face="bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
        # strip.background = element_rect(fill="#E0E0E0"), 
        # strip.text.x=element_text(size=17,colour="black",face="bold",family="serif")
  )
p3



##
j = 4
geneMat <- unique(datA$variable)
dataD <- datA[which(datA[,2] == geneMat[j]), ]

p4 <- ggviolin(dataD, "Subtype", "value", 
               fill = "Subtype", #小提琴内部颜色对应的数据列
               color = "Subtype", #小提琴边框颜色对应的数据列  有时候这里会用默认即black，
               trim = T, 
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'),  #小提琴自定义颜色
               legend = "right", #图例添加在图的右侧
               legend.title = " ",#图例的标题
               font.legend = c(20, "plain", "black"), #图例字体的大小/样式/颜色
               font.y = 30,  #y轴标题字体大小
               font.tickslab = c(30,"plain","black"), #x轴 y轴刻度大小/样式/颜色
               add = FALSE,  #叠加箱线图
               add.params = list(   
                 fill = "white", #设置箱线图内部颜色
                 color = "black",  #设置箱线图边框
                 width = 0.2,   #箱线图的宽度
                 linetype = 1)) +
  # facet_wrap(~variable,nrow=2,scales = "free")+
  geom_boxplot(width=0.2,notch=TRUE) + 
  labs(x = 'Subtype', #设置x轴标题
       y = geneMat[j])+ #设置y轴标题
       # title = NULL) + #设置图片的标题
  # scale_y_log10()+
  stat_compare_means(method="kruskal.test",label.x.npc = 0.1,label.y.npc = 0.99) + 
  theme(axis.title.y = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.title.x = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.text.y=element_text(size=11,family="serif",color="black",face="plain"), 
        axis.text.x=element_text(size=11,family="serif",color="black",face="bold"),
        legend.title=element_text(size=11,family="serif",color="black",face="bold"),
        legend.text=element_text(size=12,family="serif",color="black",face="bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
        # strip.background = element_rect(fill="#E0E0E0"), 
        # strip.text.x=element_text(size=17,colour="black",face="bold",family="serif")
  )
p4

##
j = 5
geneMat <- unique(datA$variable)
dataE <- datA[which(datA[,2] == geneMat[j]), ]

p5 <- ggviolin(dataE, "Subtype", "value", 
               fill = "Subtype", #小提琴内部颜色对应的数据列
               color = "Subtype", #小提琴边框颜色对应的数据列  有时候这里会用默认即black，
               trim = T, 
               palette = c('#F18C8D', '#90EE90', '#ff9b6a'),  #小提琴自定义颜色
               legend = "right", #图例添加在图的右侧
               legend.title = " ",#图例的标题
               font.legend = c(20, "plain", "black"), #图例字体的大小/样式/颜色
               font.y = 30,  #y轴标题字体大小
               font.tickslab = c(30,"plain","black"), #x轴 y轴刻度大小/样式/颜色
               add = FALSE,  #叠加箱线图
               add.params = list(   
                 fill = "white", #设置箱线图内部颜色
                 color = "black",  #设置箱线图边框
                 width = 0.2,   #箱线图的宽度
                 linetype = 1)) +
  # facet_wrap(~variable,nrow=2,scales = "free")+
  geom_boxplot(width=0.2,notch=TRUE) + 
  labs(x = 'Subtype', #设置x轴标题
       y = geneMat[j])+ #设置y轴标题
       # title = NULL) + #设置图片的标题
  stat_compare_means(method="kruskal.test",label.x.npc = 0.1,label.y.npc = 0.99) + 
  theme(axis.title.y = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.title.x = element_text(size=14,family="serif",color="black",face= "bold"),
        axis.text.y=element_text(size=11,family="serif",color="black",face="plain"), 
        axis.text.x=element_text(size=11,family="serif",color="black",face="bold"),
        legend.title=element_text(size=11,family="serif",color="black",face="bold"),
        legend.text=element_text(size=12,family="serif",color="black",face="bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
        # strip.background = element_rect(fill="#E0E0E0"), 
        # strip.text.x=element_text(size=17,colour="black",face="bold",family="serif")
  )
p5


figure1<-plot_grid(p2+theme(legend.position = 'none'),
                   p3+theme(legend.position = 'none'),
                   p4+theme(legend.position = 'none'),
                   p5+theme(legend.position = 'none'),ncol=2)

ESTIMATE_vio_train<-figure1
ESTIMATE_vio_train
save(ESTIMATE_vio_train,file="result/ESTIMATE_vio_train1.rda")
ggsave("result/ESTIMATE_vio_train1.pdf",width=7.5,height=10,units="in")


###########################
CYT_vio_train<-p1
CYT_vio_train
save(CYT_vio_train,file="result/CYT_vio_train1.rda")
ggsave("result/CYT_vio_train1.pdf",width=5,height=5,units="in")

