rm(list=ls())
setwd('E:/work/250324_sleep/11_cibersort/')
load("E:/work/250324_sleep/1_data_prepare/data/train.rda")

#####CIBERSORT
##过滤极低表达基因
minRow <- rowMeans(expTrain) > 0.1#按平均表达值筛选
minNum <- rowSums(expTrain > 0) > (0.8*ncol(expTrain)) #至少在80%的样本中表达的基因
#minNum <- rowSums(exp_TPM > 0) >= (1*ncol(exp_TPM))
expTrain <- expTrain[minRow & minNum,]
dim(expTrain)
mixed_expr <- expTrain

library(CIBERSORT)
#读取包自带的LM22文件（免疫细胞特征基因文件）
#sig_matrix <- system.file("extdata", "LM22.txt", package = "CIBERSORT")
data(LM22)
set.seed(123456)
res_cibersort <- cibersort(sig_matrix = LM22, mixture_file = mixed_expr,perm = 1000,QN = F)
save(res_cibersort,file = "result/res_cibersort_train.rda")  


#####堆砌条形图
load(file = "result/res_cibersort_train.rda")
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')
res_cibersort <- data.frame(res_cibersort[,1:22])
res_cibersort$SampleID <- rownames(res_cibersort)
identical(colnames(mixed_expr),rownames(res_cibersort)) #检查两个变量完全一致
head(res_cibersort)
res_cibersort$Group <- consensusCluster[rownames(res_cibersort), ]; res_cibersort$Group <- ifelse(res_cibersort$Group==1, 'Cluster 1', ifelse(res_cibersort$Group==2, 'Cluster 2', 'Cluster 3'))
table(res_cibersort$Group)

library(tidyr)
# 使用 pivot_longer 转换数据
res_cibersort2 <- pivot_longer(
  data = res_cibersort,
  cols = colnames(res_cibersort)[1:22],  # 选择需要转换的列:
  names_to = "CellType",        # 新列名：存储原列名（变量名）
  values_to = "Fraction"           # 新列名：存储对应的值
)
head(res_cibersort2)

res_cibersort2$Group <- factor(res_cibersort2$Group,levels = c("Cluster 1","Cluster 2", "Cluster 3"))
res_cibersort2$CellType <- gsub("[.]"," ",res_cibersort2$CellType)

library(ggpubr)
library(RColorBrewer)
mypalette <- colorRampPalette(brewer.pal(8,"Set2"))
p1 <- ggplot(res_cibersort2, aes(x = SampleID,y = Fraction)) + 
  geom_bar(stat = 'identity',position = "stack",aes(fill = CellType))+
  facet_grid(~Group, scales = "free_x", space = 'free') + 
  scale_y_continuous(expand = c(0,0)) +
  scale_fill_manual(values = mypalette(22)) +
  labs(x = NULL, y = "Relative Proportion") +
  theme_bw(base_size = 18)

p1 <- p1 +
  theme(axis.text.x = element_blank(), #去除x轴标签
        axis.ticks.x = element_blank(), #去除x轴分隔线
        axis.text.y=element_text(size=11,family="serif",color="black",face="bold"),
        axis.title.y=element_text(size=15,family="serif",color="black",face= "bold"),
        legend.position = "bottom", 
        legend.title = element_blank(),  #去除图例标题
        legend.text=element_text(size=12,family="serif",color="black",face="bold"),
        strip.background = element_rect(fill = c("white")), # 分面背景更改为白色
        strip.text = element_text(size = 16,colour = "black",face="bold",family="serif")) + ## 分面字体为黑色
  guides(fill = guide_legend(ncol = 4)) #根据ncol或者nrow设置图例显示行数或列数（设置一个即可）
p1
ggsave('result/stack_bar.pdf', width = 10, height = 7)
save(p1, file = 'result/stack_bar.rda')



#####箱线图
p2 <- ggplot(res_cibersort2,aes(x = CellType,y = Fraction,fill = factor(CellType))) +
  geom_boxplot(outlier.shape = NA, width = 0.8, show.legend = FALSE) +
  scale_fill_manual(values = mypalette(22))  +
  labs(x = NULL,y = 'Relative Proportion',fill = NULL) +
  theme_bw(base_size = 18) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1,size = 13,family="serif",color="black",face="bold"), 
        axis.text.y=element_text(size=13,family="serif",color="black",face="bold"), 
        axis.title.x = element_blank(),
        axis.title.y=element_text(size=15,family="serif",color="black",face= "bold"), 
        legend.position = "none")
p2
ggsave('result/boxplot.pdf', width = 12, height = 6)
save(p2, file = 'result/boxplot.rda')


#####小提琴图
p3 <- ggplot(res_cibersort2,aes(x = CellType,y = Fraction,fill = factor(CellType))) +
  geom_violin(scale = "width",alpha = 0.8,linewidth = 0.5,width = 1) +
  geom_boxplot(outlier.shape = NA, width = 0.4, show.legend = FALSE) +
  scale_fill_manual(values = mypalette(22)) +
  labs(x = NULL,y = 'Relative Proportion',fill = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1,size = 13,family="serif",color="black",face="bold"), 
        axis.text.y=element_text(size=13,family="serif",color="black",face="bold"), 
        axis.title.x = element_blank(),
        axis.title.y=element_text(size=15,family="serif",color="black",face= "bold"), 
        legend.position = "none")
p3
ggsave('result/violin.pdf', width = 14, height = 7)
save(p3, file = 'result/violin.rda')


#####组件非参数检验
p22 <- ggplot(res_cibersort2,aes(x = CellType,y = Fraction,fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.8) +
  scale_fill_manual(values = c("#F06F7C", "#B8F0EC","#E29F4F")) +
  labs(x = NULL,y = 'Relative Proportion') +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1,size = 14,family="serif",color="black",face="bold"), 
        axis.text.y=element_text(size=14,family="serif",color="black",face="bold"), 
        axis.title.x = element_blank(),
        axis.title.y=element_text(size=16,family="serif",color="black",face= "bold"), 
        legend.title = element_blank(),
        legend.text=element_text(size=15,family="serif",color="black",face="bold"),
        legend.position = "top")
library(ggpubr)
p22 <- p22 + stat_compare_means(aes(group = Group,label = ..p.signif..),
                                method = "kruskal.test",label.y = 0.6,size = 6,family = 'serif', fontface = 'bold')
p22
ggsave('result/boxplot_group.pdf', width = 15, height = 7)
save(p22, file = 'result/boxplot_group.rda')


#####分组小提琴图
#每组最大值——显著性符号的位置
library(dplyr)
Marker <- res_cibersort2 %>% group_by(CellType,Group) %>% summarise(Max = max(Fraction))
Marker <- Marker[order(Marker$CellType,Marker$Max,decreasing = T),]
Marker <- Marker[!duplicated(Marker$CellType),]
Marker$X <- 1:22

##确保Marker与res_cibersort2的顺序对应
Marker$CellType <- factor(Marker$CellType,levels = unique(Marker$CellType))
res_cibersort2$CellType <- factor(res_cibersort2$CellType,levels = unique(Marker$CellType))
p32 <- ggplot(res_cibersort2,aes(x = CellType,y = Fraction,fill = Group)) +
  geom_violin(scale = "width",alpha = 0.6,linewidth = 0.5,width = 1)+
  ##去除本体，仅保留两侧胡须
  geom_boxplot(width = 0, position = position_dodge(1), 
               outlier.shape = NA,alpha = 0.1,show.legend = FALSE) +
  ##中位数点
  stat_summary(fun = "median",geom = "point",shape = 16, 
               size = 3, color = "white",position = position_dodge(1))+
  #分组添加颜色
  scale_fill_manual(values = c("#BBB8D7", "#88CCC1","#ED7C6E")) +  
  #设置纵坐标
  scale_y_continuous(expand = c(0,0),limits = c(0,0.75),breaks = seq(0,0.6,0.2)) +
  #按分组进行统计检验
  stat_compare_means(aes(group = Group), 
                     method = "kruskal",
                     paired = F,
                     symnum.args = list(cutpoint = c(0,0.001,0.01,0.05,1),
                                        symbols = c("***","**","*","NS.")),
                     label = "p.signif",
                     label.y = Marker$Max + 0.03,      #显著性符号的位置
                     size = 6, family = 'serif', fontface = 'bold') +                               
  #在显著性符号下面添加一条短线
  geom_segment(data = Marker,
               aes(x = X - 0.3,y = Max + 0.02,
                   xend = X + 0.3,yend = Max + 0.02),
               size = 0.8) +
  labs(x = NULL,y = 'Relative Proportion',fill = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1,size = 14,family="serif",color="black",face="bold"), 
        axis.text.y=element_text(size=14,family="serif",color="black",face="bold"), 
        axis.title.x = element_blank(),
        axis.title.y=element_text(size=16,family="serif",color="black",face= "bold"), 
        panel.border = element_rect(size = 1.2),
        legend.title = element_blank(),
        legend.text=element_text(size=15,family="serif",color="black",face="bold"),
        legend.position.inside = c(0.08,0.8))
p32
ggsave('result/violin_group.pdf', width = 17, height = 8)
save(p32, file = 'result/violin_group.rda')


