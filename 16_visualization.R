rm(list=ls())
setwd('E:/work/250324_sleep/11_cibersort/')
load("E:/work/250324_sleep/1_data_prepare/data/train.rda")

#####堆砌条形图
load(file = "result/res_cibersort_train.rda")
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')
res_cibersort <- data.frame(res_cibersort[,1:22])
res_cibersort$SampleID <- rownames(res_cibersort)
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

colnames(res_cibersort2) <- c('Sample', 'Subtype', 'CellType', 'Proportion')
res_cibersort2$Subtype <- factor(res_cibersort2$Subtype, levels = c('Cluster 1', 'Cluster 2', 'Cluster 3'))
res_cibersort2$CellType <- factor(res_cibersort2$CellType, levels = sort(unique(res_cibersort2$CellType), decreasing = F))
res_cibersort2$Proportion <- as.double(res_cibersort2$Proportion)

# 准备宽格式数据
res_cibersort3 <- res_cibersort2 %>% pivot_wider(names_from = CellType, values_from = Proportion)
res_cibersort3 <- res_cibersort3[, -1]
Cluster1_group<-t(res_cibersort3[which(res_cibersort3$Subtype=='Cluster 1'),2:ncol(res_cibersort3)])
Cluster2_group<-t(res_cibersort3[which(res_cibersort3$Subtype=='Cluster 2'),2:ncol(res_cibersort3)])
Cluster3_group<-t(res_cibersort3[which(res_cibersort3$Subtype=='Cluster 3'),2:ncol(res_cibersort3)])

pvalue<-data.frame()
for(i in 2:ncol(res_cibersort3)){
  pvalue[i-1,1]<-kruskal.test(as.formula(paste(colnames(res_cibersort3)[i], "~ Subtype")), data = res_cibersort3)$p.value
  pvalue[i-1,2]<-median(Cluster1_group[i-1,])
  pvalue[i-1,3]<-median(Cluster2_group[i-1,])
  pvalue[i-1,4]<-median(Cluster3_group[i-1,])
}
rownames(pvalue)<-rownames(Cluster1_group)
colnames(pvalue)<-c("Pvale_kruskal","cluster 1","cluster 2","cluster 3")
pvalue$label <- ifelse(pvalue$Pvale_kruskal<0.05 & pvalue$Pvale_kruskal>=0.01, '*', 
                       ifelse(pvalue$Pvale_kruskal<0.01 & pvalue$Pvale_kruskal>=0.001, '**', 
                              ifelse(pvalue$Pvale_kruskal<0.001, '***', 'ns')))
pvalue$celltype <- rownames(pvalue); pvalue$celltype <- factor(pvalue$celltype, levels = sort(pvalue$celltype, decreasing = T))

# 自定义颜色
library(paletteer)
# my_color = paletteer_d(`"ggsci::default_nejm"`)
# my_color = colorRampPalette(my_color)(length(unique(res_cibersort2$Subtype)))
my_color <- c('#F06F7C','#B8F0EC', '#E29F4F')
# 画图
p1 <- ggplot(res_cibersort2,aes(Subtype,Proportion),color=factor(Subtype))+
  geom_violin(aes(fill=Subtype),scale = "width")+
  scale_fill_manual(values = my_color)+
  facet_grid(CellType~.,scales = "free_y")+
  scale_y_continuous(expand = c(0,0))+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    axis.title.x.bottom = element_blank(),
    axis.ticks.x.bottom = element_blank(),
    axis.text.x.bottom = element_text(hjust = 1,vjust = NULL,color = "black",size = 13,family = 'serif'),
    axis.title.y.left = element_blank(),
    axis.ticks.y.left = element_blank(),
    axis.text.y.left = element_blank(),
    legend.position = "none",
    panel.spacing.y = unit(0, "cm"),
    strip.text.y = element_text(angle=0,size = 13,hjust = 0,family = 'serif'),
    strip.background.y = element_blank()
  )
p1

p2 <- ggplot(pvalue, aes(x = celltype, y = 0)) +
  geom_text(aes(label = label), 
            family = "serif", 
            color = "black", 
            hjust = 0.5, 
            fontface = "bold", 
            size = 6, 
            angle = 90) +
  coord_flip() +
  ylim(c(0, 1.2)) +  # 留出一点空白
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank()
  )
p2

p3 <- p2 + p1 + plot_layout(widths=c(0.2, 0.8))
save(p3, file = 'result/go_c3_violin_train.rda')
pdf('result/go_c3_violin_train.pdf',width = 6,height = 9)
p3
dev.off()