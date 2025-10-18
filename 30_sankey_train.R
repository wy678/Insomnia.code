rm(list = ls())
setwd('E:/work/250324_sleep/16_sankey/train/')
load('E:/work/250324_sleep/1_data_prepare/data/train.rda')

## 数据准备
load('E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda')
label <- consensusCluster; colnames(label) <- 'Clustering subtype'
label$`Clustering subtype` <- ifelse(label$`Clustering subtype` == 1, 'Cluster 1', ifelse(label$`Clustering subtype`==2, 'Cluster 2', 'Cluster 3'))

label$`Invasive carcinoma type` <- phenoTrain[rownames(label), "InvCa.type"]
label$`Clinical group` <- phenoTrain[rownames(label), "ClinGroup"]
label$`Clinical group` <- gsub('p', '+', label$`Clinical group`); label$`Clinical group` <- gsub('n', '-', label$`Clinical group`)
label <- na.omit(label)

## 绘图
library(ggplot2)
library(ggsankey)
# 格式化数据
df <- label %>%
  make_long(`Invasive carcinoma type`, `Clustering subtype`, `Clinical group`)
# 使用ggasnkey绘图
# col <- viridis(10, alpha = 1, begin = 0, end = 1, direction = 1, option = "A")[c(8,7,3,6,2,5,4,9,10)]
col <- c('#ff7f50', '#1f77b4', '#9400d3', '#5fb404', '#37ade7', '#db7093', '#db8f1e', '#48d1cc', '#dda7c0', '#e83b8e', '#9acd32', '#ff4500', '#6a5acd')
sk <- ggplot(df, aes(x = x, 
                     next_x = next_x, 
                     node = node, 
                     next_node = next_node,
                     fill = factor(node),
                     label = node)) +
  geom_sankey(flow.alpha = 0.5, node.color = 1) +
  geom_sankey_label(size = 4, color = 1, fill = "white", family = 'serif') +
  scale_fill_manual(values = col) +
  labs(y = '', x = '') + 
  theme_sankey(base_size = 17) + 
  theme(text=element_text(size=17,family="serif",color="black",face= "bold"),
        axis.text.x=element_text(size=14,family="serif",color="black",face="bold"), 
        legend.position = "none")
sk
ggsave("result/brca_sankey_train.pdf", width = 7.5, height = 8.5, units = "in")
save(sk, file = "result/brca_sankey_train.rda")
