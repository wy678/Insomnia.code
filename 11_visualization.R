rm(list = ls())
library(dplyr)
setwd('E:/work/250324_sleep/10_enrichment/enrichment/kegg')

load('result/kegg_sigAll_c1_train.rda')
load('result/kegg_sigAll_c2_train.rda')
load('result/kegg_sigAll_c3_train.rda')

kegg_sig1 <- kegg_sig1@result %>% arrange(p.adjust, .by_group = F) %>% .[1:7, c(1:3, 6)] %>% separate(col = GeneRatio, into = c("Enriched genes", "Detected genes"), sep = '/', convert = T)
# kegg_sig2 <- kegg_sig2@result %>% arrange(p.adjust, .by_group = F)
# kegg_sig3 <- kegg_sig3@result %>% arrange(p.adjust, .by_group = F)

plot1 <- kegg_sig1[nrow(kegg_sig1):1, ]; plot1$Description <- factor(plot1$Description, levels = plot1$Description); plot1$p.adjust <- (-log(plot1$p.adjust, 2)); colnames(plot1)[5] <- 'LogP'
# plot2 <- kegg_sig2[nrow(kegg_sig2):1, ]; plot2$ID <- factor(plot2$ID, levels = plot2$ID)
# plot3 <- kegg_sig3[nrow(kegg_sig3):1, ]; plot3$ID <- factor(plot3$ID, levels = plot3$ID)

p<-ggplot(plot1, aes(x=Description, y=`Enriched genes`, fill=LogP)) + 
  geom_bar(stat="identity",position="dodge") + 
  coord_flip() +  
  xlab(' ') +   
  ylab('Gene Counts') +
  labs(title="Enriched KEGG terms", fill = "-LogP", ) +
  theme_test(base_size = 35)+ 
  scale_x_discrete(labels=function(x) str_wrap(x, width=50))+
  theme(plot.title = element_text(size=19,family="serif",color="black",face="bold",hjust=0.5, vjust = -0.2), #主标题居中
        axis.title=element_text(size=17,family="serif",color="black",face= "bold"),
        axis.text.y=element_text(size=15,family="serif",color="black",face="bold"),
        axis.text.x=element_text(size=15,family="serif",color="black",face="bold"),
        legend.title=element_text(size=15,family="serif",color="black",face="bold"),
        legend.text=element_text(size=14,family="serif",color="black",face="bold"))+
  scale_fill_gradientn(colors=c("#486b98", "#f5f2b1", "#b93735"), 
                       values=c(0, 0.15, 1), 
                       limits=c(min(plot1$LogP), max(plot1$LogP)), 
                       name = '-Log(p.adjust)')  
p
ggsave('result/kegg_barplot_gradient_c1.pdf', width = 8, height = 7)
save(p, file = 'result/kegg_barplot_gradient_c1.rda')

