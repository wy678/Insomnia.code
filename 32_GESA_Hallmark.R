
##################################
rm(list=ls())
library(GSVA)
library(clusterProfiler)
library(enrichplot)
library(tidyverse)
library(ggrepel)
library(cowplot)
setwd("E:/work/250324_sleep/23_hm_GSEA/hallmark/")
load("E:/work/250324_sleep/23_hm_GSEA/dea/result/brca_train_degs.rda")

hall<-read.gmt("data/h.all.v7.5.1.symbols.gmt")
hall<-separate(data = hall, col = term, into = c("Hallmark", "term"), sep = "HALLMARK_")
hall<-hall[,c(2:3)]

ge = DEGs_result$logFC
names(ge) = rownames(DEGs_result)
ge = sort(ge,decreasing = T)
head(ge)

set.seed(123)
GSEA_Hallmark<-GSEA(ge, TERM2GENE = hall,
                    nPerm=1000,
                    verbose=FALSE,by="fgsea",
                    pAdjustMethod="BH",
                    pvalueCutoff=1, 
                    seed = TRUE)

save(GSEA_Hallmark,file = "result/GSEA_Hallmark.rda")

output<-GSEA_Hallmark@result
write.csv(output,file="result/GSEA_Hallmark.csv")


# #富集网络图绘制：
# library(aPEAR)
# set.seed(1)
# p <- enrichmentNetwork(output[which(abs(output$NES)>1 & output$p.adjust<0.05), ],
#                        colorBy = 'NES',minClusterSize = 1,
#                        colorType = c("nes"),
#                        nodeSize = 'setSize',
#                        fontSize = 4,
#                        verbose = TRUE)
# save(p, file = 'aPEAR_41.rda')
# pdf('aPEAR_41.pdf', width = 10, height = 10)
# p
# dev.off()


################################
rm(list = ls())
setwd("E:/work/250324_sleep/23_hm_GSEA/hallmark/")
load("result/GSEA_Hallmark.rda")
output<-GSEA_Hallmark@result
output <- output[order(output$p.adjust, decreasing = F), ]

activeID <- which(output$NES>1 & output$p.adjust<0.05)
suppressID <- which(output$NES<(-1) & output$p.adjust<0.05)
if(length(activeID)>=5){
  top5 <- gseaplot2(GSEA_Hallmark, activeID[1:5], pvalue_table = FALSE, subplots = 1:2, base_size = 12)
  save(top5, file = "result/GSEA_Hallmark_top5_activated.rda")
  pdf('result/GSEA_Hallmark_top5_activated.pdf', width = 9, height = 6)
  top5
}
try({dev.off()},silent = T)
if(length(activeID)>=1 & length(activeID)<5){
  top5 <- gseaplot2(GSEA_Hallmark, activeID, pvalue_table = FALSE, subplots = 1:2, base_size = 12)
  save(top5, file = paste('result/GSEA_Hallmark_top', length(activeID), '_activated.rda', sep = ""))
  pdf(paste('result/GSEA_Hallmark_top', length(activeID), '_activated.pdf', sep = ""), width = 9, height = 6)
  top5
}
try({dev.off()},silent = T)


if(length(suppressID)>=5){
  low5 <- gseaplot2(GSEA_Hallmark, suppressID[1:5], pvalue_table = FALSE, subplots = 1:2, base_size = 12)
  save(low5, file = "result/GSEA_Hallmark_low5_suppressed.rda")
  pdf('result/GSEA_Hallmark_low5_suppressed.pdf', width = 9, height = 6)
  low5
}
try({dev.off()},silent = T)
if(length(suppressID)>=1 & length(suppressID)<5){
  low5 <- gseaplot2(GSEA_Hallmark, suppressID, pvalue_table = FALSE, subplots = 1:2, base_size = 12)
  save(low5, file = paste('result/GSEA_Hallmark_low', length(suppressID), '_suppressed.rda', sep = ""))
  pdf(paste('result/GSEA_Hallmark_low', length(suppressID), '_suppressed.pdf', sep = ""), width = 9, height = 6)
  low5
}
try({dev.off()},silent = T)
##################################################

xx<-GSEA_Hallmark
res<-xx@result
res<-res[order(res[,2],decreasing=F),]
res$Significant<-ifelse(res$p.adjust<0.05,"S","NS")
res$Enriched<-ifelse(res$NES>0,"Up","Down")
res<-tidyr::unite(res, "Sig_Enriched",Significant,Enriched)
res$Sig_Enriched <- factor(res$Sig_Enriched, levels = c('NS_Down', 'NS_Up', 'S_Down', 'S_Up'))

label_data <- subset(res,abs(NES)>1&p.adjust<0.05); label_data <- label_data[order(label_data$p.adjust, decreasing = F), ]
label_data <- label_data[c(which(label_data$NES>0)[1:6], which(label_data$NES<0)[1:6]), ]
label_data$nudge <- ifelse(label_data$NES>0, (3.75-label_data$NES), (-6-label_data$NES))

p<-ggplot(res,aes(x=NES, y=-log10(p.adjust)))+
  scale_x_continuous(limits=c(-6,6))+
  scale_y_continuous(limits = c(0, 2.5))+
  geom_point(aes(color=Sig_Enriched),size=4)+
  scale_color_manual(values=c("green","darkmagenta","orange","red"))+
  theme_bw(base_size=12)+
  geom_vline(xintercept=c(0), lty =2, lwd = 1.2, color = "#C1C1C1")+
  geom_hline(yintercept = (-log(0.05, 10)), lty =2, lwd = 1.2, color = "#C1C1C1")


p1<-p+geom_text_repel(data=label_data,
                      aes(label=Description),
                      family="serif",
                      size=3.8, 
                      segment.size=0.5,
                      segment.curvature = 0.3, 
                      segment.ncp = 3, 
                      segment.angle = 20, 
                      nudge_x = label_data$nudge,
                      nudge_y = 0.1,
                      direction="y", 
                      hjust=0,
                      box.padding=unit(0.5, "lines"), #边界框周围的填充量（标签间距）
                      point.padding=unit(0.4,"lines"), #标记点周围的填充量
                      max.overlaps = getOption("ggrepel.max.overlaps", default = 20))

p2<-p1+theme(plot.title = element_text(size=18,family="serif",color="black",face="bold",hjust=0.5), 
             axis.title=element_text(size=17,family="serif",color="black",face= "bold"),
             axis.text.y=element_text(size=16,family="serif",color="black",face="bold"),
             axis.text.x=element_text(size=16,family="serif",color="black",face="bold"),
             legend.title=element_text(size=16,family="serif",color="black",face="bold"),
             legend.text=element_text(size=15,family="serif",color="black",face="bold")
)
p3<-p2+labs(x="NES",y="-log10(P-value)")
p3

GSEA_Hallmark_vol <- p3
ggsave("result/GSEA_Hallmark_vol.pdf", width=7.5, height=7.5, units="in")
save(GSEA_Hallmark_vol, file="result/GSEA_Hallmark_vol.rda")

############################################
