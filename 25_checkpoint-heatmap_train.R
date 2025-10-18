
#####################################
rm(list=ls())
library(GEOquery)
library(ComplexHeatmap)
library(ggplot2)
library(survminer)
setwd("E:/work/250324_sleep/12_heatmap/icp/")
load("E:/work/250324_sleep/1_data_prepare/data/train.rda")
colnames(phenoTrain)[44] <- 'Age'
expTrain <- as.matrix(expTrain)
if(length(which(apply(expTrain, 1, sd)==0))!=0){
  expTrain <- expTrain[-which(apply(expTrain, 1, sd)==0), ]
}
expTrain <- t(scale(t(expTrain)))
expTrain[expTrain < (-3)] = -3
expTrain[expTrain > 3] = 3

load("E:/work/250324_sleep/6_cc/train/result/consensus_3_cluster.rda")
label <- consensusCluster
checkpoint<-read.table("data/Immune Checkpoint-1.txt",sep = ",", header = T)

genes <- intersect(checkpoint[,1], rownames(expTrain))
matrix1 <- expTrain[genes, ]
Immune_checkpoint_NES <- matrix1

checkpoint[, 1] <- gsub('-', '_', checkpoint[, 1])
rownames(Immune_checkpoint_NES) <- gsub('-', '_', rownames(Immune_checkpoint_NES))

# C1 <- as.matrix(table(Immune_checkpoint_NES[1,]))
# C2<-names(C1[which(C1[,1]>1),])
# C3<-as.character(Immune_checkpoint_NES[1,])
# C4<-C3%in%C2
# dat<-Immune_checkpoint_NES[,-which(C4==TRUE)]
# Immune_checkpoint_NES<-dat

c1<-rownames(label)[which(label[,1]==1)]
c2<-rownames(label)[which(label[,1]==2)]
c3<-rownames(label)[which(label[,1]==3)]

NES_c1<-Immune_checkpoint_NES[,c1]
NES_c2<-Immune_checkpoint_NES[,c2]
NES_c3<-Immune_checkpoint_NES[,c3]

nes_group <- t(Immune_checkpoint_NES) %>% as.data.frame()
nes_group$group <- label[rownames(nes_group), 1]
nes_group$group <- factor(nes_group$group, levels = c(1, 2, 3))

Sigmark<-function(plot1){
  plot1[which(plot1[,1]>=0.05|plot1[,1]==1),2]="ns"
  plot1[which(0.01<=plot1[,1]&plot1[,1]<0.05),2]="*"
  plot1[which(0.001<=plot1[,1]&plot1[,1]<0.01),2]="**"
  plot1[which(plot1[,1]<0.001),2]="***"
  return(plot1[,2])
}

pr_kruskal<-data.frame()
for(i in 1:nrow(Immune_checkpoint_NES)){
  pr_kruskal[i,1]<-kruskal.test(as.formula(paste(colnames(nes_group)[i], "~ group")), data = nes_group)$p.value
  pr_kruskal[i,2]<-mean(NES_c1[i,])
  pr_kruskal[i,3]<-mean(NES_c2[i,])
  pr_kruskal[i,4]<-mean(NES_c3[i,])
  if (pr_kruskal[i,2]>=pr_kruskal[i,3] & pr_kruskal[i,2]>=pr_kruskal[i,4]){
    pr_kruskal[i,5]<-"High1"
  }else if (pr_kruskal[i,3]>=pr_kruskal[i,2] & pr_kruskal[i,3]>=pr_kruskal[i,4]){
    pr_kruskal[i,5]<-"High2"
  }else{
    pr_kruskal[i,5]<-"High3"
  }
}
pr_kruskal[,6]<-Sigmark(pr_kruskal)
row.names(pr_kruskal)<-row.names(Immune_checkpoint_NES)
colnames(pr_kruskal)<-c("P-value","Cluster 1","Cluster 2","Cluster 3","label","Signifi")

pr_kruskal<-pr_kruskal[order(pr_kruskal$label),]

pr_kruskal<-data.frame(pr_kruskal)
pr_kruskal1<-subset(pr_kruskal,P.value<=1)
pathway1high_name<-subset(rownames(pr_kruskal1),pr_kruskal1[,5] == "High1")
pathway2high_name<-subset(rownames(pr_kruskal1),pr_kruskal1[,5] == "High2")
pathway3high_name<-subset(rownames(pr_kruskal1),pr_kruskal1[,5] == "High3")

dat_cluster<-cbind(NES_c1, NES_c2, NES_c3)
dat_cluster_pathway<-dat_cluster[c(pathway1high_name, pathway2high_name, pathway3high_name), ]

phe<-phenoTrain
phe_dat<-phe[colnames(dat_cluster),c("Age","SSP.PAM50","OS_event")]
phe_dat[which(phe_dat[,3]==0),4]="Alive"
phe_dat[which(phe_dat[,3]==1),4]="Dead"
phe_dat[,3]<-phe_dat[,4]
phe_dat<-na.omit(phe_dat)
A1<-median(phe_dat[,1])
B1<-which(phe_dat[,1]<A1)
B2<-which(phe_dat[,1]>=A1)
phe_dat[B1,1]<-"Young"
phe_dat[B2,1]<-"Old"

phe_dat$subtype<-NA
phe_dat[intersect(rownames(phe_dat),c1),"subtype"]<-"Cluster 1"
phe_dat[intersect(rownames(phe_dat),c2),"subtype"]<-"Cluster 2"
phe_dat[intersect(rownames(phe_dat),c3),"subtype"]<-"Cluster 3"

dat_cluster_pathway<-dat_cluster_pathway[,rownames(phe_dat)]


phe_dat1 <- checkpoint[match(rownames(dat_cluster_pathway), checkpoint[, 1]), 2:ncol(checkpoint)]
rownames(phe_dat1) <- rownames(dat_cluster_pathway)


library(RColorBrewer)
library(circlize)
col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#00AFFF", "white", "#FC0E00")
)

# my_col1<-c("#8DD3C7","#FFFFB3", '#FB8072')
# names(my_col1)<-names(table(phe_dat$curated_subtype_display))
# my_col2<-brewer.pal(n = 7, name = "Set3")
# names(my_col2) <- names(table(phe_dat1[, 1]))

col_an<-columnAnnotation(Subtype = factor(phe_dat$subtype),
                         Age = factor(phe_dat$Age),
                         Status = factor(phe_dat$OS_event),
                         PAM50 = factor(phe_dat$SSP.PAM50),
                         col = list(Subtype = c("Cluster 1" = "#f1707d", "Cluster 2" = "#b8f1ed", "Cluster 3" = "#e3a04f"),
                                    Age = c("Old" = "#D1EDE8","Young" = "sienna1"),
                                    Status = c("Dead" = "#0099CC", "Alive" = "#66CCCC"),
                                    PAM50 =  c("Basal"="#E67E22","Her2"="#1ABC9C", "LumA"="#9B59B6", "LumB" = "#F1C40F", "Normal" = "#F08080")),
                         annotation_legend_param = list(
                           title_gp = gpar(fontsize = 13,fontfamily = "serif",fontface = "bold"),
                           labels_gp = gpar(fontsize = 12,fontfamily = "serif"),
                           grid_height = unit(0.6, "cm"), grid_width = unit(0.6, "cm")),
                         border = F,
                         annotation_name_side = "right",
                         annotation_name_gp = gpar(fontsize = 13,fontfamily = "serif",fontface = "bold")
)


ha11 <- rowAnnotation(Pvalue=row_anno_text(as.matrix(pr_kruskal1[rownames(dat_cluster_pathway),6]), rot =0,location=unit(0, "mm")))
leftAnn <- rowAnnotation(SC = factor(phe_dat1$SC), 
                         ICP = factor(phe_dat1$ICP), 
                         col = list(ICP = c('Inhibitory'='#ffa500', 'Stimulatory'='#2e9fdf', 'None'='#fb8072'), 
                                    SC = c('Antigen presentation'='#8dd3c7', 
                                           'CA'='#ffffb3',
                                           'Co-inhibitor'='#bebada',
                                           'CS'='#fb8072',
                                           'Ligand'='#80b1d3',
                                           'Other'='#fdb462',
                                           'Receptor'='#b3de69')),
                         annotation_legend_param = list(
                           title_gp = gpar(fontsize = 13,fontfamily = "serif",fontface = "bold"),
                           labels_gp = gpar(fontsize = 12,fontfamily = "serif"),
                           grid_height = unit(0.6, "cm"), grid_width = unit(0.6, "cm")),
                         border = F,
                         annotation_name_side = "bottom",
                         annotation_name_gp = gpar(fontsize = 13,fontfamily = "serif",fontface = "bold")
)

A1=length(which(pr_kruskal$label=="High1"))
A2=length(which(pr_kruskal$label=="High2"))
A3=length(which(pr_kruskal$label=="High3"))
ha_cn1=Heatmap(dat_cluster_pathway,row_names_side="left",cluster_rows = F,cluster_columns =F,
               row_split = c(rep("High1",A1),rep("High2",A2),rep("High3",A3)),
               top_annotation=col_an,
               left_annotation = leftAnn, 
               use_raster = F,
               heatmap_width = unit(16, 'in'), 
               heatmap_height = unit(8, 'in'), 
               show_column_names=F,show_row_names =T,col=col_fun,
               #row_split = rep(c(1,2),c(length(pathway1high_name),length(pathway2high_name))),
               row_title="Immune checkpoint genes", # column_title="NSCLC train set",
               row_title_gp=gpar(fontsize=15,fontface = "bold",fontfamily="serif"),
               row_names_gp = gpar(fontsize=8,fontface = "bold",fontfamily="serif"),
               column_title_gp=gpar(fontsize=15,fontface = "bold",fontfamily="serif"),
               heatmap_legend_param=list(title="NES",
                                         title_gp = gpar(fontsize = 13,fontface = "bold",fontfamily="serif"),
                                         labels_gp = gpar(fontsize = 12,fontface = "bold",fontfamily="serif"),
                                         legend_height = unit(6, "cm"),
                                         grid_width = unit(0.6, "cm"))
)
ha_cn1A<-ha_cn1+ha11
save(ha_cn1A, file = 'result/immune_checkpoint_genes_heatmap_train.rda')

pdf("result/immune_checkpoint_genes_heatmap_train.pdf",width=20,height=15)
draw(ha_cn1A, annotation_legend_side = "bottom")
dev.off()



###############################################################
library(ggplotify)
library(cowplot)
library(ComplexHeatmap)
library(ggplot2)
library(grid)
ICP_heatmap<-grid.grabExpr(draw(ha_cn1A,annotation_legend_side = "bottom"))
save(ICP_heatmap, file = "result/immune_checkpoint_genes_heatmap1_train.rda")

B<-plot_grid(ICP_heatmap)
B
# ICP_heatmap_1<-as.ggplot(~draw(ha_cn1A,annotation_legend_side = "bottom"))
# save(ICP_heatmap_1,file="result/ICP/immune-checkpoint-genes-heatmap1.rda")
ggsave("result/immune_checkpoint_genes_heatmap1_train.pdf",width=20,height=15.0)

#############################################################
