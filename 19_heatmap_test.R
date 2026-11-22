
#######################################
rm(list=ls())
library(GEOquery)
library(ComplexHeatmap)
library(ggplot2)
library(survminer)
library(tidyverse)
setwd("E:/work/250324_sleep/12_heatmap/hallmark/")
load("E:/work/250324_sleep/1_data_prepare/data/test.rda")
colnames(phenoTest)[44] <- 'Age'
load("result/hallmark_NES_test.rda")
load("E:/work/250324_sleep/6_cc/test/result/consensus_3_cluster.rda")

label <- consensusCluster

# C1<-as.matrix(table(hallmark_NES[1,]))
# C2<-names(C1[which(C1[,1]>1),])
# C3<-as.character(hallmark_NES[1,])
# C4<-C3%in%C2
# dat<-hallmark_NES[,-which(C4==TRUE)]
# hallmark_NES<-dat

c1<-rownames(label)[which(label[,1]==1)]
c2<-rownames(label)[which(label[,1]==2)]
c3<-rownames(label)[which(label[,1]==3)]

NES_c1<-hallmark_NES[, c1]
NES_c2<-hallmark_NES[, c2]
NES_c3<-hallmark_NES[, c3]

nes_group <- t(hallmark_NES) %>% as.data.frame()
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
for(i in 1:50){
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
row.names(pr_kruskal)<-row.names(hallmark_NES)
colnames(pr_kruskal)<-c("P-value","Cluster 1","Cluster 2","Cluster 3","label","Signifi")

pr_kruskal<-pr_kruskal[order(pr_kruskal$label),]

pr_kruskal<-data.frame(pr_kruskal)
pr_kruskal1<-subset(pr_kruskal,P.value<=1)
pathway1high<-subset(rownames(pr_kruskal1),pr_kruskal1[,5] == "High1")
pathway2high<-subset(rownames(pr_kruskal1),pr_kruskal1[,5] == "High2")
pathway3high<-subset(rownames(pr_kruskal1),pr_kruskal1[,5] == "High3")

dat_cluster<-cbind(NES_c1, NES_c2, NES_c3)
dat_cluster_pathway<-rbind(dat_cluster[pathway1high,],dat_cluster[pathway2high,],dat_cluster[pathway3high,])

phe<-phenoTest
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


library(RColorBrewer)
library(circlize)
col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#00AFFF", "white", "#FC0E00")
)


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



library(Hmisc)
signature<-read.table("data/hallmark-signature.txt",fill = T,sep = "\t")
rownames(signature)<-signature[,2]
signature<-signature[order(rownames(signature)),]
a<-rownames(dat_cluster)[order(rownames(dat_cluster))]
b<-which(!(rownames(signature) %in% a))
rownames(signature)[b]<-a[b]
signature<-signature[rownames(dat_cluster_pathway),]
signature[,3]<-capitalize(signature[,3])

mycol<-brewer.pal(length(unique(signature[,3])),"Set3") 
names(mycol)<-sort(unique(signature[,3]))

row_an<-rowAnnotation(Category = signature[,3],
                      col = list(Category = mycol),
                      annotation_legend_param = list(
                        title_gp = gpar(fontsize = 16,fontfamily = "serif",fontface = "bold"),
                        labels_gp = gpar(fontsize = 15,fontfamily = "serif"),
                        grid_height = unit(0.7, "cm"), grid_width = unit(0.7, "cm")),
                      annotation_name_side = "bottom",
                      annotation_name_gp = gpar(fontsize = 13,fontfamily = "serif",fontface = "bold")
)




ha11=rowAnnotation(Pvalue=row_anno_text(as.matrix(pr_kruskal1[rownames(dat_cluster_pathway),6]), rot =0,location=unit(0, "mm")))

A1=length(which(pr_kruskal$label=="High1"))
A2=length(which(pr_kruskal$label=="High2"))
A3=length(which(pr_kruskal$label=="High3"))
ha_cn1=Heatmap(dat_cluster_pathway,row_names_side="left",cluster_rows = F,cluster_columns =F,
               row_split = c(rep("High1",A1),rep("High2",A2),rep("High3",A3)),
               top_annotation=col_an,
               left_annotation = row_an,
               use_raster = F,
               heatmap_width = unit(13, "in"),
               heatmap_height = unit(8, "in"),
               show_column_names=F,show_row_names =T,col=col_fun,
               #row_split = rep(c(1,2),c(length(pathway1high_name),length(pathway2high_name))),
               row_title='Hallmark Category',
               row_title_gp=gpar(fontsize=15,fontface = "bold",fontfamily="serif"),
               row_names_gp = gpar(fontsize=9.5,fontface = "bold",fontfamily="serif"),
               column_title_gp=gpar(fontsize=15,fontface = "bold",fontfamily="serif"),
               heatmap_legend_param=list(title="NES",
                                         title_gp = gpar(fontsize = 11,fontface = "bold",fontfamily="serif"),
                                         labels_gp = gpar(fontsize =10,fontface = "bold",fontfamily="serif"),
                                         legend_height = unit(6, "cm"),
                                         grid_width = unit(0.6, "cm"))
)
ha_cn1A<-ha_cn1+ha11
draw(ha_cn1A,annotation_legend_side = "right")

pdf("result/heatmap_hallmark_test.pdf",width=18,height=11)
draw(ha_cn1A,annotation_legend_side = "bottom")
dev.off()

##################################