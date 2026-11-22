
######################################
rm(list= ls())
library(GSVA)
library(clusterProfiler)
setwd("E:/work/250324_sleep/12_heatmap/hallmark/")
load("E:/work/250324_sleep/1_data_prepare/data/train.rda")
if(length(which(apply(expTrain, 1, sd)==0))!=0){
  expTrain <- expTrain[-which(apply(expTrain, 1, sd)==0), ]
}

hallmark<-read.gmt("data/h.all.v7.5.1.symbols.gmt") #两列，第一列term，第二列gene
hallmark$term <- as.character(hallmark$term)

types<-list()
A1<-unique(hallmark$term)
for (i in 1:length(A1)) {
  B1<-hallmark[which(hallmark[,1]==A1[i]),2]
  types[i]<-list(B1)
  names(types)[i]<-A1[i]
}

#############################################
distCor <- function(x) as.dist(1-cor(x))
zClust <- function(x, scale="row", zlim=c(-3,3), method="average") {
  if (scale=="row") z <- t(scale(t(x))) else z<-x
  if (scale=="col") z <- scale(x)
  z <- pmin(pmax(z, zlim[1]), zlim[2])
  hcl_row <- hclust(distCor(t(z)), method=method)
  hcl_col <- hclust(distCor(z), method=method)
  return(list(data=z, Rowv=as.dendrogram(hcl_row), Colv=as.dendrogram(hcl_col)))
}
###############################################

matrix1<-t(scale(t(expTrain)))
gsva_es<-gsva(matrix1,types,method="ssgsea",abs.ranking=F)
if(length(which(apply(gsva_es,1,sd) == 0))!=0){
  gsva_es<-gsva_es[-which(apply(gsva_es,1,sd) == 0),]
}
z<- zClust(gsva_es)
hallmark_NES<-z$data

save(hallmark_NES,file = "result/hallmark_NES_train.rda")

###########################






######################################
rm(list= ls())
library(GSVA)
library(clusterProfiler)
setwd("E:/work/250324_sleep/12_heatmap/hallmark/")
load('E:/work/250324_sleep/1_data_prepare/data/test.rda')
if(length(which(apply(expTest, 1, sd)==0))!=0){
  expTest <- expTest[-which(apply(expTest, 1, sd)==0), ]
}

hallmark<-read.gmt("data/h.all.v7.5.1.symbols.gmt") #两列，第一列term，第二列gene
hallmark$term <- as.character(hallmark$term)

types<-list()
A1<-unique(hallmark$term)
for (i in 1:length(A1)) {
  B1<-hallmark[which(hallmark[,1]==A1[i]),2]
  types[i]<-list(B1)
  names(types)[i]<-A1[i]
}

#############################################
distCor <- function(x) as.dist(1-cor(x))
zClust <- function(x, scale="row", zlim=c(-3,3), method="average") {
  if (scale=="row") z <- t(scale(t(x))) else z<-x
  if (scale=="col") z <- scale(x)
  z <- pmin(pmax(z, zlim[1]), zlim[2])
  hcl_row <- hclust(distCor(t(z)), method=method)
  hcl_col <- hclust(distCor(z), method=method)
  return(list(data=z, Rowv=as.dendrogram(hcl_row), Colv=as.dendrogram(hcl_col)))
}
###############################################

matrix1<-t(scale(t(expTest)))
gsva_es<-gsva(matrix1,types,method="ssgsea",abs.ranking=F)
if(length(which(apply(gsva_es,1,sd) == 0))!=0){
  gsva_es<-gsva_es[-which(apply(gsva_es,1,sd) == 0),]
}
z<- zClust(gsva_es)
hallmark_NES<-z$data

save(hallmark_NES,file = "result/hallmark_NES_test.rda")

###########################

