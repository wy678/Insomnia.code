
######################################
rm(list= ls())
library(GSVA)
setwd("E:/work/250324_sleep/12_heatmap/immport/")
load("E:/work/250324_sleep/1_data_prepare/data/train.rda")
if(length(which(apply(expTrain, 1, sd)==0))!=0){
  expTrain <- expTrain[-which(apply(expTrain, 1, sd)==0), ]
}

immport<-read.csv("E:/work/250324_sleep/10_enrichment/enrichment/immport/data/Geneappend3.csv")
immport<-immport[,c(6,1)]  #通路名，通路中的基因

types<-list()
A1<-unique(immport$Category)
for (i in 1:length(A1)) {
  B1<-immport[which(immport[,1]==A1[i]),2]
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
immport_NES<-z$data

save(immport_NES,file = "result/immport_NES_train.rda")

###########################






######################################
rm(list= ls())
library(GSVA)
setwd("E:/work/250324_sleep/12_heatmap/immport/")
load("E:/work/250324_sleep/1_data_prepare/data/test.rda")
if(length(which(apply(expTest, 1, sd)==0))!=0){
  expTest <- expTest[-which(apply(expTest, 1, sd)==0), ]
}


immport<-read.csv("E:/work/250324_sleep/10_enrichment/enrichment/immport/data/Geneappend3.csv")
immport<-immport[,c(6,1)]  #通路名，通路中的基因

types<-list()
A1<-unique(immport$Category)
for (i in 1:length(A1)) {
  B1<-immport[which(immport[,1]==A1[i]),2]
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
immport_NES<-z$data

save(immport_NES,file = "result/immport_NES_test.rda")

###########################
