
#######################################
rm(list=ls())
library(Rcpp)
library(glue)
library(purrr)
library(GEOquery)
library(utils)
library(estimate)

setwd("E:/work/250324_sleep/15_estimate/train/")
load("E:/work/250324_sleep/1_data_prepare/data/train.rda") #pagerank结果

estimateScore=list()

mat <- expTrain
if(length(which(apply(mat, 1, sd)==0))!=0){
  mat <- mat[-which(apply(mat, 1, sd)==0), ] #mat的行为基因，可能存在标准差为0的列导致归一化结果中出现NA
}
mat<-t(scale(t(mat)))
write.table(mat, file = "data/data.txt", quote = F, sep = "\t")
#data<- system.file("extdata","data.txt",package="estimate")
filterCommonGenes(input.f="data/data.txt",  #输出gct格式的表达谱文件，不进行基因筛选，仍然有基因没有匹配上
                  output.f="data/Primary-PC.txt", #filterCommonGenes函数取自己表达矩阵和作者基因数据集的交集
                  id="GeneSymbol")
estimateScore(input.ds="data/Primary-PC.txt",  #计算肿瘤纯度得分
              output.ds="data/Primary-PC_estimate_score.txt", 
              platform="affymetrix")

scores=read.table("data/Primary-PC_estimate_score.txt",skip=2,header=T,check.names = F)
colnames(scores)[3:ncol(scores)]=colnames(mat)
rownames(scores)=scores[,1]
scores=t(scores[,3:ncol(scores)])
{
  if(("GZMA" %in% rownames(mat))&&("PRF1" %in% rownames(mat)))
  {
    data<-mat
    CYTA<-(as.numeric(data["GZMA",]+data["PRF1",]))/2
    CYT1<-as.matrix(t(CYTA))
    colnames(CYT1)=colnames(mat)
    rownames(CYT1)=c("CYT")
    dat<-t(CYT1)#a
    
    A=dat
    B=scores
    a=cbind(rownames(A),A)
    b=cbind(rownames(B),B)
    colnames(a)[1]="name"
    colnames(b)[1]="name"
    #b[,1]=sub("\\."," ",b[,1])
    #b[,1]=sub("\\.","/",b[,1])
    chaji=setdiff(b[,1],a[,1])
    chaji=as.vector(chaji)
    nn=rep("NA",length(chaji))
    chajiend=cbind(chaji,nn)
    a_end=rbind(a,chajiend)
    endend=merge(a_end,b,by="name")
    score=endend
    rownames(score)=score[,1]
    score_end=score[,-1]
    
  }
  else 
  {
    CYT=rep("NA",dim(scores)[1])
    score_end=cbind(CYT,scores)
  }
} 
estimateScore=list(score_end)
names(estimateScore)<-"String"
save(estimateScore, file = "data/estimateScore.rda")  
##########################################


