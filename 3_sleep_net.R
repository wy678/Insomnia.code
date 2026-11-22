rm(list = ls())
setwd('E:/work/250324_sleep/2_delta_rank/')

load('E:/work/250324_sleep/1_data_prepare/insomnia/fmg.rda')

## insomnia共有956个基因
sleepGene <- fmg$`Gene name`

## 加载string网络，两个基因都属于失眠相关基因的边被纳入
load('E:/work/250324_sleep/1_data_prepare/data/string0.7.rda')
## 以下脚本证明string0.7为有向图
x1$edge1 <- paste(x1$protein1, x1$protein2, sep = "|")
x1$edge2 <- paste(x1$protein2, x1$protein1, sep = "|")
length(unique(x1$edge1)); length(unique(x1$edge2))
length(unique(c(x1$edge1, x1$edge2)))
table(table(c(x1$edge1)))
table(table(c(x1$edge1, x1$edge2))) #比上一步结果翻倍

## 先将x1转变成无向图
# x2 <- NULL
# for(i in 1:nrow(x1)){
#   print(i)
#   if(i == 1){
#     x2 = rbind(x2, x1[i, ])
#     next
#   }
#   if(!(x1[i, 4]%in%x2[, 4]) & !(x1[i, 5]%in%x2[, 4])){
#     x2 = rbind(x2, x1[i, ])
#   }
# }
x2 <- x1[which(x1$protein1 >= x1$protein2), ] #需要去重操作
edge <- unique(x2$edge1)
x2 <- x2[match(edge, x2$edge1), ]

id1 <- which(x2$protein1%in%sleepGene)
id2 <- which(x2$protein2%in%sleepGene)
sleepNet <- x2[intersect(id1, id2), ]
save(sleepNet, file = 'E:/work/250324_sleep/2_delta_rank/data/sleep_net.rda')
