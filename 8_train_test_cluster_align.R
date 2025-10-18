##为了使test中与train具有一致生存状态的亚型具有相同的亚型编号，执行一下脚本修改
##类别号，具体为：2→1,、3→2、1→3.

rm(list = ls())
setwd('E:/work/250324_sleep/6_cc/test/')
load('result/consensus_3_cluster.rda')
temp <- consensusCluster
temp$sample <- rownames(temp)
table(temp$cluster)
temp$cluster <- ifelse(temp$cluster==2, 1, ifelse(temp$cluster==3, 2, 3))
table(temp$cluster)
consensusCluster <- data.frame(cluster = temp[, -2], row.names = rownames(temp))
length(which(temp$cluster==consensusCluster$cluster))
save(consensusCluster, file = 'result/consensus_3_cluster.rda')