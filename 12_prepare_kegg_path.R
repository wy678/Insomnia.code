library(clusterProfiler)
library(org.Hs.eg.db)

hsa_kegg <- clusterProfiler::download_KEGG("hsa")

PATH2ID <- hsa_kegg$KEGGPATHID2EXTID
PATH2NAME <- hsa_kegg$KEGGPATHID2NAME
PATH_ID_NAME <- merge(PATH2ID, PATH2NAME, by="from")
colnames(PATH_ID_NAME) <- c("KEGGID", "ENTREZID", "DESCRPTION")

eg <- bitr(unique(hsa_kegg[['KEGGPATHID2EXTID']][, 2]),
           fromType = 'ENTREZID',
           toType = c('ENTREZID','SYMBOL'),
           OrgDb='org.Hs.eg.db',
)
PATH_ID_NAME$ENTREZID <- eg[match(PATH_ID_NAME$ENTREZID, eg$ENTREZID), 2]; colnames(PATH_ID_NAME)[2] <- 'SYMBOL'
save(PATH_ID_NAME, file = 'E:/work/250324_sleep/10_enrichment/enrichment/kegg/data/path_id_name.rda')
