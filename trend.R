library(ClusterGVis)
library(clusterProfiler)
library(org.Hs.eg.db)


Cluster <- 6
args <- commandArgs(T)

exps <- read.csv(args[1], header = T, row.names = 1, check.names = FALSE)

ck <- clusterData(exp = exps, cluster.method = "mfuzz", cluster.num = Cluster)
saveRDS(ck, file = '../s3.mfz.rds')

markGenes = rownames(exps)[sample(1:nrow(exps), 20, replace = F)]

enrich <- enrichCluster(object = ck, OrgDb = org.Hs.eg.db, type = "BP", pvalueCutoff = 0.05, topn = 5, seed = 1000000)


pdf(args[2], height = 6, width = 12, onefile = F)
visCluster(object = ck, plot.type = "both", column_names_rot = 45, markGenes = markGenes, show_row_dend = F, annoTerm.data = enrich, markGenes.side = "left", line.side = "left", cluster.order = c(1:Cluster), go.col = rep(jjAnno::useMyCol("stallion", n = Cluster), each = 5), add.bar = T, line.size = 0.5, textbox.size = 16, genes.gp = c('italic',16,NA), go.size = 16)
dev.off()
