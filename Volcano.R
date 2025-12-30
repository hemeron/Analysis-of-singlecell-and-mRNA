library(ggplot2)


args <- commandArgs(T)

fileDiff <- args[1]
label <- args[2]

data <- read.table(fileDiff, row.names = 1, header = T, check.names = F)
label <- readLines(label)
data$label <- rep(NA, dim(data)[1])
data[label, 'label'] <- label

pdf(args[3])
ggplot(data, aes(log2FoldChange, -log10(pvalue))) +
	geom_point(aes(size = -log10(pvalue) * 4, color = -log10(pvalue), alpha = 0.7)) +
#	scale_color_gradientn(values = seq(0, 1, 0.2), colors = c('#39489F', '#39BBEC', '#F9ED36', '#F38466', '#B81F25')) +
	scale_color_gradientn(values = seq(0, 1, 0.5), colors = c('#416997', '#F9ED36', '#b5252e')) +
	scale_size_continuous(range = c(1,10)) +
	geom_vline(xintercept = c(-0.5, 0.5), linetype = 'dashed', color = '#999999') +
	geom_hline(yintercept = -log10(0.05), linetype = 'dashed', colot = '#999999') +
	theme_bw() +
	theme(panel.grid = element_blank(), legend.position = c(0.8, 0.95), legend.justification = c(0, 1), axis.text.y = element_text(vjust = 1, size = 15), axis.text.x = element_text(vjust = 1, size = 15), axis.title.y = element_text(vjust = 2, size = 18, face = "bold"), axis.title.x = element_text(vjust = 2, size = 18, face = "bold")) +
	guides(col = guide_colourbar(title = '-log10(pvalue)'), size = 'none') +
#	geom_text(aes(label = label, color = -log10(pvalue)), size = 12, vjust = 1.5, hjust = 1) +
	xlab('log2(Foldchange)')+
	ylab('-log10(pvalue)') +
	xlim(-4,5) +
	ylim(-0.1,8)
dev.off()
