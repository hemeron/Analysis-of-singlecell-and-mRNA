#####################################################
#Description: GSVA analysis
#       Date: 2022.04.07
#     Author: Hemeron.w.r
#     E-mail: earthwolf365@163.com
#####################################################



suppressMessages(library(optparse))
suppressMessages(library(GSVA))
suppressMessages(library(GSEABase))
suppressMessages(library(ggplot2))
suppressMessages(library(pheatmap))
suppressMessages(library(Biobase))
suppressMessages(library(genefilter))
suppressMessages(library(RColorBrewer))
suppressMessages(library(msigdbr))
suppressMessages(library(limma))
suppressMessages(library(ggthemes))
suppressMessages(library(ggprism))
suppressMessages(library(DOSE))
suppressMessages(library(org.Hs.eg.db))
suppressMessages(library(topGO))
suppressMessages(library(clusterProfiler))
suppressMessages(library(pathview))



option_list <- list(
                    make_option(c('-i', '--id'), type = 'character', help = 'ProjectID'),
                    make_option(c('-p', '--path'), type = 'character', help = 'Pathway of gene_bar or filter_matrix or multi rds'),
                    make_option(c('-o', '--outdir'), type = 'character', default = getwd(), help = paste0('Outdir, default is ', getwd())),
                    make_option(c('-c', '--cluster'), default = NULL, help = 'Original Cluster File if Path is null'),
                    make_option(c('-g', '--gene'), type = 'character', default = 'gene_name', help = 'GeneID is gene_name or ensemble. default is gene_name'),
                    make_option(c('-t', '--tsne'), default = NULL, help = 'Tsne or UMAP file for specialist pathway'),
		    make_option(c('-m', '--genome'), default = 'GRCh38', help = 'Genome [GRCh38, mm10]. default is GRCh38'),
		    make_option(c('-w', '--pathway'), default = NULL, help = 'Special pathway for tsne'),
		    make_option(c('-s', '--vs'), default = NULL, help = 'avsb or null, default is null'),
		    make_option(c('-e', '--enrich'), default = 'GSVA', help = 'GSVA or Hyper. default is GSVA')
)
opt <- parse_args(OptionParser(option_list = option_list))



print (opt$vs)
#####################Configure#################
ANNO <- '/cqproj2/Software/Pipelines/Cr/lib/Pathway/'
allcolour = c("#DC143C", "#0000FF", "#20B2AA", "#FFA500", "#9370DB", "#98FB98", "#F08080", "#1E90FF", "#7CFC00", "#FFFF00", "#808000", "#FF00FF", "#FA8072", "#7B68EE", "#9400D3", "#800080", "#A0522D", "#D2B48C", "#D2691E", "#87CEEB", "#40E0D0", "#5F9EA0", "#FF1493", "#FFE4B5", "#8A2BE2", "#228B22", "#E9967A", "#4682B4", "#32CD32", "#F0E68C", "#FFFFE0", "#EE82EE", "#FF6347", "#6A5ACD", "#9932CC", "#8B008B", "#8B4513", "#DEB887")
S16 <- c('1','2','3','4','5','6','7','8','9','A','B','C','D','E','F')



SQC <- list(c(192,192,192), c(32,178,170), c(75,0,130), c(255,165,0))   #left-bottom, left-top, right-top, right-bottom
SQC16 <- c('#C0C0C0', '#20B2AA', '#4B0082', '#FFA500')



##########################Function####################################
#pdf2png
pdf2png <- function(pdf, png) {
	png <- sub('.png', '', png)
	system(paste0('/usr/bin/pdftoppm -png ', pdf, ' ', png, ' -singlefile'))
}

##construct gene.names
gene_anno <- function() {
	if (opt$gene %in% c('GRCh38', 'mm10', 'Rattus_norvegicus')) {
		genomePath <- paste0(ANNO, opt$gene, '_genes.tsv')
		gene.names <<- read.table(file = genomePath, sep = '\t', header = F, stringsAsFactors = FALSE)
		gene.names$V2 <<- make.unique(gene.names$V2)
                colnames(gene.names) <<- c('Gene', 'Gene_name')
	} else if (opt$gene %in% c('gene_name')) {
		gene.names <<- 'No'
	} else {
		gene.names <<- read.table(file = opt$gene, sep = '\t', header = F, stringsAsFactors = FALSE)
		gene.names$V2 <<- make.unique(gene.names$V2)
	        colnames(gene.names) <<- c('Gene', 'Gene_name')
	}
	return (gene.names)
}


##construct rds
rds_prepare <- function() {
	if (endsWith(opt$path, 'rds')) {
		pbmc <- readRDS(opt$path)
		pbmc.data <- as.matrix(pbmc@assays$RNA@data)
	} else {
		if (endsWith(opt$path, '.csv')) {
			pbmc.data <- read.csv(opt$path, header = T, row.names = 1, sep = ',', check.names = F)
		} else {
			pbmc.data <- Read10X(data.dir = opt$path)
		}
		gene.names <- gene_anno()
		if (gene.names != 'No') {
			Row_name <- data.frame(row.names(pbmc.data))
			colnames(Row_name) <- c('Gene')
			Row_name <- left_join(Row_name, gene.names, by = 'Gene')
			rownames(pbmc.data) <- Row_name$Gene_name
		}
	}
	return (pbmc.data)
}


##gsva
gv <- function() {
	mat <- as.matrix(rds_prepare())
	if (opt$genome %in% c('GRCh38', 'mm10')) {
#		geneSets <- msigdbr(species = opt$genome)
		geneSets <- getGmt(paste0(ANNO, opt$genome, '.gmt'))
	} else if (opt$genome %in% c('all')) {
		geneSets <- getGmt(paste0(ANNO, 'all.gmt'))
	} else {
		geneSets <- getGmt(opt$genome)
	}
	res <- gsva(expr = mat, gset.idx.list = geneSets, kcdf = 'Poisson', min.sz = 1, max.sz = Inf, verbose = FALSE, parallel.sz = 3)
	write.csv(res, file = paste0(opt$outdir, '/', opt$id, '.gsva.csv'), quote = FALSE)
	return (res)
}


##diff
diff <- function(df) {
	group = read.csv(opt$cluster, header = T, row.names = 1)
	Ids <- intersect(colnames(df), row.names(group))
	df <- df[, Ids]
	group <- group[Idx, ]
	if (is.null(opt$vs)) {
		for (eachC in sort(unique(group$Cluster))) {
			Comp1 <- eachC
			Comp2 <- 'Control'
			groupD = group
			groupD[groupD$Cluster != Comp1, 'Cluster'] = Comp2
			results <- ivs(df, groupD, Comp1, Comp2)
			write.csv(results, file = paste0(opt$outdir, '/', Comp1, 'vs', Comp2, '.gsva.diff.csv'), quote = FALSE)
			pnbar(results, Comp1, Comp2, paste0(opt$outdir, '/', Comp1, 'vs', Comp2, '.gsva.diff.png'))
		}
	} else {
		Comp <- strsplit(opt$vs, 'vs')[[1]]
		Comp1 <- Comp[1]
		Comp2 <- Comp[2]
		results <- ivs(df, group, Comp1, Comp2)
		write.csv(results, file = paste0(opt$outdir, '/', Comp1, 'vs', Comp2, '.gsva.diff.csv'), quote = FALSE)
		pnbar(results, Comp1, Comp2, paste0(opt$outdir, '/', Comp1, 'vs', Comp2, '.gsva.diff.png'))
	}
}


##ivs
ivs <- function(X, G, G1, G2) {
	Gs <- factor(G$Cluster)
	design <- model.matrix(~0+Gs)
	colnames(design) = levels(factor(Gs))
	rownames(design) = colnames(X)
	compare <- makeContrasts(G1 - G2, levels = design)
	fit <- lmFit(X, design)
	fit1 <- contrasts.fit(fit, compare)
	fit2 <- eBayes(fit1)
	return (fit2)
}


##figure
pnbar <- function(X, G1, G2, Fig) {
	X <- topTable(X, coef = 1, number = 200)
	dat_plot <- data.frame(id = row.names(X), t = X$t)
	dat_plot$threshold = factor(ifelse(dat_plot$t > -2, ifelse(dat_plot_$t >= 2, 'Up', 'NoSignificant'), 'Down'), levels = c('Up', 'Down', 'NoSignificant'))
	dat_plot <- dat_plot %>% arrange(t)
	dat_plot$id <- factor(dat_plot$id, levels = dat_plot$id)
	p <- ggplot(data = dat_plot, aes(x = id, y = t, fill = threshold)) + geom_col() + coord_flip() + scale_fill_manual(values = c('Up' = '#36638a', 'NoSignificant' = '#cccccc', 'Down' = '#7bcd7b')) + geom_hline(yintercept = c(-2, 2), color = 'white', size = 0.5, ity = 'dashed') + xlab('') + ylab(paste0('T value of GSVAscore for ', G1, '_vs_', G2)) + guides(fill = F) + theme_prism(border = T) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
	low1 <- dat_plot %>% filter(t < -2) %>% nrow()
	low0 <- dat_plot %>% filter(t < 0) %>% nrow()
	high0 <- dat_plot %>% filter(t < 2) %>% nrow()
	high1 <- nrow(dat_plot)
	p <- p + geom_text(data = dat_plot[1:low1, ], aes(x = id, y = 0.1, label = id), hjust = 0, color = 'black') + geom_text(data = dat_plot[(low1 + 1):low0, ], aes(x = id, y = 0.1, label = id), hjust = 0, color = 'grey') + geom_text(data = dat_plot[(low0 + 1):high0, ], aes(x = id, y = -0.1, label = id), hjust = 1, color = 'grey') + geom_text(data = dat_plot[(high0 + 1): high1, ], aes(x = id, y = -0.1, label = id), hjust = 1, color = 'black')
	ggsave(Fig, p, width = 8, height = 8)
	dev.off()
}



##Hyper-enrich
#get organism
organ_parser <- function() {
	if (opt$genome == 'GRCh38') {
		suppressMessages(library(org.Hs.eg.db))
		return ('org.Hs.eg.db')
	} else if (opt$genome == 'mm10') {
		suppressMessages(library(org.Mm.eg.db))
		return ('org.Mm.eg.db')
	} else if (opt$genome == 'Rattus_norvegicus') {
		suppressMessages(library(org.Rn.eg.db))
		return ('org.Rn.eg.db')
	} else {
		q('Genome is not in list')
	}
}

#gets organism		#https://www.genome.jp/kegg/catalog/org_list.html
organs_parser <- function() {
	if (opt$genome == 'GRCh38') {
		return ('hsa')
	} else if (opt$genome == 'mm10') {
		return ('mmu')
	} else if (opt$genome == 'Rattus_norvegicus') {
		return ('rno')
	} else {
		q('Genome is not in list')
	}
}

#gene2entriz
gene2entriz <- function(G) {
	return (bitr(G, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = get(organ_parser()))$ENTREZID)
}

##go
go <- function(S, B) {
	goAll <- enrichGO(gene = S,	#sig-gene
                universe = B,	#back-gene
                OrgDb = get(organ_parser()), #no organism="human", changed OrgDb=org.Hs.eg.db #keytype = 'ENSEMBL',
                ont = "ALL", #choices: CC  BP  MF中的一种
                pAdjustMethod = "BH", #adjust- "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"
		pvalueCutoff = 1,
                qvalueCutoff = 1,
		readable = TRUE) #Gene ID convert to gene Symbol
	return (goAll)
}

##kegg
kegg <- function(S, B) {
	keggAll <- enrichKEGG(gene = S,
		universe = B,
		organism = organs_parser(),
		pvalueCutoff = 1,
		qvalueCutoff = 1)
	return (keggAll)
}

#enrich
hyper_parser <- function() {
	sigGene <- read.table(opt$gene, header = T, sep = '\t', check.names = F)
	sigEntriz <- gene2entriz(sigGene$Gene_name)
	bacGene <- read.table(opt$path, header = T, sep = ',', check.names = F)
	bacEntriz <- gene2entriz(bacGene$Gene_name)
	#GO
	goResult <- go(sigEntriz, bacEntriz)
	write.csv(summary(goResult), paste0(opt$outdir, '/', opt$id, '.go.csv'), row.names = FALSE, quote = FALSE)
	png(paste0(opt$outdir, '/', opt$id, '.go.bar.png'))
	print (barplot(goResult, split = 'ONTOLOGY', title = "EnrichmentGO") + facet_grid(ONTOLOGY~., scale = "free"))
	dev.off()
	png(paste0(opt$outdir, '/', opt$id, '.go.dot.png'))
	print (dotplot(goResult, title = "EnrichmentGO"))
	dev.off()
#	png(paste0(opt$outdir, '/', opt$id, '.go.tree.png'))
#	plotGOgraph(goResult)
#	dev.off()
	#KEGG
	keggResult <- kegg(sigEntriz, bacEntriz)
	keggResult <- setReadable(keggResult, OrgDb = organ_parser(), keyType = "ENTREZID")
	keggResults <- summary(keggResult)
	keggResults$Linkage <- paste0('https://www.kegg.jp/pathway/', keggResults$ID)
	write.csv(keggResults, paste0(opt$outdir, '/', opt$id, '.kegg.csv'), row.names = FALSE, quote = FALSE)
	png(paste0(opt$outdir, '/', opt$id, '.kegg.dot.png'))
	print (dotplot(keggResult, title = "EnrichmentKEGG"))
	dev.off()
	png(paste0(opt$outdir, '/', opt$id, '.kegg.bar.png'))
	print (barplot(keggResult, title = "EnrichmentKEGG"))
	dev.off()
}

#specialist pathway
pathways <- function() {
	bacGene <- read.table(opt$path, header = T, sep = '\t', check.names = F)
	TargetGene <- gene2entriz(bacGene$Gene_name)
	png(paste0(opt$outdir, '/', opt$id, '.', opt$pathway, '.png'))
	pathview(gene.data = TargetGene,
	pathway.id = opt$pathway,	#hsa04750
	species = organs_parser(),
	limit = list(gene = max(abs(TargetGene)), cpd = 1))
	dev.off()
}





######1. Enrich
if (! is.null(opt$pathway)) {
	pathways()	
	q()
}

print ('Enrich Start...')
if (opt$enrich == 'GSVA') {
	resultEnrich <- gv()
	print ('Diff Start...')
	diff(resultEnrich)
} else {
	resultEnrich <- hyper_parser()
}
