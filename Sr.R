#/home/byn/anaconda3/envs/r4-base/bin/R
#####################################################
#Description: Seurat filters and Integrate
#       Date: 2021.12.09
#     Author: Hemeron.w.r
#     E-mail: earthwolf365@163.com
#####################################################


suppressMessages(library(Seurat))
suppressMessages(library(optparse))
suppressMessages(library(dplyr))
suppressMessages(library(ggplot2))
suppressMessages(library(reshape2))
suppressMessages(library(tidyverse))
suppressMessages(library(ConfigParser))
suppressMessages(library(reticulate))
suppressMessages(library(KernSmooth))
#suppressMessages(library(DoubletFinder))
#suppressMessages(library(DoubletDecon))
suppressMessages(library(fields))
suppressMessages(library(psych))
suppressMessages(library(pheatmap))
#suppressMessages(library(scater))
suppressMessages(library(stringr))
suppressMessages(library(tidyr))
suppressMessages(library(scales))
suppressMessages(library(cowplot))


option_list <- list(
		    make_option(c('-i', '--id'), type = 'character', help = 'ProjectID'),
		    make_option(c('-p', '--path'), type = 'character', help = 'Pathway of gene_bar or filter_matrix or multi rds'),
		    make_option(c('-o', '--outdir'), type = 'character', default = getwd(), help = paste0('Outdir, default is ', getwd())),
		    make_option(c('-g', '--genome'), type = 'character', default = 'GRCh38', help = 'Genome. GRCh38 or mm10 or Rattus_norvegicus or self'),
		    make_option(c('-r', '--resolution'), type = 'double', default = 0.6, help = 'resolution. default is 0.6'),
		    make_option(c('-c', '--min_cells'), type = 'integer', default = 3, help = 'The lowest cells numbers of one gene expressed. default is 3'),
		    make_option(c('-l', '--low_nGene'), type = 'integer', default = 200, help = 'The lowest genes numbers per cell. default is 200'),
		    make_option(c('-n', '--high_nGene'), type = 'integer', default = 30000, help = 'The highest genes numbers per cell. default is 30000'),
		    make_option(c('-N', '--Nfeatures'), type = 'integer', default = 2000, help = 'The numbers of VariableFeatures. default is 2000'),
		    make_option(c('-Y', '--y_high_dispersion_cutoff'), type = 'double', default = 1.0, help = 'Filter y-max value for VariableFeatures. default is 1.0'),
		    make_option(c('-y', '--y_low_dispersion_cutoff'), type = 'double', default = 0.1, help = 'Filter y-min value for VariableFeatures. default is 0.1'),
		    make_option(c('-X', '--x_high_dispersion_cutoff'), type = 'double', default = 5.0, help = 'Filter x-max value for VariableFeatures. default is 5.0'),
		    make_option(c('-x', '--x_low_dispersion_cutoff'), type = 'double', default = 0.125, help = 'Filter x-min value for VariableFeatures. default is 0.125'),
		    make_option(c('-m', '--high_percent.mito'), type = 'double', default = 30.0, help = 'The highest percent.mito per cell. default is 30.0'),
		    make_option(c('-b', '--high_percent.HB'), type = 'double', default = 5.0, help = 'The highest percent.HB per cell. default is 5.0'),
		    make_option(c('-a', '--pca'), type = 'integer', default = 20, help = 'PCA numbers. default is 20'),
		    make_option(c('-q', '--qc'), action = 'store_true', default = FALSE, help = 'QC analysis or not. default is FALSE'),
		    make_option(c('-d', '--doublet'), type = 'character', default = 'No', help = 'Doublet analysis [DoubletFinder, DoubletDecon] or not. default is No'),
		    make_option(c('-t', '--integrate'), default = NULL, help = 'Integrate or not [Seurat]. default is NULL'),
		    make_option(c('-C', '--cycle'), action = 'store_true', default = FALSE, help = 'Excluded Cycler gene or not. default is FALSE'),
		    make_option(c('-f', '--gene_positive'), default = NULL, help = 'filter the positive genelist'),
		    make_option(c('-D', '--gene_dispersion'), default = NULL, help = 'Cluster by gene_dispersion'),
		    make_option(c('-A', '--gene_anchors'), default = NULL, help = 'Anchors gene for Integrating'),
		    make_option(c('-s', '--sct'), default = 'SCT', help = 'SCTtransform Anchors for Integrating. default is SCT. Choice is [SCT, CCA, Auto]')
)

opt <- parse_args(OptionParser(option_list = option_list))


###configure
ANNO <- '/cqproj5/Pipelines/Cr/lib/Anno/'


###Local configure
CC = c("#DC143C", "#0000FF", "#20B2AA", "#FFA500", "#9370DB", "#98FB98", "#F08080", "#1E90FF", "#7CFC00", "#FFFF00", "#808000", "#FF00FF", "#FA8072", "#7B68EE", "#9400D3", "#800080", "#A0522D", "#D2B48C", "#D2691E", "#87CEEB", "#40E0D0", "#5F9EA0", "#FF1493", "#0000CD", "#008B8B", "#FFE4B5", "#8A2BE2", "#228B22", "#E9967A", "#4682B4", "#32CD32", "#F0E68C", "#FFFFE0", "#EE82EE", "#FF6347", "#6A5ACD", "#9932CC", "#8B008B", "#8B4513", "#DEB887")


###function
#mkdir
dirMK <- function(Dir) {
	if (!dir.exists(Dir)) {
		dir.create(Dir)
	}
}

#prepare dataset
rds_prepare <- function(infile, genome) {
	if (dir.exists(infile)) {
		if ('features.tsv.gz' %in% dir(infile)) {
			gene.names <<- read.table(file = paste0(infile, '/', 'features.tsv.gz'), sep = '\t', header = F, stringsAsFactors = FALSE)
		} else {
			gene.names <<- read.table(file = paste0(infile, '/', 'genes.tsv'), sep ='\t', header = F, stringsAsFactors = FALSE)
		}
		gene.names <<- gene.names[,1:2]
		gene.names$V2 <<- make.unique(gene.names$V2)
		colnames(gene.names) <<- c('Gene','Gene_name')
		pbmc.data <- Read10X(data.dir = infile)
		colnames(pbmc.data) <- paste(colnames(pbmc.data), '-', 1, sep = '')
	} else if (endsWith(infile, 'lib.csv')) {

	} else {
		if (genome %in% c('GRCh38', 'mm10', 'Rattus_norvegicus')) {
			genomePath <- paste0(ANNO, genome, '_genes.tsv')
		} else {
			genomePath <- genome
		}
		gene.names <<- read.table(file = genomePath, sep = '\t', header = F, stringsAsFactors = FALSE)
		gene.names$V2 <<- make.unique(gene.names$V2)
		colnames(gene.names) <<- c('Gene', 'Gene_name')
		if(grepl('(.*)\\.gz', infile)) {
			pbmc.data <- read.csv(gzfile(infile), header = T, row.names = 1, sep = '\t', check.names = F)
		} else {
			pbmc.data <- read.csv(infile, header = T, row.names = 1, sep = ',', check.names = F)
		}
		Row_name <- data.frame(row.names(pbmc.data))
		colnames(Row_name) <- c('Gene')
		Row_name <- left_join(Row_name, gene.names, by='Gene')
		rownames(pbmc.data) <- Row_name$Gene_name
	}
	pbmc <- CreateSeuratObject(counts = pbmc.data, min.cells = opt$min_cells, project = opt$id)
	rdata <- list(pbmc, nrow(pbmc.data), ncol(pbmc.data))
	return (rdata)
}

#99% genes
perc99 <- function(Data) {
	nGene_99 <- as.integer(quantile(Data@meta.data$nFeature_RNA, probs = 0.99))
	if (nGene_99 > 25000) {
		print('you need to set nGene manually, nGene_99>15000!')
	} else {
		for (j in seq(500, 25000, 500)) {
			nj <- j + 500
		    	if (nGene_99 < nj){
				nGene_99 <- nj
			    	break
			}
		}
	}
	if (as.numeric(opt$high_nGene) == 30000) {
		high_nGene <- nGene_99
	} else {
		high_nGene <- as.numeric(opt$high_nGene)
	}
	return (high_nGene)
}


#convert pdf2png
f2g <- function(mypdf, mypng) {
	mypng <- sub('.png', '', mypng)
	system(paste0('/usr/bin/pdftoppm -png ', mypdf, ' ', mypng, ' -singlefile'))
}


#print log information
prdate <- function(LOG) {
	print (date())
	print (paste0(LOG, ' start...'))
}


##Integrate
#Create Object
CreateObj <- function() {
	libs <- read.table(file = opt$path, header = F, sep = ',')
	colnames(libs) <- c('Sample', 'Path')
	ob.list <- list()
	numsample <<- 0
	Allsamples <<- c()
	for (eachS in libs$Sample) {
		numsample <<- numsample + 1
		Allsamples <<- c(Allsamples, eachS)
#		ob = paste('ob', eachS, sep = '_')
		ExprPath = libs[libs$Sample == eachS, 'Path']
		if (endsWith(ExprPath, '.csv')) {
			pbmc <- read.csv(ExprPath, header = T, row.names = 1, stringsAsFactors = FALSE, check.names = F)
		} else if (endsWith(ExprPath, '_matrix')) {
			pbmc <- Read10X(data.dir = ExprPath)
		} else {
			stop('Original File type is not correct!')
		}
		colnames(pbmc) <- str_replace_all(colnames(pbmc), '-1', paste0('-', numsample))
		ob <- CreateSeuratObject(counts = pbmc, project = eachS, min.cells = opt$min_cells)
		ob$stim <- eachS
		if (! is.null(opt$gene_positive)) {
			positive.genes_total <- readLines(gene_positive)
			positive.genes <- intersect(positive.genes_total, rownames(ob@assays$RNA@counts))
			ob[["percent.positive"]] <- PercentageFeatureSet(ob, features = positive.genes)
			ob <- subset(ob, subset = percent.positive == 0)
		}
		ob <- subset(ob, subset = nFeature_RNA > as.numeric(opt$low_nGene))
		ob <- NormalizeData(ob)
		ob <- FindVariableFeatures(ob, selection.method = "vst", nfeatures = opt$Nfeatures)
		ob.list[[eachS]] <- ob
	}
	return (ob.list)
}


#Anchors
AnchorParse <- function(object) {
	if (! is.null(opt$gene_anchors)) {
		return (readLines(opt$gene_anchors))
	} else {
		return (SelectIntegrationFeatures(object.list = object, nfeatures = as.numeric(opt$Nfeatures)))
	}
}

#Seurat
InteSeurat <- function() {
	prdate('Seurat Integrate')
	#1. Analydir
	dirMK(opt$outdir)
	for (eachDir in c('Anchors', 'Diff', 'Marker', 'CellsRatio')) {
		dirMK(paste0(opt$outdir, '/', eachDir))
	}
	#2. Gene Annotation
	gene.names <- read.table(file = paste0(ANNO, '/', opt$genome, '_genes.tsv'), sep = '\t', header = F, stringsAsFactors = FALSE)
	gene.names$V2 <- make.unique(gene.names$V2)
	colnames(gene.names) <- c('Gene', 'Gene_name')
	#3. Create Seurat object
	prdate('3')
	ob.list <- CreateObj()
	#3.1 Integrate
	prdate('3.1')
#	anchors <- data.frame(anchors)
#	colnames(anchors) <- c('Gene_name')
#	anchors <- left_join(anchors, gene.names, by = 'Gene_name')$Gene
#	anchors <- anchors[!sapply(anchors, is.na)]
	if (opt$sct == 'SCT') {
		combined <- lapply(X = ob.list, FUN = SCTransform)
		anchors <- AnchorParse(combined)
		combined <- PrepSCTIntegration(object.list = combined, anchor.features = anchors)
		combined <- FindIntegrationAnchors(object.list = combined, normalization.method = 'SCT', anchor.features = anchors, reference = 1, dims = 1:as.numeric(opt$pca))
		combined <- IntegrateData(anchorset = combined, normalization.method = 'SCT', dims = 1:as.numeric(opt$pca))
		if (! is.null(opt$gene_dispersion)) {
			high_varience_gene <- readLines(opt$gene_dispersion)
		} else {
			high_varience_gene <- VariableFeatures(combined)
		}
	} else {
		anchors <- AnchorParse(ob.list)
		if (opt$sct == 'CCA') {
			combined <- FindIntegrationAnchors(object.list = ob.list, dims = 1:as.numeric(opt$pca), reference = 1)
		} else {
			combined <- FindIntegrationAnchors(object.list = ob.list, anchor.features = anchors, reference = 1)
		}
		combined <- IntegrateData(anchorset = combined, dims = 1:as.numeric(opt$pca))
		if (! is.null(opt$gene_dispersion)) {
			high_varience_gene <- readLines(opt$gene_dispersion)
		} else {
			high_varience_gene <- VariableFeatures(combined)
		}
		combined <- ScaleData(combined, features = high_varience_gene, verbose = FALSE)
	}
	anchors <- data.frame(anchors)
	colnames(anchors) <- c('Gene_name')
	write.table(anchors, file = paste0(opt$outdir, '/Anchors/', opt$id, '_anchors_gene.csv'), quote = F, row.names = F)
	DefaultAssay(combined) <- 'integrated'
	combined <- RunPCA(combined, npcs = as.numeric(opt$pca), verbose = FALSE)
	#3.2 Cluster,Tsne and Umap
	prdate('3.2')
	gc()
	x <- rnorm(4000000000)
	combined <- FindNeighbors(combined, reduction = 'pca', dims = 1:as.numeric(opt$pca))
	combined <- FindClusters(combined, resolution = as.numeric(opt$resolution), algorithm = 2)
	combined <- RunTSNE(combined, reduction = "pca", dims = 1:as.numeric(opt$pca), check_duplicates = FALSE)
	combined <- RunUMAP(combined, reduction = "pca", dims = 1:as.numeric(opt$pca), umap.method = 'umap-learn', metric = 'correlation', check_duplicates = FALSE)
	#3.3 High_varience_gene
	prdate('3.3')
	high_varience_gene <- data.frame(high_varience_gene)
	colnames(high_varience_gene)[1] <- 'Gene_name'
#	high_varience_gene <- left_join(high_varience_gene, gene.names, by = 'Gene_name')
	write.table(high_varience_gene, file = paste0(opt$outdir, '/Anchors/', opt$id, '_high_varience_gene.csv'), sep = ',', quote = F, row.names = F)
	saveRDS(combined, file = paste0(opt$outdir, '/', opt$id, '_combined.rds'))
	#4. Cluster Figure
	prdate('4')
	#4.1 Cluster
	prdate('4.1')
	DataCluster <- data.frame(Idents(combined))
	colnames(DataCluster) <- c('Cluster')
	write.table(DataCluster, file = paste0(opt$outdir, '/Anchors/', opt$id, '_cluster.csv'), row.names = T, col.names = T, quote = F, sep = ',')
	##4.1.1 Samples cluster percent
	prdate('4.1.1')
	sample_clus <- data.frame(Idents(combined))
	sample_clus <- cbind(rownames(sample_clus), sample_clus)
	saveRDS(combined, file = paste0(opt$outdir, '/', opt$id, '_combined.rds'))
	colnames(sample_clus) <- c('Barcode', 'Cluster')
	num <- numsample + 1
	b <- mutate(sample_clus, Sample = as.numeric(str_split(sample_clus$Barcode, '-', simplify = TRUE)[,2]))
	c <- b %>% 
		group_by(Cluster) %>% 
		dplyr::count(Sample) %>% 
		spread(key = Sample, value = n)
	print (head(c))
	colnames(c)[2:num] <- Allsamples
	bf <- c[,-1]
	rowsum <- rowSums(bf, na.rm = T)
	bf_r <- bf/rowsum
	bf_r <- cbind(as.numeric(rownames(bf_r)) - 1, bf_r)
	colnames(bf_r)[1] <- 'Cluster'
	colnames(bf_r)[2:num] <- Allsamples
	write.table(c, file = paste0(opt$outdir, '/CellsRatio/', opt$id, '_cluster_count.csv'), sep = ',', row.names = F, quote = F)
	write.table(bf_r, file = paste0(opt$outdir, '/CellsRatio/', opt$id, '_cluster_percent.csv'), sep = ',', row.names = F, quote = F)
	colour <- if (numsample > 40) hue_pal()(numsample) else CC[1:numsample]
	td <- gather(bf_r, key = 'Cluster Name', value = 'Cells Ratio', -Cluster)
	td[,1] <- factor(td[,1], levels = sort(as.numeric(bf_r$Cluster)))
	td[,2] <- factor(td[,2], levels = Allsamples)
	pdf(paste0(opt$outdir, '/CellsRatio/', opt$id, '_cluster_percent.pdf'))
	print (ggplot(td, aes(x = td[,1], y = td[,3], fill = td[,2])) + geom_bar(position = 'stack', stat = 'identity') + labs(x = 'Cluster', y = 'Cells Ratio') + theme(panel.background = element_rect(fill = 'transparent', color = 'black'), legend.key = element_rect(fill ='transparent', color = 'transparent'), axis.text = element_text(color = 'black')) + scale_y_continuous(expand = c(0.001, 0.001)) + scale_fill_manual(values = colour) + guides(fill = guide_legend(keywidth = 1, keyheight = 1, ncol = 1, title = 'Sample')))
	dev.off()
	f2g(paste0(opt$outdir, '/CellsRatio/', opt$id, '_cluster_percent.pdf'), paste0(opt$outdir, '/CellsRatio/', opt$id, '_cluster_percent.png'))
	#4.1.2 Cluster Sample percent
	prdate('4.1.2')
	bf_c <- t(t(bf)/rowSums(t(bf), na.rm = T))
	row.names(bf_c) <- c(1:dim(bf_c)[1])
	bf_c <- as.data.frame(cbind((as.numeric(rownames(bf_c)) - 1), bf_c))
	colnames(bf_c)[1] <- "Cluster"
	write.table(bf_c, file = paste0(opt$outdir, '/CellsRatio/', opt$id, '_sample_percent.csv'), sep = ',', row.names = F, quote = F)
	cluster_number <- length(row.names(bf_c))
	colour <- if(cluster_number > 40) hue_pal()(cluster_number) else CC[1:cluster_number]
	td_c <- gather(bf_c, key = 'Sample Name', value = 'Cells Ratio', -Cluster)
	td_c[,1] <- factor(td_c[,1], levels = sort(as.numeric(bf_c$Cluster)))
	td_c[,2] <- factor(td_c[,2], levels = Allsamples)
	pdf(paste0(opt$outdir, '/CellsRatio/', opt$id, '_sample_percent.pdf'))
	print (ggplot(td_c, aes(x = td_c[,2], y = td_c[,3], fill = td_c[,1])) + geom_bar(position = 'stack', stat = 'identity') + labs(x = 'Sample', y = 'Cells Ratio') + theme(panel.background = element_rect(fill = 'transparent', color = 'black'), legend.key = element_rect(fill = 'transparent', color = 'transparent'), axis.text = element_text(color = 'black')) + scale_y_continuous(expand = c(0.001, 0.001)) + scale_fill_manual(values = colour) + guides(fill = guide_legend(keywidth = 1, keyheight = 1, ncol = 1, title = 'Cluster')))
	dev.off()
	f2g(paste0(opt$outdir, '/CellsRatio/', opt$id, '_sample_percent.pdf'), paste0(opt$outdir, '/CellsRatio/', opt$id, '_sample_percent.png'))
	#4.2 Tsne
	prdate('4.2')
	tsne.data <- combined@reductions$tsne@cell.embeddings
	tsne.data <- cbind(rownames(tsne.data), tsne.data)
	colnames(tsne.data)[1] <- 'Barcode'
	write.table(tsne.data, file = paste0(opt$outdir, '/Anchors/', opt$id, '_tSNE.csv'), row.names = F, col.names = T, sep = ',', quote = F)
	pdf(paste0(opt$outdir, '/Anchors/', opt$id, '_sample_tSNE.pdf'))
	print (DimPlot(combined, reduction = 'tsne', group.by = 'stim'))
	dev.off()
	f2g(paste0(opt$outdir, '/Anchors/', opt$id, '_sample_tSNE.pdf'), paste0(opt$outdir, '/Anchors/', opt$id, '_sample_tSNE.png'))
	pdf(paste0(opt$outdir, '/Anchors/', opt$id, '_cluster_tSNE.pdf'))
	print (DimPlot(combined, reduction = "tsne", label = TRUE))
	dev.off()
	f2g(paste0(opt$outdir, '/Anchors/', opt$id, '_cluster_tSNE.pdf'), paste0(opt$outdir, '/Anchors/', opt$id, '_cluster_tSNE.png'))
	#4.3 Umap
	prdate('4.3')
	umap.data <- combined@reductions$umap@cell.embeddings
	umap.data <- cbind(rownames(umap.data), umap.data)
	colnames(umap.data)[1] <- 'Barcode'
	write.table(umap.data, file = paste0(opt$outdir, '/Anchors/', opt$id, '_UMAP.csv'), row.names = F, col.names = T, sep = ',', quote = F)
	pdf(paste0(opt$outdir, '/Anchors/', opt$id, '_sample_UMAP.pdf'))
	print (DimPlot(combined, reduction = 'umap', group.by = 'stim'))
	dev.off()
	f2g(paste0(opt$outdir, '/Anchors/', opt$id, '_sample_UMAP.pdf'), paste0(opt$outdir, '/Anchors/', opt$id, '_sample_UMAP.png'))
	pdf(paste0(opt$outdir, '/Anchors/', opt$id, '_cluster_UMAP.pdf'))
	print (DimPlot(combined, reduction = 'umap', label = TRUE))
	dev.off()
	f2g(paste0(opt$outdir, '/Anchors/', opt$id, '_cluster_UMAP.pdf'), paste0(opt$outdir, '/Anchors/', opt$id, '_cluster_UMAP.png'))
	#4.4 Marker
	prdate('4.4')
	DefaultAssay(combined) <- 'RNA'
	combined@misc$markers <- FindAllMarkers(object = combined, only.pos = F, min.pct = 0.25)
	combined.markers <- combined@misc$markers
	colnames(combined.markers)[7] <- 'Gene_name'
	combined.markers <- left_join(combined.markers, gene.names, by = 'Gene_name')
	combined.markers <- combined.markers[,c(8,7,6,2,1,5,3,4)]
	write.table(combined.markers,file = paste0(opt$outdir, '/Diff/', 'Cluster_diff.csv'), quote = F, row.names = F, col.names = T, sep = ',')
	cluster <- unique(combined.markers$cluster)
	for (i in cluster) {
		data <- filter(combined.markers, cluster == i)
		write.table(data, paste0(opt$outdir, '/Diff/', 'Cluster_', i, '_diff.csv'), quote = F, row.names = F, col.names = T, sep = ',')
		dataSig <- filter(combined.markers, cluster == i, p_val_adj < 0.05, avg_log2FC > 0)
		write.table(dataSig, paste0(opt$outdir, '/Diff/', 'Cluster_', i, '_diff_significant.csv'), quote = F, row.names = F, col.names = T, sep = '\t')
	}
	#4.4.1 Vio and Tsne Figure
	prdate('4.4.1')
	top_markers <- combined.markers %>% group_by(cluster) %>% top_n(4, avg_log2FC)
	colnames(top_markers)[2] <- 'gene'
	clus <- unique(top_markers$cluster)
	allVioGene <- c()
	for (each in clus) {
		top_clus <- top_markers[top_markers$cluster == each,]
		genes <- top_clus$gene
		genes = genes[!stringr::str_starts(genes, '-')]
		allVioGene <- c(allVioGene, genes[1:2])
		pdf(paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_violin.pdf'), height = 5, width = 6)
		print (VlnPlot(combined, genes, ncol = 2, pt.size = 0) + xlab('Cluster') + ylab('log(UMI)'))
		dev.off()
#		ggsave(paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_violin.pdf'), p, height = 5, width = 6)
		f2g(paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_violin.pdf'), paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_violin.png'))
	        pdf(paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_tsne.pdf'), height = 6, width = 7)
		print (FeaturePlot(object = combined, genes, cols = c('grey', 'blue'), reduction = 'tsne'))
		dev.off()
		f2g(paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_tsne.pdf'), paste0(opt$outdir, '/Marker/', opt$id, '_Cluster_', each, '_tsne.png'))
	}
	pdf(paste0(opt$outdir, '/Marker/', opt$id, '_violin.pdf'), height = 7, width = 7)
	print (VlnPlot(combined, allVioGene, flip = TRUE, pt.size = 0, stack = TRUE) + theme(legend.position = "none"))
	dev.off()
	f2g(paste0(opt$outdir, '/Marker/', opt$id, '_violin.pdf'), paste0(opt$outdir, '/Marker/', opt$id, '_violin.png'))
	#4.4.2 Heatmap
	prdate('4.4.2')
	top_genes <- top_markers$gene
	combined <- ScaleData(object = combined, features = top_genes)
	pdf(paste0(opt$outdir, '/Marker/', opt$id, '_Heatmap.pdf'), height = 10, width = 15)
	print (DoHeatmap(object = combined,  features = top_genes))
	dev.off()
	f2g(paste0(opt$outdir, '/Marker/', opt$id, '_Heatmap.pdf'), paste0(opt$outdir, '/Marker/', opt$id, '_Heatmap.png'))
	#5 RDS
	prdate('5')
	saveRDS(combined, file = paste0(opt$outdir, '/', opt$id, '_combined.rds'))
	save.image(file = paste0(opt$outdir, '/', opt$id, '.RData'))
}



###################################Integrate Analysis#####################################
if (opt$integrate == 'Seurat') {
	InteSeurat()
	q()
} else if (opt$integrate == 'Harmony') {
	q()
} else if (opt$integrate == 'Liger') {
	q()
} else {
	prdate('Single Sample Analysis')
}



###################################Single Analysis########################################
######Step1 Prepare rds dataset
dirMK(opt$outdir)
for ( eachDir in c('QC', 'PCA', 'DIMENSION', 'DIFF', 'MARKER') ){
	dirMK(paste0(opt$outdir, '/', eachDir))
}

#1.1 Prepare
prdate('1.1')
RDSF <- rds_prepare(opt$path, opt$genome)
pbmc <- RDSF[[1]]
gene_number <- RDSF[[2]]
cell_number <- RDSF[[3]]
nGene_median <- as.integer(median(pbmc@meta.data$nFeature_RNA))


#1.2 compute 99 persent of nGene(integer) and percent(two decimal)
prdate('1.2')
nGene_99 <- as.integer(quantile(pbmc@meta.data$nFeature_RNA,probs = 0.99))


#1.3 choose nGene_99 as n*500 
prdate('1.3')
high_nGene <- perc99(pbmc)



######Step2 QC
#2.1 makedir
prdate('2.1')
dirMK(paste0(opt$outdir, '/QC'))


#2.2 summarize the base information: gene and umi per cell
prdate('2.2')
meta_data <- data.frame(pbmc@meta.data)
meta_data <- cbind(rownames(meta_data), meta_data)
colnames(meta_data)[1] <- 'Barcode'
write.table(meta_data, file = paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI.csv'), sep = ',', quote = F, row.names = F)


#2.3 mitochondrion and erythrocyte percentage and filtering
prdate('2.3')
if (opt$genome %in% c('GRCh38', 'mm10', 'Rattus_norvegicus')){
	#configure
	config <- ConfigParser$new(Sys.getenv(), optionxform = identity)
	config$read(paste0(ANNO, '/Seurat_Mito_Hb.INI'))

	#mitochondrion and erythrocyte genes
	mito.genes_total <- as.vector(unlist(str_split(config$get(opt$genome, NA, 'MITO'), ',')))
	HB.genes_total <- as.vector(unlist(str_split(config$get(opt$genome, NA, 'HB'), ',')))
	#consensus mitochondrion genes
	mito_m  <- match(mito.genes_total, rownames(pbmc@assays$RNA))
	mito.genes <- rownames(pbmc@assays$RNA)[mito_m]
	mito.genes <- mito.genes[!is.na(mito.genes)]
	pbmc[['percent.mito']] <- PercentageFeatureSet(pbmc, features = mito.genes)
	#consensus erythrocyte genes
	HB_m <- match(HB.genes_total, rownames(pbmc@assays$RNA))
	HB.genes <- rownames(pbmc@assays$RNA)[HB_m]
	HB.genes <- HB.genes[!is.na(HB.genes)]
	pbmc[['percent.HB']] <- PercentageFeatureSet(pbmc, features = HB.genes)
	
	#Figure for mitochondrion and erythrocyte
	pdf(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_mito_HB.pdf'), width = 10)
	print(VlnPlot(pbmc, features = c('nCount_RNA', 'nFeature_RNA', 'percent.mito','percent.HB'), ncol = 4))
	dev.off()
	f2g(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_mito_HB.pdf'), paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_mito_HB.png'))

	#Figure for relation among UMI and mitochondrion and erythrocyte
	p1 <- FeatureScatter(object = pbmc, feature1 = 'nCount_RNA', feature2 = 'nFeature_RNA')
	p2 <- FeatureScatter(object = pbmc, feature1 = 'nCount_RNA', feature2 = 'percent.mito')
	p3 <- FeatureScatter(object = pbmc, feature1 = 'nCount_RNA', feature2 = 'percent.HB')
	pdf(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_mito_HB_relation.pdf'), width = 10)
	print(CombinePlots(plots = list(p1, p2, p3), ncol = 3, legend = 'none'))
	dev.off()
	f2g(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_mito_HB_relation.pdf'), paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_mito_HB_relation.png'))

	#99% mitochondrion
	percent.mito_99 <- round(quantile(pbmc@meta.data$percent.mito, probs = 0.99), 2)
	#filter percentage mitochondrion
	if (percent.mito_99 > 30) {
  		print('percent.mito_99>30!')
  		percent.mito_99 <- 30
	} else {
  		for (m in seq(0, 30, 5)) {
    			nm <- m + 5
    			if (percent.mito_99 < nm) {
      				percent.mito_99 <- nm
      				break
    			}
  		}
	}
	if (as.numeric(opt$high_percent.mito) == 30.0) {
  		high_percent.mito <- percent.mito_99
	} else {
  		high_percent.mito <- as.numeric(opt$high_percent.mito)
	}

	#Filter Cells
	pbmc <- subset(pbmc, subset = ((nFeature_RNA > as.numeric(opt$low_nGene)) & (nFeature_RNA < as.numeric(opt$high_nGene)) & (percent.mito < high_percent.mito) & (percent.HB < as.numeric(opt$high_percent.HB))))
} else {
	#Figure: base information
	#1
	pdf(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI.pdf'), width = 10)
	print(VlnPlot(pbmc, features = c('nCount_RNA', 'nFeature_RNA'), ncol = 4))
	dev.off()
	f2g(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI.pdf'), paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI.png'))
	#2
	pdf(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_relation.pdf'), width = 10)
	print(FeatureScatter(object = pbmc, feature1 = 'nCount_RNA', feature2 = 'nFeature_RNA'))
	dev.off()
	f2g(paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_relation.pdf'), paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_relation.png'))

	#filter genes
	pbmc <- subset(pbmc, subset = ((nFeature_RNA > as.numeric(opt$low_nGene)) & (nFeature_RNA < as.numeric(opt$high_nGene))))
}


#2.4 Doublet
prdate('2.4')
if (opt$doublet == "DoubletFinder") {
#2.4.1 DoubletFinder
	pbmc <- NormalizeData(object = pbmc, normalization.method = 'LogNormalize', scale.factor = 10000)
	pbmc <- ScaleData(pbmc)
	pbmc <- FindVariableFeatures(object = pbmc, selection.method ='vst', mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(as.numeric(opt$x_low_dispersion_cutoff), as.numeric(opt$x_high_dispersion_cutoff)), dispersion.cutoff = c(as.numeric(opt$y_high_dispersion_cutoff), Inf), nfeatures = as.numeric(opt$Nfeatures))
	pbmc <- RunPCA(pbmc)
	pbmc <- RunUMAP(pbmc, dims = 1:5)
	sweep.res.list_pbmc <- paramSweep_v3(pbmc, PCs = 1:5, sct = FALSE)
	gt.calls <- pbmc@meta.data[rownames(sweep.res.list_pbmc[[1]]), "GT"]
	sweep.stats_pbmc <- summarizeSweep(sweep.res.list_pbmc, GT = TRUE, GT.calls = gt.calls)
	print ('wawawawawawawa')
	bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
	print ('hahahahahahahh')
	bcmvn_pbmc <- as.data.frame(bcmvn_pbmc)
	write.table(bcmvn_pbmc, file = paste0(opt$outdir, '/QC/', opt$id, '_pK_bcmvn.csv'), sep = ',', row.names = F,quote = F)
	pdf(paste0(opt$outdir, '/QC/' , opt$id, '_pK_bcmvn.pdf'), width = 10)
	print(ggplot(bcmvn_pbmc, aes(pK, BCmetric)) + geom_line(color = 'red', group = 1) + geom_point(color = 'red'))
	dev.off()
	f2g(paste0(opt$outdir, '/QC/' , opt$id, '_pK_bcmvn.pdf'), paste0(opt$outdir, '/QC/' , opt$id, '_pK_bcmvn.png'))
	annotations <- pbmc@meta.data$seurat_clusters
	homotypic.prop <- modelHomotypic(annotations)
	mycell_number <- ncol(pbmc)
	multrate <- (0.0007589 * mycell_number + 0.0527214) / 100	#or multrate <- 0.075
	nExp_poi <- round(multrate * length(pbmc@active.ident))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
	nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
	pbmc <- doubletFinder_v3(pbmc, PCs = 1:20, pN = 0.25, pK = 0.09, nExp = nExp_poi.adj, reuse.pANN = "pANN_0.25_0.09_913", sct = FALSE)
#	meta <- pbmc@meta.data
#	meta <- cbind(rownames(meta), meta)
#	colnames(meta)[1] <- 'Barcode'
#	write.table(meta, file = paste0(opt$outdir, '/QC/', opt$id, '_meta_data_single_double.csv'), sep = ',', row.names = F, quote = F)
#	umapplot <- DimPlot(pbmc, reduction = 'umap', group.by = mypANN_adj) + ggtitle('Doublet')
#	ggsave(paste0(opt$outdir, '/QC/', opt$id, '_cluster_UMAP_single_doublt.pdf'), umapplot)
#	f2g(paste0(opt$outdir, '/QC/', opt$id, '_cluster_UMAP_single_doublt.pdf'), paste0(opt$outdir, '/QC/', opt$id, '_cluster_UMAP_single_doublt.png'))
	mpK <- as.numeric(as.vector(bcmvn_pbmc$pK[which.max(bcmvn_pbmc$BCmetric)]))
	SingletCell <- as.vector((meta%>%filter(get(paste0('DF.classifications_0.25_', mpK, '_', nExp_poi.adj)) == 'Singlet'))$Barcode)
	pbmc <- subset(pbmc, cells = SingletCell)
} else if (opt$doublet == "DoubletDecon") {
	pbmcD = Improved_Seurat_Pre_Process(pbmc, num_genes = 50, write_files = FALSE)
	results = Main_Doublet_Decon(rawDataFile = pbmcD, groupsFile = pbmcD@meta.data$seurat_clusters, filename = opt$id, location = paste0(opt$outdir, '/QC/', opt$id), fullDataFile = NULL, removeCC = FALSE, species = "hsa", rhop = 1, write = TRUE, PMF = TRUE, useFull = FALSE, heatmap = TRUE, centroids = FALSE, num_doubs = 100, only50 = FALSE, min_uniq = 4, nCores = -1)	#genome
	print (results)
}


#2.5 Normalize Data
prdate('2.5')
pbmc <- NormalizeData(object = pbmc, normalization.method = 'LogNormalize', scale.factor = 10000)


#2.6 Variable Genes
prdate('2.6')
pbmc <- FindVariableFeatures(object = pbmc, selection.method ='vst', mean.function = ExpMean, dispersion.function = LogVMR, mean.cutoff = c(as.numeric(opt$x_low_dispersion_cutoff), as.numeric(opt$x_high_dispersion_cutoff)), dispersion.cutoff = c(as.numeric(opt$y_high_dispersion_cutoff), Inf), nfeatures = as.numeric(opt$Nfeatures))
varFet <- VariableFeatures(object = pbmc)
mycell_number <- ncol(pbmc)
pbmc <- ScaleData(object = pbmc, features = varFet, vars.to.regress = c('nCount_RNA', 'percent.HB', 'percent.mito'), display.progress = FALSE)


#2.7 Export QC information
prdate('2.7')
gene_number_filtered <- nrow(pbmc@assays$RNA)
cell_number_filtered <- ncol(pbmc@assays$RNA)
nGene_median_filtered <- as.integer(median(pbmc@meta.data$nFeature_RNA))

#2.7.1 Export filtered genes
gene_filtered <- data.frame(rownames(pbmc@assays$RNA))
colnames(gene_filtered) <- 'Gene_name'
gene_filtered <- left_join(gene_filtered, gene.names, by = 'Gene_name')
gene_filtered <- gene_filtered[, c(2,1)]
write.table(gene_filtered, file = paste0(opt$outdir, '/QC/', opt$id, '_gene_filtered.csv'), sep = ',', quote = F, row.names = F)

#2.7.2 Export setting information
if (opt$genome %in% c('GRCh38', 'mm10', 'Rattus_norvegicus')) {	
	filtered_information <- c(opt$min_cells, opt$low_nGene, opt$high_nGene, high_percent.mito, opt$high_percent.HB, gene_number, cell_number, nGene_median, gene_number_filtered, cell_number_filtered, nGene_median_filtered)
	filtered_information <- t(data.frame(filtered_information))
	colnames(filtered_information) <- c('min.cells', 'low.thresholds_nGene', 'high.thresholds_nGene', 'high.thresholds_percent.mito', 'high.thresholds_percent.HB', 'gene_number', 'cell_number', 'nGene_median', 'gene_number_filtered', 'cell_number_filtered', 'nGene_median_filtered')
} else {
	filtered_information <- c(opt$min_cells, opt$low_nGene, opt$high_nGene, gene_number, cell_number, nGene_median, gene_number_filtered, cell_number_filtered, nGene_median_filtered)
	filtered_information <- t(data.frame(filtered_information))
	colnames(filtered_information) <- c('min.cells', 'low.thresholds_nGene', 'high.thresholds_nGene', 'gene_number', 'cell_number', 'nGene_median', 'gene_number_filtered', 'cell_number_filtered', 'nGene_median_filtered')
}
write.table(filtered_information, file = paste0(opt$outdir, '/QC/', opt$id, '_filtered_information.csv'), sep = ',', quote = F, row.names = F)

#2.7.3 Export RDS
meta_data <- data.frame(pbmc@meta.data)
meta_data <- cbind(rownames(meta_data),meta_data)
colnames(meta_data)[1] <- 'Barcode'
write.table(meta_data[,1], file = paste0(opt$outdir, '/QC/', opt$id, '_barcode_filtered.csv'), sep = ',', row.names = F, quote = F, col.names = F)
write.table(meta_data, file = paste0(opt$outdir, '/QC/', opt$id, '_nGene_nUMI_filtered.csv'), sep = ',', quote = F, row.names = F)
saveRDS(pbmc, file = paste0(opt$outdir, '/QC/', opt$id, '_QC.rds'))

#2.7.4 Figure for filtered information
pdf(paste0(opt$outdir, '/QC/', opt$id, '_after_filtered_nGene_nUMI_mito_HB.pdf'), width = 10)
print(VlnPlot(pbmc, features = c('nCount_RNA', 'nFeature_RNA', 'percent.mito', 'percent.HB'), ncol = 4))
dev.off()
f2g(paste0(opt$outdir, '/QC/', opt$id, '_after_filtered_nGene_nUMI_mito_HB.pdf'), paste0(opt$outdir, '/QC/', opt$id, '_after_filtered__nGene_nUMI_mito_HB.png'))


#2.8 OnlyQC
if (opt$qc) {
	q()
}



######Step3 PCA
#3.1 Identify the 10 most highly variable genes
prdate('3.1')
top10 <- head(VariableFeatures(pbmc), 10)
plot1 <- VariableFeaturePlot(pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
pdf(paste0(opt$outdir, '/PCA/', opt$id, '_Dispersion.pdf'))
print(CombinePlots(plots = list(plot1, plot2), legend = 'bottom'))
dev.off()
f2g(paste0(opt$outdir, '/PCA/', opt$id, '_Dispersion.pdf'), paste0(opt$outdir, '/PCA/', opt$id, '_Dispersion.png'))


#3.2 Export high_varience_gene
prdate('3.2')
high_varience_gene <- data.frame(pbmc@assays$RNA@var.features)
colnames(high_varience_gene)[1] <- 'Gene_name'
high_varience_gene <- left_join(high_varience_gene, gene.names, by = 'Gene_name')
high_varience_gene <- high_varience_gene[, c(2,1)]
write.table(high_varience_gene, file = paste0(opt$outdir, '/PCA/', opt$id, '_high_varience_gene.csv'), sep = ',', quote = F,row.names = F)


#3.3 Cycle
prdate('3.3')
if (opt$cycle) {
	s.genes <- cc.genes$s.genes
	g2m.genes <- cc.genes$g2m.genes
	pbmc <- CellCycleScoring(pbmc, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
	pbmc <- RunPCA(pbmc, features = c(s.genes, g2m.genes))
	pdf(paste0(opt$outdir, '/PCA/', opt$id, 'CellCycleScoring_PCA.pdf'))
	print(DimPlot(pbmc, reduction = 'pca'))
	dev.off()
	f2g(paste0(opt$outdir, '/PCA/', opt$id, 'CellCycleScoring_PCA.pdf'), paste0(opt$outdir, '/PCA/', opt$id, 'CellCycleScoring_PCA.png'))
	pdf(paste0(opt$outdir, '/PCA/', opt$id, 'CellCycleRidge_PCA.pdf'))
	print(RidgePlot(pbmc, features = rev(names(tail(sort(pbmc@reductions$pca@feature.loadings[,1]), n = 4))), ncol = 2))
	dev.off()
	f2g(paste0(opt$outdir, '/PCA/', opt$id, 'CellCycleRidge_PCA.pdf'), paste0(opt$outdir, '/PCA/', opt$id, 'CellCycleRidge_PCA.png'))
	meta_data <- data.frame(pbmc@meta.data)
	meta_data <- cbind(rownames(meta_data), meta_data)
	colnames(meta_data)[1] <- 'Barcode'
	write.table(pbmc@meta.data, file = paste0(opt$outdir, '/PCA/', opt$id, '_meta_data_CellCycleScoring.csv'), sep = ',', quote = F, row.names = F)
	pbmc <- ScaleData(object = pbmc,  features = varFet, vars.to.regress = c('nCount_RNA', 'percent.HB', 'percent.mito', 'S.Score', 'G2M.Score'), verbose = FALSE)
}


#3.4 Figure for PCA
prdate('3.4')
pbmc <- RunPCA(object = pbmc, features = varFet, do.print = F)
pdf(paste0(opt$outdir, '/PCA/', opt$id, '_PCA.pdf'))
print(DimPlot(pbmc, reduction = 'pca'))
dev.off()
f2g(paste0(opt$outdir, '/PCA/', opt$id, '_PCA.pdf'), paste0(opt$outdir, '/PCA/', opt$id, '_PCA.png'))


#3.5 Optitial pca number
prdate('3.5')
pdf(paste0(opt$outdir, '/PCA/', opt$id, 'Elbow.pdf'))
print(ElbowPlot(pbmc))
dev.off()
f2g(paste0(opt$outdir, '/PCA/', opt$id, 'Elbow.pdf'), paste0(opt$outdir, '/PCA/', opt$id, 'Elbow.png'))
pca_sdev <- data.frame(pbmc@reductions$pca@stdev)
colnames(pca_sdev)[1] <- 'stdev'
pca_sdev <- cbind(row.names(pca_sdev), pca_sdev)
colnames(pca_sdev)[1] <- 'PC'
write.table(pca_sdev, file = paste0(opt$outdir, '/PCA/', opt$id, '_pca_sdev.csv'), sep = ',', quote = F, row.names = F)
pca_embeddings <- data.frame(pbmc@reductions$pca@cell.embeddings)
pca_embeddings <- cbind(rownames(pca_embeddings), pca_embeddings)
colnames(pca_embeddings)[1] <- 'Barcodes'
write.table(pca_embeddings, file = paste0(opt$outdir, '/PCA/', opt$id, '_pca_embeddings.csv'), sep = ',', quote = F, row.names = F)
pca_loadings <- data.frame(pbmc@reductions$pca@feature.loadings)
pca_loadings <- cbind(rownames(pca_loadings), pca_loadings)
colnames(pca_loadings)[1] <- 'Features'
write.table(pca_loadings, file = paste0(opt$outdir, '/PCA/', opt$id, '_pca_loadings.csv'), sep = ',', quote = F, row.names = F)
a_pca <- read.table(file = paste0(opt$outdir, '/PCA/', opt$id, '_pca_sdev.csv'), sep = ',', header = T)
pca_mod <- nls(stdev ~ a*PC^b, data = a_pca, start = list(a = 10, b = -0.5), trace = T)
pdf(paste0(opt$outdir, '/PCA/', opt$id, '_PCA_sdev_fitted.pdf'))
p2 <- ggplot(a_pca, aes(PC, stdev)) + geom_point(size = 3) + geom_line(aes(PC, fitted(pca_mod)), col = 'red')
p2 <- p2 + xlab('PC') + ylab('Standard Deviation of PC')
print(p2)
f2g(paste0(opt$outdir, '/PCA/', opt$id, '_PCA_sdev_fitted.pdf'), paste0(opt$outdir, '/PCA/', opt$id, '_PCA_sdev_fitted.png'))
pca_fitted <- data.frame(as.numeric(fitted(pca_mod)))
pca_fitted <- cbind(row.names(pca_fitted), pca_fitted)
colnames(pca_fitted) <- c('PC', 'pca_fitted')
for (i in 1:19) {
	a <- i + 1
	pc <- pca_fitted[i,2] - pca_fitted[a,2]
	if (pc < 0.05 & i <= 19) {
    		pca_num <- a
    		if (pca_num < 10) {
      			pca_num <- 10
    		}
    		break
  	} else if (pc >= 0.05 & i == 19) {
    		pca_num <- 20
  	}
}
if (opt$pca == 20) {
	pca_use <- pca_num
} else {
	pca_use <- opt$pca
}
pdf(paste0(opt$outdir, '/PCA/', opt$id, '_PCA_Heatmap.pdf'))
print(DimHeatmap(pbmc, dims = 1:pca_use, cells = 500, balanced = TRUE))
dev.off()
f2g(paste0(opt$outdir, '/PCA/', opt$id, '_PCA_Heatmap.pdf'), paste0(opt$outdir, '/PCA/', opt$id, '_PCA_Heatmap.png'))


#3.6 Cluster analysis
prdate('3.6')
pbmc <- FindNeighbors(pbmc, dims = 1:pca_use)
pbmc <- FindClusters(object = pbmc, resolution = opt$resolution)
dataCluster <- data.frame(Idents(pbmc))
write.table(dataCluster, file = paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster.csv'), row.names = T, col.names = c('Cluster'), quote = F, sep = ',')


#3.7 TSNE
prdate('3.7')
pbmc <- RunTSNE(object = pbmc, dims.use = 1:pca_use, do.fast = TRUE, check_duplicates = FALSE)
tsne.data <- pbmc@reductions$tsne@cell.embeddings
tsne.data <- cbind(rownames(tsne.data), tsne.data)
colnames(tsne.data)[1] <- 'Barcode'
write.table(tsne.data, file = paste0(opt$outdir, '/DIMENSION/', opt$id, '_tSNE.csv'), row.names = F, col.names = T, sep = ',', quote = F)
pdf(paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster_tSNE.pdf'))
print(DimPlot(pbmc, reduction = 'tsne',label = TRUE))
dev.off()
f2g(paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster_tSNE.pdf'), paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster_tSNE.png'))


#3.8 UMAP
prdate('3.8')
pbmc <- RunUMAP(object = pbmc, dims = 1:pca_use, umap.method = 'umap-learn', metric = 'correlation', check_duplicates = FALSE)
umap.data <- pbmc@reductions$umap@cell.embeddings
umap.data <- cbind(rownames(umap.data), umap.data)
colnames(umap.data)[1] <- 'Barcode'
write.table(umap.data, file = paste0(opt$outdir, '/DIMENSION/', opt$id, '_UMAP.csv'), row.names = F, col.names = T, sep = ',', quote = F)
pdf(paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster_UMAP.pdf'))
print(DimPlot(pbmc, reduction = 'umap',label = TRUE))
dev.off()
f2g(paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster_UMAP.pdf'), paste0(opt$outdir, '/DIMENSION/', opt$id, '_cluster_UMAP.png'))


#3.9 Differ Analysis
prdate('3.9')
pbmc.markers <- FindAllMarkers(object = pbmc, only.pos = F, min.pct = 0.25)
colnames(pbmc.markers)[7] <- 'Gene_name'
pbmc.markers <- left_join(pbmc.markers, gene.names, by='Gene_name')
pbmc.markers <- pbmc.markers[,c(8,7,6,2,1,5,3,4)]
write.table(pbmc.markers, file = paste(opt$outdir, '/DIFF/', 'Cluster_diff.csv', sep = ''), quote = F, row.names = F, col.names = T, sep = ',')
cluster <- unique(pbmc.markers$cluster)
for (i in cluster) {
	data <- filter(pbmc.markers, cluster == i)
	write.table(data, paste0(opt$outdir, '/DIFF/', 'Cluster_', i, '_diff.xls'), quote = F, row.names = F, col.names = T, sep = '\t')
	dataSig <- filter(pbmc.markers, cluster == i, p_val_adj < 0.05, avg_log2FC > 0)
	write.table(dataSig, paste0(opt$outdir, '/DIFF/', 'Cluster_', i, '_diff_significant.xls'), quote = F, row.names = F, col.names = T, sep = '\t')
}


#3.10 Marker Analysis
prdate('3.10')
top_markers <- pbmc.markers %>% group_by(cluster) %>% top_n(4, avg_log2FC)
clus <- unique(top_markers$cluster)


#3.11 Violin and tsne
prdate('3.11')
for (each in clus){
	top_clus <- top_markers[top_markers$cluster == each,]
	genes <- top_clus$Gene_name
	top2features <- (top_clus$Gene_name)[1:2]
	pt2 <- FeaturePlot(pbmc, features = top2features, blend = TRUE)
	ggsave(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_co-expression.pdf'), pt2, height = 5, width = 15)
	f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_co-expression.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_co-expression.png'))
	p3 <- VlnPlot(pbmc, genes, ncol =2, pt.size = 0)
	p3 <- p3 + xlab('Cluster') + ylab('log(UMI)')
	ggsave(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_violin.pdf'), p3, height = 5, width = 6)
	f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_violin.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_violin.png')) 
	pdf(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_tsne.pdf'), height = 6, width = 7)
	print(FeaturePlot(object = pbmc, genes, cols = c('grey', 'blue'), reduction = 'tsne'))
	dev.off()
	f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_tsne.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_tsne.png'))
	pdf(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_umap.pdf'), height = 6, width = 7) 
	print(FeaturePlot(object = pbmc, genes, cols = c('grey', 'blue'), reduction = 'umap'))
	dev.off()
	f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_umap.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_Cluster_', each, '_umap.png'))
}


#3.12 Heatmap
prdate('3.12')
top_markers <- pbmc.markers %>% group_by(cluster) %>% top_n(5, avg_log2FC)
AverageExp <- AverageExpression(pbmc, features = unique(top_markers$Gene_name))
data <- as.data.frame(AverageExp$RNA)
data$Gene_name <- rownames(data)
data <- data[c('Gene_name', 0:(length(colnames(data)) - 2))]
write.table(data, paste0(opt$outdir, '/MARKER/', 'AverageExpression.xls'), quote = F, row.names = F, col.names = T, sep = '\t')
coorda <- corr.test(as.matrix(AverageExp$RNA), as.matrix(AverageExp$RNA), method = 'spearman')
pheatmap(coorda$r, filename = paste0(opt$outdir, '/MARKER/', opt$id, '_AverageExp.pdf'), height = 6, width = 7)
dev.off()
f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_AverageExp.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_AverageExp.png'))
#heatmap genes are share genes between top diff genes and variable genes that can be self-defined
heatgene = intersect(top_markers$Gene_name, VariableFeatures(pbmc))
pdf(paste0(opt$outdir, '/MARKER/', opt$id, '_Heatmap.pdf'), width = 15, height = 10)
print(DoHeatmap(object = pbmc, features = heatgene, disp.min = -3, disp.max = 3))
dev.off()
f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_Heatmap.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_Heatmap.png'))
saveRDS(pbmc, file = paste0(opt$outdir, '/', opt$id, '.rds'))


#3.13 PlotHeatmap
prdate('3.13')
pbmc.sce <- as.SingleCellExperiment(pbmc)
#pbmc.sce <- calculateQCMetrics(pbmc.sce) 
#pbmc.sce <- perCellQCMetrics(pbmc.sce)	#perCellQCMetrics instead calculateQCMetrics
#fontsize <- theme(axis.text = element_text(size = 12), axis.title = element_text(size = 16))
#pdf(paste0(opt$outdir, '/MARKER/', opt$id, '_plotHighestExprs.pdf'))
#print(plotHighestExprs(pbmc.sce, n = 50, exprs_values = 'counts') + fontsize)
#dev.off()
#f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_plotHighestExprs.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_plotHighestExprs.png'))
vbft <- heatgene
if( length(vbft) > 50){
	vbft <- vbft[1:50]
} else {
	vbft <- vbft
}
#pdf(paste0(opt$outdir, '/MARKER/', opt$id, '_plotHeatmap.pdf'))
#print(plotHeatmap(pbmc.sce, features = vbft, show_colnames = F, colour_columns_by = 'seurat_clusters'))	#cluster_cols = F
#dev.off()
#f2g(paste0(opt$outdir, '/MARKER/', opt$id, '_plotHeatmap.pdf'), paste0(opt$outdir, '/MARKER/', opt$id, '_plotHeatmap.png'))



######Step4 Save final RDS
prdate('4')
saveRDS(pbmc, file = paste0(opt$outdir, '/', opt$id, '.rds'))
