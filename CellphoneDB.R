#/home/byn/anaconda3/envs/r4-base/bin/R
#####################################################
#Description: Ligand-Receptor analysis
#       Date: 2022.02.14
#     Author: Hemeron.w.r
#     E-mail: earthwolf365@163.com
#####################################################



suppressMessages(library(optparse))
suppressMessages(library(Seurat))
suppressMessages(library(psych))
suppressMessages(library(qgraph))
suppressMessages(library(igraph))
suppressMessages(library(tidyverse))
suppressMessages(library(reshape2))
suppressMessages(library(ggplot2))
require(grid)



option_list <- list(
		    make_option(c('-i', '--id'), type = 'character', help = 'ProjectID'),
		    make_option(c('-p', '--path'), type = 'character', help = 'Pathway of gene_bar or filter_matrix or multi rds'),
		    make_option(c('-o', '--outdir'), type = 'character', default = getwd(), help = paste0('Outdir, default is ', getwd())),
		    make_option(c('-c', '--cluster'), default = NULL, help = 'Original Cluster File if Path is null'),
		    make_option(c('-g', '--gene'), type = 'character', default = 'gene_name', help = 'GeneID is gene_name or ensemble. default is gene_name'),
		    make_option(c('-t', '--tsne'), default = NULL, help = 'Tsne or UMAP file for specialist LR'),
		    make_option(c('-l', '--lr'), default = NULL, help = 'LR pair files or L_R pair')
)
opt <- parse_args(OptionParser(option_list = option_list))

		  


#####################Configure#################
CELLPHONEDB <- '/usr/local/bin/cellphonedb'
allcolour = c("#DC143C", "#0000FF", "#20B2AA", "#FFA500", "#9370DB", "#98FB98", "#F08080", "#1E90FF", "#7CFC00", "#FFFF00", "#808000", "#FF00FF", "#FA8072", "#7B68EE", "#9400D3", "#800080", "#A0522D", "#D2B48C", "#D2691E", "#87CEEB", "#40E0D0", "#5F9EA0", "#FF1493", "#FFE4B5", "#8A2BE2", "#228B22", "#E9967A", "#4682B4", "#32CD32", "#F0E68C", "#FFFFE0", "#EE82EE", "#FF6347", "#6A5ACD", "#9932CC", "#8B008B", "#8B4513", "#DEB887")
S16 <- c('1','2','3','4','5','6','7','8','9','A','B','C','D','E','F')
CONDA <- '/gzproj/gzproj1/Software/miniconda/bin/conda'


SQC <- list(c(192,192,192), c(32,178,170), c(75,0,130), c(255,165,0))   #left-bottom, left-top, right-top, right-bottom
SQC16 <- c('#C0C0C0', '#20B2AA', '#4B0082', '#FFA500')


#####################Function##################
##10Tto16
num_convert <- function(N) {
	S <- N%/%16
	Y <- N%%16
	if (S == 0) {
		if (Y == 0) {
			return ('00')
		} else {
			return (paste0('0', S16[Y]))
		}
	} else {
		if (Y == 0) {
			return (paste0(S16[S], '0'))
		} else {
			return (paste0(S16[S], S16[Y]))
		}
	}
}


##Color16
color16 <- function(rgb) {
	C16 <- '#'
	for (i in rgb) {
		C16s <- num_convert(i)
		C16 <- paste0(C16, C16s)
	}
	return (C16)
}


##ratiovalue
rv <- function(Value) {	#c(value, max, min)
	return ((Value[1] -Value[3]) / (Value[2] - Value[3]))
}


##color
vcolor <- function(Values) {	#c(ratio, ColorHigh, ColorLow)
	vrgb <- c()
	for (Ix in 1:3) {
		vrgb <- c(vrgb, as.integer((Values[[2]][Ix] - Values[[3]][Ix]) * Values[[1]] + Values[[3]][Ix]))
	}
	return (vrgb)
}


##gridfigure
vplayout <- function(x, y){
	viewport(layout.pos.row = x, layout.pos.col = y)
}


##legend
leg_color <- function(LC) {	#list(LigandMAX, LigandMIN, ReceptorMAX, ReceptorMIN, SQC)
	LSpl <- (LC[[1]] - LC[[2]]) / 10.0
	RSpl <- (LC[[3]] - LC[[4]]) / 10.0
	data_leg <- data.frame(matrix(rnorm(11 * 11), 11, 11))
	n <- 1
	for (Ixr in seq(LC[[3]], LC[[4]], -RSpl)) {
		RatR <- rv(c(Ixr, LC[[3]], LC[[4]]))
		LegRC <- c()
		for (Ixl in seq(LC[[2]], LC[[1]], LSpl)) {
			RatL <- rv(c(Ixl, LC[[1]], LC[[2]]))
			RgbL <- vcolor(list(RatL, LC[[5]][[4]], LC[[5]][[1]]))
			RgbH <- vcolor(list(RatL, LC[[5]][[3]], LC[[5]][[2]]))
			LegRC <- c(LegRC, color16(vcolor(list(RatR, RgbH, RgbL))))
		}
		data_leg[n,] <- LegRC
		n <- n + 1
	}
	rownames(data_leg) <- paste('Receptor', 1:11, sep = '_')
	colnames(data_leg) <- paste('Ligand', 1:11, sep = '_')
	data_leg$ID <- rownames(data_leg)
	matLeg <- melt(data_leg, id.vars = c('ID'))
	matLeg[,'values'] <- seq(1,121)
	matLeg$values <- factor(matLeg$values, levels = as.vector(seq(1,121)))
	matLeg$ID <- factor(matLeg$ID, levels = as.vector(paste0('Receptor_', 11:1)))
	return (matLeg)
}


##rangecolor
rgc <- function(object) {
	VLigand <- object[,3]
	VL <- c(max(VLigand), min(VLigand))
	VReceptor <- object[,4]
	VR <- c(max(VReceptor), min(VReceptor))
	matLeg <- leg_color(list(max(VLigand), min(VLigand), max(VReceptor), min(VReceptor), SQC))
	LRscore <- c()
	for (Ixv in 1:length(VLigand)) {
		RatioLigand <- rv(c(VLigand[Ixv], VL))
		RatioReceptor <- rv(c(VReceptor[Ixv], VR))
		rgbLow <- vcolor(list(RatioLigand, SQC[[4]], SQC[[1]]))
		rgbHigh <- vcolor(list(RatioLigand, SQC[[3]], SQC[[2]]))
		LRscore <- c(LRscore, color16(vcolor(list(RatioReceptor, rgbHigh, rgbLow))))
	}
	return (list(LRscore, matLeg))
}


##pct
pct <- function(object) {
	clusID <- sort(unique(object$cell_type))
	pctData <- as.data.frame(matrix(numeric(0), ncol = 6))
	ML <- max(object[,3])
	IL <- min(object[,3])
	MR <- max(object[,4])
	IR <- min(object[,4])
	n <- 1
	for (eachClus in clusID) {
		ValueLigand <- object[object$cell_type == eachClus, 3]
		ValueReceptor <- object[object$cell_type == eachClus, 4]
		RatioLigand <- rv(c(mean(ValueLigand), ML, IL))
		RatioReceptor <- rv(c(mean(ValueReceptor), MR, IR))
		rgbLow <- vcolor(list(RatioLigand, SQC[[4]], SQC[[1]]))
		rgbHigh <- vcolor(list(RatioLigand, SQC[[3]], SQC[[2]]))
		ClusColor <- color16(vcolor(list(RatioReceptor, rgbHigh, rgbLow)))
		pctData[eachClus,] <- c(n, sprintf('%.2f', sum(ValueLigand > 0) / length(ValueLigand)), sprintf('%.2f', sum(ValueReceptor > 0) / length(ValueReceptor)), mean(ValueLigand), mean(ValueReceptor), ClusColor)
		n <- n + 1
	}
	colnames(pctData) <- c('cell_type', 'Ligand_pct', 'Receptor_pct', 'Ligand_Exp', 'Receptor_Exp', 'Color')
	pctData$cell_type <- factor(pctData$cell_type, levels = as.vector(pctData$cell_type))
	return (pctData)
}


##TSNE or UMAP figure
dot_figure <- function() {
	position <- read.csv(opt$tsne, header = 1, row.names = 1, check.names = FALSE, stringsAsFactors = default.stringsAsFactors())
	mat <- read.table(paste0(opt$outdir, '/Test.count.txt'), header = 1, row.names = 1, sep = '\t', check.names = FALSE, stringsAsFactors = default.stringsAsFactors())
	clus <- read.table(paste0(opt$outdir, '/Test.cluster.txt'), header = 1, row.names = 1, sep = '\t', check.names = FALSE, stringsAsFactors = default.stringsAsFactors() )
	if (file.exists(opt$lr)) {
		lr <- readLines(opt$lr)
	} else {
		lr <- c(opt$lr)
	}
	DirLR <- paste0(opt$outdir, '/LR_Significant')
	if (!dir.exists(DirLR)) {
		dir.create(DirLR)
	}
	for (Ilr in lr) {
		mats <- t(data.frame(mat[strsplit(Ilr, '_')[[1]],], check.names = FALSE))
		Barcode <- intersect(row.names(position), row.names(mats))
		Barcode <- intersect(Barcode, row.names(clus))
		mp <- cbind(position[Barcode, ], mats[Barcode, ])
		mp[, 'cell_type'] <- clus[Barcode, ]
		dataRGC <- rgc(mp)
		mp[, 'LRscore'] <- dataRGC[[1]]
		mp[, 'LRvalue'] <- seq(1, nrow(mp))
		mp$LRvalue <- factor(mp$LRvalue, levels = as.vector(mp$LRvalue))
		mp$cell_type <- factor(mp$cell_type, levels = sort(unique(mp$cell_type)))
		pctData <- pct(mp)
		pdf(paste0(DirLR, '/', Ilr, '.pdf'), height = 6, width = 20)
		grid.newpage()
		pushViewport(viewport(layout = grid.layout(10,42)))
		p1 <- ggplot(mp, aes(x = mp[,1], y = mp[,2])) + geom_point(aes(colour = cell_type), size = 0.02) + labs(title = 'Cluster') + xlab(colnames(mp)[1]) + ylab(colnames(mp)[2]) + theme_bw() + theme(plot.title = element_text(hjust = 0.5, size = 20), panel.grid = element_blank()) + scale_colour_manual(values = allcolour) + guides(color = guide_legend(override.aes = list(size = 6)))
		p2 <- ggplot(mp, aes(x = mp[,1], y = mp[,2])) + geom_point(aes(colour = LRvalue), size = 0.02) + labs(title = 'Expression of Ligand_Receptor') + xlab(colnames(mp)[1]) + ylab(colnames(mp)[2]) + theme_bw() + theme(plot.title = element_text(hjust = 0.5, size = 20), legend.position = 'none', panel.grid = element_blank()) + scale_colour_manual(values = mp[, 'LRscore'])
		p3 <- ggplot(pctData, aes(x = Ligand_pct, y = Receptor_pct)) + geom_point(aes(color = cell_type), size = 6) + labs(title = 'Pct of Ligand_Receptor') + theme_bw() + theme(plot.title = element_text(hjust = 0.5, size = 20), legend.position = 'none', panel.grid.major = element_blank()) + scale_color_manual(values = pctData$Color) + guides(color = guide_legend(override.aes = list(size = 6))) + geom_text(aes(x = Ligand_pct, y = Receptor_pct, label = row.names(pctData)), size = 3, vjust = 2.5, hjust = 0.5, check_overlap = TRUE)
		p4 <- ggplot(dataRGC[[2]], aes(x = variable, y = ID)) + geom_tile(aes(fill = values)) + xlab('Ligand') + ylab('Receptor') + theme_classic() + theme(axis.ticks = element_blank(), axis.line = element_blank(), panel.grid.major = element_blank(), legend.key = element_blank(), axis.text = element_blank(), legend.position = 'none') + scale_fill_manual(values = dataRGC[[2]][,'value']) + geom_text(aes(x = 'Ligand_2', y = 1, label = sprintf('%.1f', min(mats[,1]))), size = 4) + geom_text(aes(x = 'Ligand_10', y = 1, label = sprintf('%.1f', max(mats[,1]))), size = 4) + geom_text(aes(x = 1, y = 'Receptor_10', label = sprintf('%.1f', min(mats[,2]))), size = 4) + geom_text(aes(x = 1, y = 'Receptor_1', label = sprintf('%.1f', max(mats[,2]))), size = 4)	#plot.margin   width from edge(top, right, bottom, left), unit    theme(plot.margin = unit(c(1,1,1,1), 'lines'))
		print (p1, vp = vplayout(1:10,1:12))
		print (p2, vp = vplayout(1:10,14:24))
		print (p3, vp = vplayout(1:10,26:36))
		print (p4, vp = vplayout(7:10,37:41))
		dev.off()
		f2g(paste0(DirLR, '/', Ilr, '.pdf'), paste0(DirLR, '/', Ilr, '.png'))
	}
}


##cmd
run_cmd <- function(args) {
	system(args)	#intern = TRUE   can return output to a R vector
}


#convert pdf2png
f2g <- function(mypdf, mypng) {
	mypng <- sub('.png', '', mypng)
	system(paste0('/usr/bin/pdftoppm -density 600 ', mypdf, ' ', mypng, ' -singlefile'))
}


#print log information
prdate <- function(LOG) {
	print (date())
        print (paste0(LOG, ' start...'))
}


##prepare data
rds_prepare <- function() {
	counts <- paste0(opt$outdir, '/', opt$id, '.count.txt')
	cluster <- paste0(opt$outdir, '/', opt$id, '.cluster.txt')
	gene <- opt$gene 
	if (endsWith(opt$path, 'rds')) {
		pbmc <- readRDS(opt$path)
		write.table(as.matrix(pbmc@assays$RNA@data), counts, sep = '\t', quote = F)
		meta_data <- cbind(rownames(pbmc@meta.data), pbmc@meta.data[, 'seurat_clusters', drop = F])
		meta_data <- as.matrix(meta_data)
		meta_data[is.na(meta_data)] = 'Unkown'
		colnames(meta_data) <- c('Barcode', 'cell_type')
		if ((1 %in% meta_data[,'cell_type']) | ('1' %in% meta_data[,'cell_type'])) {
			meta_data[,'cell_type'] <- paste0('C_', meta_data[,'cell_type'])
		}
		write.table(meta_data, cluster, sep = '\t', quote = F, row.names = F)
	} else if (dir.exists(opt$path)) {
		if ('features.tsv.gz' %in% dir(opt$path)) {
			write.table(as.matrix(Read10X(data.dir = opt$path)), counts, sep = '\t', quote = F)
			gene <- 'ensemble'
		}
	} else {
		system(paste0('cp ', opt$path, ' ', counts))
#		counts <- opt$path
	}
	if (! is.null(opt$cluster)) {
		clusterN <- opt$cluster
		clusterData <- read.table(clusterN, row.names = NULL, header = T, sep = ',', check.names = FALSE, stringsAsFactors = default.stringsAsFactors())
		print (head(clusterData))
		colnames(clusterData) <- c('Barcode', 'cell_type')
		if ((1 %in% clusterData[,'cell_type']) | ('1' %in% clusterData[,'cell_type'])) {
			clusterData[,'cell_type'] <- paste0('C_', clusterData[,'cell_type'])
		}
		clusterN1 <- paste0(opt$outdir, '/CLUSTER.BAK')
		write.table(clusterData, clusterN1, sep = '\t', quote = F, row.names = FALSE)
		system(paste0('mv ', clusterN1, ' ', cluster))
	}
	return (list(counts, cluster, gene))
}


#mkdir
dirMK <- function(Dir) {
        if (!dir.exists(Dir)) {
                dir.create(Dir)
        }
}


##cellphonedb
cpdbs <- function() {
	datas <- rds_prepare()
	counts <- datas[[1]]
	cluster <- datas[[2]]
	gene <- datas[[3]]
	run_cmd('unset PYTHONPATH')
	#1. Statistical analysis
	args <- paste0(CELLPHONEDB, ' method statistical_analysis ', cluster, ' ', counts, ' --iterations=10 --threads=2 --output-path=', opt$outdir, ' --project-name=', opt$id)
	if (gene == 'gene_name') {
		args <- paste0(args, ' --counts-data=gene_name')
	}
	prdate('1')
	run_cmd(args)
	#2. Figure
	sampleDir <- paste0(opt$outdir, '/', opt$id)
	dirMK(sampleDir)
	prdate('2')
#	system('conda activate cpdb')
	args <- paste0(CELLPHONEDB, ' plot dot_plot --output-path ', sampleDir, ' --means-path ', sampleDir, '/means.txt --pvalues-path ', sampleDir, '/pvalues.txt')
	run_cmd(args)
	args <- paste0(CELLPHONEDB, ' plot heatmap_plot ', cluster, ' --pvalues-path ', sampleDir, '/pvalues.txt --output-path ', sampleDir)
	run_cmd(args)
#	system('conda deactivate cpdb')
	#3. Network
	prdate('3')
	netfig()
}


##network figure
netfig <- function() {
	#Integrated Figure
	mynet <- read.delim(paste0(opt$outdir, '/', opt$id, '/count_network.txt'), check.names = FALSE)
	table(mynet$count)
	mynet %>% filter(count > 0) -> mynet
	net <- graph_from_data_frame(mynet)
#	karate_groups <- cluster_optimal(net)
#	coords <- layout_in_circle(net, order = order(membership(karate_groups)))
	coords <- layout_in_circle(net)
	E(net)$width  <- E(net)$count / 10
	net2 <- net
	for (i in 1: length(unique(mynet$SOURCE))) {	#Source Dot Color setup
		E(net)[map(unique(mynet$SOURCE), function(x) {get.edge.ids(net, vp = c(unique(mynet$SOURCE)[i], x))}) %>% unlist()]$color <- allcolour[i]
	}
	pdf(paste0(opt$outdir, '/', opt$id, '/', opt$id, '.network.pdf'))
	circfig(net, coords)
	dev.off()
	f2g(paste0(opt$outdir, '/', opt$id, '/', opt$id, '.network.pdf'), paste0(opt$outdir, '/', opt$id, '/', opt$id, '.network.png'))
	#Separated Figure
	Ncol <- 5
	Nrow <- as.integer(length(unique(mynet$SOURCE)) / Ncol) + 1
	pdf(paste0(opt$outdir, '/', opt$id, '/', opt$id, '.network.sep.pdf'))
	par(mfrow=c(Nrow, Ncol), mar = c(0.5, 0.5, 0.5, 0.5))
	for (i in 1: length(unique(mynet$SOURCE)) ){
		net1 <- net2
		E(net1)$count <- ''
		E(net1)[map(unique(mynet$SOURCE), function(x) {get.edge.ids(net, vp = c(unique(mynet$SOURCE)[i], x))}) %>% unlist()]$count <- E(net2)[map(unique(mynet$SOURCE), function(x) {get.edge.ids(net, vp = c(unique(mynet$SOURCE)[i], x))}) %>% unlist()]$count
		E(net1)[map(unique(mynet$SOURCE), function(x) {get.edge.ids(net, vp = c(unique(mynet$SOURCE)[i], x))}) %>% unlist()]$color <- allcolour[i]
		print (plot(net1, edge.arrow.size = 0.1, edge.curved = 0.4, edge.label = E(net1)$count, vertex.color = allcolour, vertex.frame.color = '#555555', vertex.label.color = 'black', layout = coords, vertex.label.cex = 1))
	}
	dev.off()
	f2g(paste0(opt$outdir, '/', opt$id, '/', opt$id, '.network.sep.pdf'), paste0(opt$outdir, '/', opt$id, '/', opt$id, '.network.sep.png'))
}


##circle Figure
circfig <- function(object, coords) {
	print (plot(object, edge.arrow.size = 0.1, edge.curved = 0.4, vertex.color = allcolour, vertex.frame.color = '#555555', vertex.label.color = 'black', layout = coords, vertex.label.cex = 0.7))    #edge.arrow.size---Size of Arrow       edge.curved---Curvature of Edge      vertex.frame.color---Color of Circle       vertex.label.color---Color of Label       layout---Position of Network      vertex.label.cex---Size of Label
}



#######################main######################
if ((! is.null(opt$tsne)) & (! is.null(opt$lr))) {
	dot_figure()
	q()
}

cpdbs()
