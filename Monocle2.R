#/home/byn/anaconda3/envs/r4-base/bin/R
#####################################################
#Description: Monocle3 for pseudotime analysis
#       Date: 2022.01.26
#     Author: Hemeron.w.r
#     E-mail: earthwolf365@163.com
#####################################################



suppressMessages(library(optparse))
suppressMessages(library(Seurat))
suppressMessages(library(monocle))
suppressMessages(library(tidyverse))
suppressMessages(library(patchwork))


option_list <- list(
		    make_option(c('-i', '--id'), type = 'character', help = 'ProjectID'),
		    make_option(c('-p', '--path'), type = 'character', help = 'Pathway of gene_bar or filter_matrix or multi rds'),
		    make_option(c('-o', '--outdir'), type = 'character', default = getwd(), help = paste0('Outdir, default is ', getwd())),
		    make_option(c('-d', '--reduce'), type = 'character', default = 'seurat', help = 'reduce result from seurat or monocle. default is seurat. [seurat, monocle]'),
		    make_option(c('-s', '--sample'), type = 'character', default = 'multi', help = 'Original data is from multi samples or single sample. default is multi. [multi, single]'),
		    make_option(c('-g', '--genome'), type = 'character', default = 'GRCh38', help = 'Genome [GRCh38, mm10, Rattus_norvegicus], default is GRCh38')
)
opt <- parse_args(OptionParser(option_list = option_list))



###configure
ANNO <- '/home/gzproj/Pipeline/Cr/lib/Anno/'


###################Function#############
##mkdir
dirMK <- function(Dir) {
	if (!dir.exists(Dir)) {
		dir.create(Dir)
	}
}


##convert pdf2png
f2g <- function(mypdf, mypng) {
	system(paste0('/usr/bin/pdftoppm -png ', mypdf, ' ', mypng))
}


##print log information
prdate <- function(LOG) {
	print (date())
	print (paste0(LOG, ' start...'))
}

##construct gene.names
gene_anno <- function() {
	if (dir.exists(opt$path)) {
		if ('features.tsv.gz' %in% dir(opt$path)) {
			gene.names <<- read.table(file = paste0(opt$path, '/', 'features.tsv.gz'), sep = '\t', header = F, stringsAsFactors = FALSE)
		} else {
			gene.names <<- read.table(file = paste0(opt$path, '/', 'genes.tsv'), sep = '\t', header = F, stringsAsFactors = FALSE)
		}
		gene.names <<- gene.names[,1:2]
	} else {
		if (opt$genome %in% c('GRCh38', 'mm10', 'Rattus_norvegicus')) {
			genomePath <- paste0(ANNO, opt$genome, '_genes.tsv')
		} else {
			genomePath <- opt$genome
		}
		gene.names <<- read.table(file = genomePath, sep = '\t', header = F, stringsAsFactors = FALSE)
	}
	gene.names$V2 <<- make.unique(gene.names$V2)
	colnames(gene.names) <<- c('Gene', 'Gene_name')
	return (gene.names)
}


##construct rds
rds_prepare <- function() {
	if (endsWith(opt$path, 'rds')) {
		pbmc <- readRDS(opt$path)
	} else {
#		load_mm_data()	#10Xdata		
		if (endsWith(opt$path, '.csv')) {
			pbmc.data <- read.csv(opt$path, header = T, row.names = 1, sep = ',', check.names = F)
		} else {
			pbmc.data <- pbmc.data <- Read10X(data.dir = opt$path)
		}
		gene.names <- gene_anno()
		Row_name <- data.frame(row.names(pbmc.data))
		colnames(Row_name) <- c('Gene')
		Row_name <- left_join(Row_name, gene.names, by = 'Gene')
		rownames(pbmc.data) <- Row_name$Gene_name
		pbmc <- CreateSeuratObject(counts = pbmc.data, project = opt$id)
	}
	return (pbmc)
}


##monocle3
mono3 <- function() {
	#1. prepare data
	prdate('1')
	pbmc <- rds_prepare()
	tsne <- pbmc@reductions$tsne@cell.embeddings
	umap <- pbmc@reductions$umap@cell.embeddings
	if (opt$sample == 'multi') {
		data <- as(as.matrix(pbmc@assays$RNA@counts), 'sparseMatrix')
		var.seurat <- pbmc@assays$integrated@var.features
	} else {
		data <- as(as.matrix(pbmc@assays$RNA@counts), 'sparseMatrix')
		var.seurat <- pbmc@assays$RNA@var.features
	}
	cell_metadata <- new('AnnotatedDataFrame', data = pbmc@meta.data)
	gene_annotations <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
	gene_annotation <- new('AnnotatedDataFrame', data = gene_annotations)
	cds <- newCellDataSet(data, phenoData = cell_metadata, featureData = gene_annotation, lowerDetectionLimit = 0.5, expressionFamily = tobit())	#FPKM/TPM---gaussian(FPKM-tobit(), logFPKM-gaussianff()), UMI-negbinomial(negbinomial.size())
	cds <- na.omit(cds)
	#2. Crucial genes
	prdate('2')
	deg.cluster <- FindAllMarkers(pbmc)
	diff.genes <- subset(deg.cluster, p_val_adj < 0.05)$gene
	cds <- setOrderingFilter(cds, diff.genes)
	if (opt$reduce == 'seurat') {
		cds <- setOrderingFilter(cds, var.genes)
#		plot_ordering_genes(cds)
#		cds@int_colData@listData$reducedDims@listData$UMAP <- umap
#		cds@int_colData@listData$reducedDims@listData$tSNE <- tsne
	} else if (opt$reduce == 'monocle') {
		disp_table <- dispersionTable(cds)
		disp.genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
		cds <- setOrderingFilter(cds, disp.genes)
	}
	write.csv(var.seurat, file = paste0(opt$outdir, '/', opt$id, '_dispersion_gene.csv'), quote = FALSE)
	#2.0 Dimmention and pseudotime
	cds <- reduceDimension(cds, max_components = 2, method = 'DDRTree')
	cds <- orderCells(cds)
	png(paste0(opt$outdir, '/', opt$id, '.cluster.png'))
	print (plot_cell_trajectory(cds, color_by = "seurat_clusters"))
	dev.off()
	png(paste0(opt$outdir, '/', opt$id, '.state.png'))
        print (plot_cell_trajectory(cds, color_by = "State"))
        dev.off()
	png(paste0(opt$outdir, '/', opt$id, '.pseudotime.png'))
        print (plot_cell_trajectory(cds, color_by = "Pseudotime"))
        dev.off()
	png(paste0(opt$outdir, '/', opt$id, '.state.spl.png'))
	print (plot_cell_trajectory(cds, color_by = "State") + facet_wrap(~State, nrow = 1))
	dev.off()
	#3 Diff
	prdate('3')
	to_be_tested <- row.names(subset(fData(cds), gene_short_name %in% c("MYH3", "MEF2C", "CCNB2", "TNNT1")))
	cds_subset <- cds[to_be_tested,]
	diff_test_res <- differentialGeneTest(cds_subset, fullModelFormulaStr = "~sm.ns(Pseudotime)")
	diff_test_res[,c("gene_short_name", "pval", "qval")]
	png(paste0(opt$outdir, '/', opt$id, '.state.gene.png'))
	plot_genes_in_pseudotime(cds_subset, color_by ="State")
	dev.off()
	#4. pattern
	prdate('4')
	marker_genes <- row.names(subset(fData(cds), gene_short_name %in% var.seurat))
#                                 gene_short_name %in% c("MEF2C", "MEF2D", "MYF5",
#                                                        "ANPEP", "PDGFRA","MYOG",
#                                                        "TPM1",  "TPM2",  "MYH2",
#                                                        "MYH3",  "NCAM1", "TNNT1",
#                                                        "TNNT2", "TNNC1", "CDK1",
#                                                        "CDK2",  "CCNB1", "CCNB2",
#                                                        "CCND1", "CCNA1", "ID1")))

	diff_test_res <- differentialGeneTest(cds[marker_genes,], fullModelFormulaStr = "~sm.ns(Pseudotime)")
	sig_gene_names <- row.names(subset(diff_test_res, qval < 0.1))
	png(paste0(opt$outdir, '/', opt$id, '.pseudotime.gene.heatmap.png'))
	print (plot_pseudotime_heatmap(cds[sig_gene_names,], num_clusters = 6, cores = 1, show_rownames = T))
	dev.off()
	#5. beam---state difference
	BEAM_res <- BEAM(cds, branch_point = 1, cores = 8)
	BEAM_res <- BEAM_res[order(BEAM_res$qval),]
	BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
	png(paste0(opt$outdir, '/', opt$id, '.pseudotime.state.gene.heatmap.png'))
	print (plot_genes_branched_heatmap(cds[row.names(subset(BEAM_res, qval < 1e-4)),], branch_point = 1, num_clusters = 4, cores = 1, use_gene_short_name = T, show_rownames = T))
	dev.off()
	genes <- row.names(subset(fData(cds), gene_short_name %in% var.seurat))
	png(paste0(opt$outdir, '/', opt$id, '.pseudotime.state.gene.png'))
	plot_genes_branched_pseudotime(cds[genes,], branch_point = 1, color_by = "State", ncol = 1)
	dev.off()
	#5. rds
	saveRDS(cds, file = paste0(opt$outdir, '/', opt$id, '.pseudotime.rds'))

}

mono3()
