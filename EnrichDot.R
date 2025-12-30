#!/PUBLIC/software/RNA/R/R-3.2.4/bin/Rscript
library(argparser)
library(ggplot2)

argv <- arg_parser('')
argv <- add_argument(argv,"--enrich", help="the enrich prepared file")
argv <- add_argument(argv,"--ndot", help="the number of dotplot",type='numeric')
argv <- add_argument(argv,"--title", help="the title of dotplot")
argv <- add_argument(argv,"--prefix", help="the prefix of output file")
argv <- parse_args(argv)

enrich <- argv$enrich
ndot <- argv$ndot
title <- argv$title
prefix <- argv$prefix

enrich_ <- read.delim(enrich,header=T,sep='\t')
enrich <- na.omit(enrich_)

Description <- NULL
for (i in 1:nrow(enrich)) {
        if ( nchar(as.character(enrich$Description[i])) >= 50) {
                vectors <- unlist(strsplit(as.character(enrich$Description[i]),' '))
                Description[i] <- paste(vectors[1],vectors[2],vectors[3],vectors[4],'...',sep=' ')}
        if ( nchar(as.character(enrich$Description[i])) < 50) {
                Description[i] <- as.character(enrich$Description[i])}}

enrich$Description <- Description
enrich <- enrich[order(enrich$pvalue,decreasing=F),]
if ( nrow(enrich)>ndot ) {enrich <- enrich[1:ndot,]}

ratio <- matrix(as.numeric(unlist(strsplit(as.vector(enrich$GeneRatio),"/"))),ncol=2,byrow = TRUE)
enrich$GeneRatio <- ratio[,1]/ratio[,2]
enrich$GeneRatio <- as.numeric(enrich$GeneRatio)
enrich <- enrich[order(enrich$GeneRatio),]
enrich$Description <- factor(enrich$Description, levels = enrich$Description)
print (enrich)

p <- ggplot(enrich,aes(x=GeneRatio,y=Description,colour=pvalue,size=Count))
p <- p + geom_point()
#p <- p + scale_colour_gradientn(colours=rainbow(4),guide="colourbar") + expand_limits(color=seq(0,1,by=0.25))
p <- p + scale_colour_gradientn(colors = c('#b5252e', '#F9ED36', '#416997'), values = seq(0, 1, 0.5))
p <- p + ggtitle(title) + xlab("GeneRatio") +ylab("")
p <- p + theme_bw() + theme(axis.text=element_text(color="black",size=20))
p <- p + theme(panel.border=element_rect(colour="black"))
p <- p + theme(plot.title=element_text(vjust=1),legend.key=element_blank())
p <- p + theme(axis.title.x = element_text(size = 20))

ggsave(paste(prefix,'.dot.pdf',sep=''),plot=p,width=10,height=8)
ggsave(paste(prefix,'.dot.png',sep=''),plot=p,width=10,height=8,type='cairo-png')
