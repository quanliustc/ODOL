#########################################################################
# Author: Li Quan (leequan@gmail.com)
# Last Change:.
# Description: R scripts for Deseq2
#########################################################################
# R/4.1.0
library("DESeq2")
library("vsn")

library("dplyr")
library("ggplot2")

library("pheatmap")
library("RColorBrewer")


library(limma)
library(edgeR)

args = commandArgs(trailingOnly=TRUE)

#file="genes.counts.txt"  counts file, row are genes and columns are samples,sep=" "
#file_annot="targets.txt" sample group file, header as sample group Biopsy, sep=" "

file= args[1]
file_annot= args[2]

data.counts=(as.matrix(read.table(file,header=T,row.names=1,sep=" ",check.names = FALSE)))
data_at=read.table(file_annot,header=T,row.names=1,sep=" ",check.names = FALSE)

file_out=paste(file,".deseq2.pdf",sep="")
pdf(file_out)
head(data_at)

#data_at$group
dim(data.counts)
head(data.counts)
cts <- round(data.counts,0)
dim(cts)
head(cts)

coldata <- data_at
coldata <- coldata[,c("Biopsy", "group")]

#consistent in terms of sample order
cts <- cts[, rownames(coldata)]
all(rownames(coldata) == colnames(cts))


dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design = ~ group)
dds

# using relevel, just specifying the reference level:
#dds$Pathologic_response <- relevel(dds$group, ref = "PR")

# remove genes without any counts
dds <- dds[ rowSums ( counts ( dds)) > 0, ]
dds
# investigate different library sizes
colSums ( counts ( dds))

#normalize
dds <- estimateSizeFactors(dds)
#check colData () again , you see that this now contains the sizeFactors
colData (dds)
cat("show sizeFactors of smaples\n")
sizeFactors(dds)
# counts () allows you to immediately retrieve the _ normalized _ read counts
counts.sf_normalized <- counts ( dds, normalized = TRUE )
#transform size - factor normalized read counts to log2 scale using a pseudocount of 1
log.norm.counts <- log2 ( counts.sf_normalized + 1)

par( mfrow =c(1 ,1)) # to plot the following two images underneath each other
# first , boxplots of non - transformed read counts (one per sample )
boxplot ( counts.sf_normalized , notch = TRUE , main = " untransformed read counts ", ylab = " read counts ")
 # box plots of log2 - transformed read counts
boxplot ( log.norm.counts , notch = TRUE , main = "log2 - transformed read counts ", ylab = " log2 ( read counts )")

#Visually exploring normalized read counts
msd_plot <- meanSdPlot ( log.norm.counts, ranks =FALSE , # show the data on the original scale
 plot = FALSE )
msd_plot$gg + ggtitle (" sequencing depth normalized log2 ( read counts )") + ylab (" standard deviation ")

#Transformation of read counts including variance shrinkage
# obtain regularized log - transformed values
DESeq.rlog <- rlog ( dds , blind = TRUE )
rlog.norm.counts <- assay ( DESeq.rlog )
# mean -sd plot for rlog - transformed data
msd_plot <- meanSdPlot ( rlog.norm.counts ,ranks =FALSE , # show the data on the original scale
 plot = FALSE )
msd_plot$gg + ggtitle ("rlog - transformed read counts ") + ylab (" standard deviation ")

# check distance and clustering
# cor () calculates the correlation between columns of a matrix
distance.m_rlog <- as.dist (1 - cor( rlog.norm.counts , method = "pearson" ))
# plot () can directly interpret the output of hclust ()
# set the margin
par(mar=c(4,4,2,2))
plot ( hclust ( distance.m_rlog ),labels = colnames ( rlog.norm.counts ),main = " rlog transformed read counts\n distance : Pearson correlation ")

#PCA plots
# PCA and clustering should be done on normalized and preferably transformed read counts
pc <- prcomp (t( rlog.norm.counts ))
#plot (pc$x[,1], pc$x[,2], col = colData (dds)[,1] , main = " PCA of seq. depth normalized \n and rlog - transformed read counts ")

P <- plotPCA ( DESeq.rlog , intgroup = c( "Biopsy", "group") )
P <- P + theme_bw() + ggtitle (" Rlog transformed counts ")
print(P)


#Running the differential expression pipeline
dds <- DESeq(dds)

#check outliers? after calling  DESeq(dds)
par(mar=c(8,5,2,2))
boxplot(log10(assays(dds)[["cooks"]]), range=0, las=2,  main = "Outlier from assays(dds)cooks")

res <- results(dds)
res

resOrdered <- res[order(res$pvalue),]
summary(res)

file_out=paste(file,".deseq2.DEG_results.csv",sep="")
write.csv(as.data.frame(resOrdered),file=file_out)
dev.off()
