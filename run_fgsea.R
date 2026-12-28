#########################################################################
# Author: Li Quan (leequan@gmail.com)
# Last Change:.
# Description: R scripts for  GSEA
#########################################################################

#R/4.1.0

library(fgsea)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(msigdbr)
library(data.table)


set.seed(123456)

args = commandArgs(trailingOnly=TRUE)
rnk.file=args[1];
#logFC
#rnk file should with header as logFC  Gene, sep by space

##gene sort by log2fc
cmarkers=read.table(rnk.file,sep=" ",header=T)
cluster0.genes<- cmarkers %>% arrange(desc(log2FoldChange)) %>% dplyr::select(Gene,log2FoldChange)
ranks<- deframe(cluster0.genes)


#for HallMark
pathwaysDF <- msigdbr(species = "Homo sapiens",category="H")
pathways <- split(as.character(pathwaysDF$gene_symbol), pathwaysDF$gs_name)

fgseaRes <- fgsea(pathways = pathways,   eps = 0.0, stats = ranks, minSize  = 15, maxSize  = 500)

fgsea.out=paste(rnk.file,".fgsea.H.out.txt",sep="")
fgsea.plot.out=paste(rnk.file,".fgsea.H.out.pdf",sep="")

pdf(fgsea.plot.out)
fwrite(fgseaRes, file=fgsea.out, sep="\t", sep2=c("", " ", ""))


#plot
topPathwaysUp <- fgseaRes[ES > 0][head(order(pval), n=20), pathway]
topPathwaysDown <- fgseaRes[ES < 0][head(order(pval), n=20), pathway]
topPathways <- c(topPathwaysUp, rev(topPathwaysDown))
plotGseaTable(pathways[topPathways], ranks, fgseaRes, gseaParam=0.5)


#bar plot
ggplot(fgseaRes %>% as_tibble() %>% arrange(desc(NES)) %>% filter(padj < 0.15) %>%  head(n= 25), aes(reorder(pathway, NES), NES)) +   geom_col(aes(fill= padj)) +  coord_flip() +  labs(x="Hallmark", y="Normalized Enrichment Score",title="Hallmark gene sets NES from GSEA")


dev.off()
#end for hallmark

#for Reactome
pathwaysDF <- msigdbr(species = "Homo sapiens",category="C2",subcategory ="CP:REACTOME")
pathways <- split(as.character(pathwaysDF$gene_symbol), pathwaysDF$gs_name)

fgseaRes <- fgsea(pathways = pathways,   eps = 0.0, stats = ranks, minSize  = 15, maxSize  = 500)
fgsea.out=paste(rnk.file,".fgsea.reactome.out.txt",sep="")
fgsea.plot.out=paste(rnk.file,".fgsea.reactome.out.pdf",sep="")

pdf(fgsea.plot.out)
fwrite(fgseaRes, file=fgsea.out, sep="\t", sep2=c("", " ", ""))

#plot
topPathwaysUp <- fgseaRes[ES > 0][head(order(pval), n=20), pathway]
topPathwaysDown <- fgseaRes[ES < 0][head(order(pval), n=20), pathway]
topPathways <- c(topPathwaysUp, rev(topPathwaysDown))
plotGseaTable(pathways[topPathways], ranks, fgseaRes, gseaParam=0.5)


#bar plot
ggplot(fgseaRes %>% as_tibble() %>% arrange(desc(NES)) %>% filter(padj < 0.15) %>%  head(n= 25), aes(reorder(pathway, NES), NES)) +   geom_col(aes(fill= padj)) +  coord_flip() +  labs(x="Hallmark", y="Normalized Enrichment Score",title="Hallmark gene sets NES from GSEA")


dev.off()
