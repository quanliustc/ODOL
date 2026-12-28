#########################################################################
# Author: Li Quan (leequan@gmail.com)
# Last Change:.
# Description: R scripts for  RNAseq batch correction
#########################################################################
library(sva)
#R/4.1.0
#first file,  expression file as sample in the column and gene in the row, the first name should be as Gene, sep=" "
#second batch file as sample in the row and batch in the column as batch, sep=" "

args = commandArgs(trailingOnly=TRUE)
exp_file= args[1]
batch_file= args[2]

#begin  sva
group=read.table(file=batch_file, sep=" ", header=T,row.names=1,check.names = F)
batch=group$batch

exp=read.table(file=exp_file,sep=" ", header=T,row.names=1,check.names = F)
raw.data=as.matrix(exp)

adjusted <- ComBat_seq(raw.data, batch,full_mod = TRUE,  shrink = FALSE,  shrink.disp = FALSE)

file_out=paste(exp_file,".combat",sep="")

write.table(adjusted, file_out,sep=" ")
