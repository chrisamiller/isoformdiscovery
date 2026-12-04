#!/usr/bin/env Rscript
##takes two args
##input espresso counts matrix (merged_fsm_N2_R2_abundance.esp)
##output file path (merged_fsm_N2_R2_abundance.cpm.tsv)
args <- commandArgs(trailingOnly = TRUE)

library(edgeR)

a = read.table(args[1],sep="\t",header=T,check.names=F)
a.meta=a[,1:3]
a.data=a[,4:ncol(a)]
y <- DGEList(counts=a.data);
y <- calcNormFactors(y);
counts.cpm <- cpm(y, normalized.lib.sizes=TRUE)
write.table(cbind(a.meta,counts.cpm),file=args[2], sep="\t",row.names=F,quote=F)
