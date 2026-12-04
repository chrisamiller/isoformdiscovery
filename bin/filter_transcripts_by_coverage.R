#!/usr/bin/env Rscript
## takes two arguments:
## 1) the abundance file (merged_fsm_N2_R2_abundance.esp)
## 2) the output file (merged_fsm_N2_R2_abundance.covfilt.esp)
args <- commandArgs(trailingOnly = TRUE)

a = read.table(args[1],sep="\t",header=T,check.names=F)
a.data=a[,4:ncol(a)]
a.meta=a[,1:3]

## has to be present in at least two samples and have at least 5 total reads of support
## or is an ensembl transcript - we're just going to keep all of those
twosamp = apply(a.data, 1, function(x){return((length(which(x>0)) >= 2))})
minreads = rowSums(a.data) >= 5
tokeep = twosamp & minreads | grepl("ENST",a.meta$transcript_ID)

a.meta = a.meta[tokeep,]
a.data = a.data[tokeep,]

print(paste("removing", length(which(!tokeep)), "transcripts that fail coverage metrics"))
print(paste("leaves", length(which(tokeep)), "well-supported transcripts"))
print(paste("    ", length(which(grepl("ESPR",a.meta[tokeep,1]))), "are novel (from ESPRESSO)"))
print(paste("    ", length(which(grepl("ENS",a.meta[tokeep,1]))), "are known (from ENSEMBL)"))
write.table(cbind(a.meta,a.data), args[2], sep="\t", quote=F, row.names=F)
