#!/usr/bin/env Rscript
#takes three args
#input espresso matrix
#input sqanti classification.txt
#output file path
args <- commandArgs(trailingOnly = TRUE)

##read count matrix
counts_raw <- read.table(args[1], header=TRUE, sep="\t",  check.names=FALSE, row.names=1)

meta_cols <- c("transcript_name", "gene_ID")
count_mat  <- as.matrix(counts_raw[, !colnames(counts_raw) %in% meta_cols])

# --- Load transcript lengths (col 4 of final_sqanti.tsv) ---
sqanti <- read.table(args[2], header = TRUE, sep = "\t", stringsAsFactors = FALSE)
tx_lengths <- sqanti$length[match(rownames(count_mat), sqanti$isoform)]

if (any(is.na(tx_lengths))) {
  n_missing <- sum(is.na(tx_lengths))
  warning(sprintf("%d transcripts had no length in final_sqanti.tsv and will be excluded.", n_missing))
  keep <- !is.na(tx_lengths)
  count_mat  <- count_mat[keep, ]
  tx_lengths <- tx_lengths[keep]
}
tx_lengths = as.numeric(tx_lengths)

# --- Convert counts to TPM ---
count_per_len <- count_mat / (tx_lengths)
tpm <- sweep(count_per_len, 2, colSums(count_per_len), "/") * 1e6

# --- Write output ---
mat = cbind(rownames(tpm), counts_raw[,meta_cols], tpm)
names(mat)[1]="transcript_ID"
write.table(mat, file=args[3], sep="\t", quote=FALSE, row.names=FALSE)
