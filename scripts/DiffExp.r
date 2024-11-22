# DiffExp.r
library(DESeq2)

args <- commandArgs(trailingOnly = TRUE)
input_file <- args[1]
output_file <- args[2]


counts <- read.table(input_file,header=FALSE,sep="\t")
counts <- data.frame(counts)
rownames(counts) <- paste(counts$V1, counts$V2, counts$V3, counts$V6, sep = "_")
counts <- counts[,7:16]
colnames(counts) <- c('EV1', 'EV2', 'EV3', 'EV4', 'EV5', 'WC1', 'WC2', 'WC3', 'WC4', 'WC5')

# Reorder columns in the counts dataframe to switch EV and WC
#counts <- counts[, c("WC1", "WC2", "WC3", "WC4", "WC5", "EV1", "EV2", "EV3", "EV4", "EV5")]

conditions <- c(rep('EV', 5), rep('WC', 5))

dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = data.frame(condition = conditions),
                              design = ~ condition)


dds$condition <- relevel(dds$condition, ref = "WC")

dds <- DESeq(dds)
res <- results(dds)
summary(res)
sum(res$padj < 0.05, na.rm=TRUE)

resOrdered <- res[order(res$pvalue),]
resOrdered <- resOrdered[which(resOrdered$pvalue < 0.05),]

write.table(as.data.frame(resOrdered), file=output_file, sep='\t')
