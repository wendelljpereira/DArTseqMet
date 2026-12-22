suppressPackageStartupMessages(library(DESeq2))
source(snakemake@input[["io"]])
source(snakemake@input[["groups_script"]])
set.seed(1407)

run_group_models(snakemake, function(counts, condition, fdr, log_fc) {
    samples <- data.frame(condition = condition, row.names = colnames(counts))
    model <- DESeqDataSetFromMatrix(countData = counts, colData = samples, design = ~ condition)
    result <- results(DESeq(model), contrast = c("condition", "ms", "hp"))
    rownames(result)[which(result$padj <= fdr & result$log2FoldChange >= log_fc)]
})
