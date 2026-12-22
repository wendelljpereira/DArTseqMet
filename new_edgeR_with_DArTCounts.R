suppressPackageStartupMessages(library(edgeR))
source(snakemake@input[["io"]])
source(snakemake@input[["groups_script"]])
set.seed(1407)

run_group_models(snakemake, function(counts, condition, fdr, log_fc) {
    model <- estimateDisp(DGEList(counts = counts, group = condition))
    test <- exactTest(model, pair = c("hp", "ms"))
    result <- topTags(test, n = Inf)$table
    rownames(result)[which(result$FDR <= fdr & result$logFC >= log_fc)]
})
