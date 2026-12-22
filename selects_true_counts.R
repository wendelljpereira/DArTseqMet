source(snakemake@input[["io"]])
counts <- read_counts(snakemake@input[["counts"]])
mspi_ids <- strsplit(snakemake@params[["mspi"]], ",", fixed = TRUE)[[1]]
columns <- paste0("mapping/", mspi_ids, "_combined.bam")
if (!length(columns) || !all(columns %in% names(counts))) {
    stop("Missing an MspI library in the corrected counts.")
}
positive <- rowSums(counts[, columns, drop = FALSE] <= 0) == 0L
fwrite(counts[positive, "Geneid", drop = FALSE], snakemake@output[[1]], sep = "\t")
