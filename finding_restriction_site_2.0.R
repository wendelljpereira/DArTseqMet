source(snakemake@input[["io"]])
suppressPackageStartupMessages(library(Biostrings))

genome <- readDNAStringSet(snakemake@input[["reference"]])
enzymes <- readDNAStringSet(snakemake@input[["enzymes"]])
# Bowtie2 uses the first whitespace-delimited field of each FASTA header.
names(genome) <- sub("[[:space:]].*$", "", names(genome))
names(enzymes) <- sub("[[:space:]].*$", "", names(enzymes))
if (!length(genome) || any(!nzchar(names(genome))) || anyDuplicated(names(genome))) {
    stop("The reference must have unique, nonempty sequence identifiers.")
}
expected <- c(PstI = "CTGCAG", MspI = "CCGG")
if (anyDuplicated(names(enzymes)) || !setequal(names(enzymes), names(expected)) ||
    !all(as.character(enzymes[names(expected)]) == expected)) {
    stop("Expected restriction FASTA records PstI (CTGCAG) and MspI (CCGG).")
}

# Both motifs are palindromic. Duplicate their BED coordinates for -s clustering.
out <- snakemake@output[[1]]
file.create(out)
for (chr in sort(names(genome), method = "radix")) {
    hits <- lapply(names(enzymes), function(enzyme) {
        matches <- matchPattern(enzymes[[enzyme]], genome[[chr]])
        if (!length(matches)) return(NULL)
        data.frame(chr = chr, start = start(matches) - 1L, end = end(matches),
                   enzyme = enzyme, score = 0L)
    })
    sites <- rbindlist(hits)
    if (!nrow(sites)) next
    sites <- rbind(cbind(sites, strand = "+"), cbind(sites, strand = "-"))
    setorder(sites, start, end, strand)
    fwrite(sites, out, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
}
