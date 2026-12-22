require(ggplot2)
require(DESeq2)
require(plyr)
require(gdata)
require(tidyr)
set.seed(1407)

# save.image("new_deseq2_with_DArTCounts.rda")
# load("new_deseq2_with_DArTCounts.rda")

fdr = as.numeric( snakemake@params[["fdr"]] )
log_fc = as.numeric( snakemake@params[["log_fold_change"]] )
prefix = snakemake@params[["prefix"]]
number_of_tec_rep <- as.numeric( snakemake@params[["number_of_tec_rep"]] )
min_msp = as.numeric(snakemake@params[["min_msp"]])
source(snakemake@input[["min_msp_script"]])
mspi_ids <- strsplit(snakemake@params[["samples_from_ms_insenstive"]], ",", fixed = TRUE)[[1]]

data <- read.table(as.character(snakemake@input[2]),
                   header = T,
                   sep = ",",
                   check.names = F)

marcas <- as.character(data[, 1]) # Selects the names of the sites
prefixo <- as.character(prefix)

## Define the names on each group
Grouping_var <- as.data.frame( strsplit(snakemake@params[["Grouping_var"]], split = ",")[[1]] )
Grouping_var <- tidyr::separate(Grouping_var, col = 1, into = c("sample", "group"), sep = "-" )

groups_names <- unique(Grouping_var$group)

# For each listed groups, find the DNA methylations
for( gn in groups_names ) {
    
    sample_names <- Grouping_var[Grouping_var$group == gn, ]
    sample_names <- paste0("mapping/", unique(sample_names$sample), "_combined.bam")
    
    # Selects the name of the sample and tissue that should be used
    clone <- data[, colnames(data) %in% sample_names, drop = FALSE]
    clone <- as.data.frame(clone, row.names = marcas)
    
    intersect <- read.table(paste(snakemake@input[1]),
                            header = T,
                            quote = "\"",
                            sep = "\t",
                            check.names = F,
                            colClasses = "character")
    
    intersect <- as.character(intersect[, 1])
    
    clone <- clone[rownames(clone) %in% intersect, , drop = FALSE]
    filtered <- filter_min_msp(clone, mspi_ids, min_msp, snakemake@params[["min_msp_mode"]])
    clone <- filtered$counts
    if (nrow(clone) == 0L) {
        stop("No sites remain after filtering group '", gn, "'. Check the input counts and min_msp.")
    }

    # Load the processed data to DEseq2 object
    coldata <- data.frame(condition = as.factor(filtered$group),
                          type = c("single-read",
                                   "single-read",
                                   "single-read",
                                   "single-read",
                                   "single-read",
                                   "single-read"),
                          row.names = paste(colnames(clone)))
    
    data_deseq <- DESeqDataSetFromMatrix(countData = clone,
                                         colData = coldata,
                                         design = ~ condition)
    
    # Determine the reference group
    data_deseq$condition <- relevel(data_deseq$condition, ref = "hp")
    
    # Executes the analysis
    data_deseq <- DESeq(data_deseq)
    
    # Extract the results
    raw_results <- as.data.frame(results(data_deseq))
    
    results_sig <- subset(raw_results, raw_results$padj <= fdr)
    results_sig <- subset(results_sig, results_sig$log2FoldChange >= log_fc)
    
    if ( nrow( results_sig ) == 0 ) {
        
        print("There is no differentialy expressed sites for this sample.")
        
    } else {
        
        marcks_sig <- rownames(results_sig)
        Data_DE <- as.data.frame(marcks_sig)
        
        colnames(Data_DE) <- gn
        
        if ( file.exists( paste( prefixo, "DE_marks.txt", sep = "_" ) ) == "FALSE" ) {
            
            write.table(Data_DE,
                        file = paste(prefixo, "DE_marks.txt", sep = "_"),
                        sep = "\t",
                        quote = F,
                        row.names = F,
                        col.names = T)
            
        } else if ( file.exists( paste( prefixo, "DE_marks.txt", sep = "_" ) ) == "TRUE" ) {
            
            Data_DE_g <- read.table(paste(prefixo, "DE_marks.txt", sep = "_"),
                                    header = T,
                                    sep = "\t")
            
            Data_DE_g <- cbindX(Data_DE_g, Data_DE)
            
            write.table(Data_DE_g,
                        file = paste(prefixo, "DE_marks.txt", sep = "_"),
                        sep = "\t",
                        quote = F,
                        row.names = F,
                        col.names = T)
            
        }
    }
}
