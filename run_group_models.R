# Shared selection and output for the two statistical models.
run_group_models <- function(job, fit) {
    source(job@input[["min_msp_script"]])
    p <- job@params
    counts <- read_counts(job@input[["counts"]], sep = ",")
    eligible <- read.delim(job@input[["positive"]], colClasses = "character")[[1]]
    counts <- counts[counts$Geneid %in% eligible, , drop = FALSE]
    rownames(counts) <- counts$Geneid
    counts$Geneid <- NULL

    mapping <- strsplit(p[["grouping"]], ",", fixed = TRUE)[[1]]
    columns <- paste0("mapping/", sub("-.*", "", mapping), "_combined.bam")
    groups <- sub("^[^-]+-", "", mapping)
    mspi <- strsplit(p[["mspi"]], ",", fixed = TRUE)[[1]]
    if (!setequal(columns, names(counts))) stop("Count columns do not match Grouping_var.")
    results <- setNames(vector("list", length(unique(groups))), unique(groups))
    for (group in names(results)) {
        # Preserve count table order, even if Grouping_var lists samples differently.
        members <- names(counts) %in% columns[groups == group]
        filtered <- filter_min_msp(counts[, members, drop = FALSE], mspi,
                                   p[["min_msp"]], p[["min_msp_mode"]])
        x <- filtered$counts
        if (!nrow(x)) {
            message("No eligible tags for group '", group, "'.")
            results[[group]] <- character()
            next
        }
        if (any(colSums(x) == 0)) {
            stop("Group '", group, "' has a library with no counts after filtering.")
        }
        condition <- factor(filtered$group, levels = c("hp", "ms"))
        results[[group]] <- tryCatch(
            fit(x, condition, p[["fdr"]], p[["log_fold_change"]]),
            error = function(e) stop("Cannot fit group '", group, "': ", conditionMessage(e))
        )
    }
    write_groups(results, job@output[[1]])
}
