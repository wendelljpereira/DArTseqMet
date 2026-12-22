# Select rows for testing while preserving all libraries and their original order.
filter_min_msp <- function(counts, mspi_ids, min_msp, mode = "mspi_only") {
    if (!is.character(mode) || length(mode) != 1L || !mode %in% c("mspi_only", "pooled")) {
        stop("min_msp_mode must be 'mspi_only' or 'pooled'.")
    }
    if (!is.numeric(min_msp) || length(min_msp) != 1L || !is.finite(min_msp) || min_msp < 0) {
        stop("min_msp must be a finite, non-negative number.")
    }

    # Match complete BAM names, including any underscores in sample IDs.
    is_mspi <- colnames(counts) %in% paste0("mapping/", mspi_ids, "_combined.bam")
    if (!any(is_mspi) || all(is_mspi)) {
        stop("Each group needs both MspI and HpaII libraries. Check samples_from_ms_insenstive.")
    }

    # HpaII depletion can carry signal. Only the 2022 mode pools it into coverage.
    coverage <- if (mode == "mspi_only") counts[, is_mspi, drop = FALSE] else counts
    keep <- rowMeans(coverage) >= min_msp
    if (anyNA(keep)) {
        stop("Missing counts in the libraries used for min_msp.")
    }
    list(counts = counts[keep, , drop = FALSE], group = ifelse(is_mspi, "ms", "hp"))
}
