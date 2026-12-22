# Run from the repository root with Rscript --vanilla tests/test_min_msp.R
source("filter_min_msp.R")

# Interleave libraries so that neither their order nor an ID prefix defines the groups.
ids <- c("leaf_1", "leaf_10", "ms2", "hp2", "ms3", "hp3")
mspi_ids <- c("ms3", "leaf_1", "ms2", "other_tissue")
counts <- as.data.frame(rbind(
    depleted = c(4, 0, 4, 0, 4, 0),
    below    = c(2, 0, 2, 0, 2, 0),
    rescued  = c(2, 4, 2, 4, 2, 4),
    boundary = c(1, 3, 3, 3, 5, 3),
    high     = c(8, 1, 8, 1, 8, 1)
))
names(counts) <- paste0("mapping/", ids, "_combined.bam")

default <- filter_min_msp(counts, mspi_ids, 3)
pooled <- filter_min_msp(counts, mspi_ids, 3, "pooled")
stopifnot(
    identical(default, filter_min_msp(counts, mspi_ids, 3, "mspi_only")),
    identical(default$counts, counts[c("depleted", "boundary", "high"), ]),
    identical(pooled$counts, counts[c("rescued", "boundary", "high"), ]),
    identical(default$group, rep(c("ms", "hp"), 3)),
    identical(pooled$group, default$group)
)

# Every library has equal weight in the pooled mean, even with unequal group sizes.
unequal <- counts["rescued", c(2, 3, 1), drop = FALSE]
stopifnot(
    nrow(filter_min_msp(unequal, mspi_ids, 3, "pooled")$counts) == 0L,
    identical(filter_min_msp(counts, mspi_ids, 8)$counts, counts["high", , drop = FALSE]),
    identical(filter_min_msp(counts, mspi_ids, 9)$counts, counts[FALSE, , drop = FALSE])
)

# A single MspI column must retain its dimensions and the HpaII counts for testing.
one_mspi <- counts[, c(2, 1), drop = FALSE]
stopifnot(identical(
    filter_min_msp(one_mspi, mspi_ids, 3)$counts,
    one_mspi[c("depleted", "high"), , drop = FALSE]
))

expect_error <- function(expr, message) {
    err <- tryCatch(expr, error = identity)
    stopifnot(inherits(err, "error"), grepl(message, conditionMessage(err), fixed = TRUE))
}
expect_error(filter_min_msp(counts, mspi_ids, 3, "typo"), "min_msp_mode")
expect_error(filter_min_msp(counts, mspi_ids, NA_real_), "min_msp")
expect_error(filter_min_msp(counts, "absent", 3), "both MspI and HpaII")
expect_error(filter_min_msp(counts, ids, 3), "both MspI and HpaII")

missing <- counts
missing[1, 1] <- NA_real_
expect_error(filter_min_msp(missing, mspi_ids, 3), "Missing counts")

cat("Minimum-count filter tests passed.\n")
