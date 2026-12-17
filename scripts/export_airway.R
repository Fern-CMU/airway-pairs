# One-time reconstruction of the two plain-text inputs from a verified
# Bioconductor snapshot. Normal analysis uses Python only.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source_file <- args[1L]
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(identical(load(source_file), "airway"))

# These slots are specific to the pinned RData, allowing a base R export
# without downloading an entire Bioconductor environment.
slots <- function(x) attr(x, "listData")
counts <- slots(attr(attr(airway, "assays"), "data"))[[1L]]
genes <- attr(attr(attr(airway, "rowRanges"), "partitioning"), "NAMES")
meta <- attr(airway, "colData")
s <- slots(meta)
stopifnot(identical(dim(counts), c(63677L, 8L)), length(genes) == nrow(counts),
          !anyDuplicated(genes), all(s$albut == "untrt"),
          identical(as.character(s$Run), attr(meta, "rownames")),
          all(table(s$cell, s$dex) == 1L))
colnames(counts) <- as.character(s$Run)
samples <- data.frame(run = s$Run, donor = s$cell, condition = s$dex,
                      geo = s$SampleName)
write_tsv <- function(x, file) {
    write.table(x, file.path(out, file), sep = "\t", row.names = FALSE,
                quote = FALSE, eol = "\n")
}
write_tsv(samples, "samples.tsv")
write_tsv(data.frame(gene = genes, counts), "counts.tsv")
