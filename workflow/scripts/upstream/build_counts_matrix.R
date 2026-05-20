suppressPackageStartupMessages({
  library(data.table)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

raw <- fread(snakemake@input[["counts"]], skip = 1)
samples <- fread(snakemake@input[["samples"]])

count_cols <- setdiff(colnames(raw), c("Geneid", "Chr", "Start", "End", "Strand", "Length"))
sample_names <- sub("results/align/", "", count_cols)
sample_names <- sub("/Aligned\\.sortedByCoord\\.out\\.bam$", "", sample_names)
setnames(raw, count_cols, sample_names)

ordered_samples <- samples$sample
ordered_samples <- ordered_samples[ordered_samples %in% colnames(raw)]

mat <- raw[, c("Geneid", ordered_samples), with = FALSE]
fwrite(mat, snakemake@output[["matrix"]], sep = "\t")
