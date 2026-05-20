suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

counts_dt <- fread(snakemake@input[["counts"]])
samples   <- fread(snakemake@input[["samples"]])

gene_ids <- counts_dt$Geneid
counts   <- as.matrix(counts_dt[, -1, with = FALSE])
rownames(counts) <- gene_ids
counts <- counts[, samples$sample]

coldata <- samples[match(colnames(counts), samples$sample)]
coldata[, chamber := factor(chamber, levels = c("RV", "LV"))]
coldata[, batch   := factor(batch)]

dds <- DESeqDataSetFromMatrix(counts, colData = as.data.frame(coldata),
                              design = ~ batch + chamber)
dds <- DESeq(dds, parallel = snakemake@threads > 1)
res <- results(dds, contrast = c("chamber", "LV", "RV"),
               alpha = snakemake@params[["alpha"]])

alpha   <- snakemake@params[["alpha"]]
log2fc  <- snakemake@params[["log2fc"]]

out <- data.table(
  gene           = rownames(res),
  baseMean       = res$baseMean,
  log2FoldChange = res$log2FoldChange,
  lfcSE          = res$lfcSE,
  stat           = res$stat,
  pvalue         = res$pvalue,
  padj           = res$padj
)
out[, Significant := !is.na(padj) & padj < alpha & abs(log2FoldChange) >= log2fc]
out[, Direction := fifelse(log2FoldChange > 0, "Up_in_LV", "Up_in_RV")]
fwrite(out, snakemake@output[["degs"]], sep = "\t")

p_ma <- ggplot(out, aes(x = log10(baseMean + 1), y = log2FoldChange,
                        colour = Significant)) +
  geom_point(alpha = 0.4, size = 0.6) +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E57373")) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(x = "log10(baseMean + 1)", y = "log2 fold change (LV vs RV)") +
  theme_bw(base_size = 11)
ggsave(snakemake@output[["ma_plot"]], p_ma, width = 7, height = 5)

p_vol <- ggplot(out[!is.na(padj)], aes(x = log2FoldChange,
                                         y = -log10(padj),
                                         colour = Significant)) +
  geom_point(alpha = 0.5, size = 0.6) +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E57373")) +
  geom_vline(xintercept = c(-log2fc, log2fc), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40") +
  labs(x = "log2 fold change (LV vs RV)", y = "-log10 adjusted p-value") +
  theme_bw(base_size = 11)
ggsave(snakemake@output[["volcano"]], p_vol, width = 7, height = 6)
