suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(sva)
  library(ggplot2)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

counts_dt <- fread(snakemake@input[["counts"]])
samples   <- fread(snakemake@input[["samples"]])
clinical  <- fread(snakemake@input[["clinical"]])

gene_ids <- counts_dt$Geneid
counts   <- as.matrix(counts_dt[, -1, with = FALSE])
rownames(counts) <- gene_ids

coldata <- merge(samples, clinical, by = "patient", all.x = TRUE)
coldata <- coldata[match(colnames(counts), coldata$sample)]
coldata[, chamber  := factor(chamber, levels = c("LV", "RV"))]
coldata[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]
coldata[, batch    := factor(batch)]

keep <- rowSums(counts >= snakemake@params[["min_count"]]) >= snakemake@params[["min_samples"]]
counts <- counts[keep, ]

dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData   = as.data.frame(coldata),
                              design    = as.formula(snakemake@params[["design"]]))
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)

batch_col <- snakemake@params[["batch_column"]]
mod <- model.matrix(~ chamber + hf_class, data = coldata)
vst_corr <- ComBat(dat = vst_mat,
                   batch = coldata[[batch_col]],
                   mod = mod,
                   par.prior = TRUE)

lv_samples <- coldata[chamber == "LV", sample]
rv_samples <- coldata[chamber == "RV", sample]

datExpr <- t(vst_corr[, lv_samples])
clinical_lv <- coldata[chamber == "LV"]
save(datExpr, clinical_lv, file = snakemake@output[["vst_lv"]])

datExpr <- t(vst_corr[, rv_samples])
clinical_rv <- coldata[chamber == "RV"]
save(datExpr, clinical_rv, file = snakemake@output[["vst_rv"]])

pca <- prcomp(t(vst_corr), scale. = TRUE)
pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     chamber = coldata$chamber, batch = coldata$batch)
p <- ggplot(pca_df, aes(PC1, PC2, colour = chamber, shape = batch)) +
  geom_point(size = 3) + theme_bw()
ggsave(snakemake@output[["qc_pca"]], p, width = 7, height = 5)
