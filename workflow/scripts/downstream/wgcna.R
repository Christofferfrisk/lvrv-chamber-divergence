suppressPackageStartupMessages({
  library(WGCNA)
  library(data.table)
})

options(stringsAsFactors = FALSE)
allowWGCNAThreads(snakemake@threads)

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

load(snakemake@input[["vst"]])

chamber         <- snakemake@params[["chamber"]]
soft_power      <- snakemake@params[["soft_power"]]
min_module_size <- snakemake@params[["min_module_size"]]
merge_threshold <- snakemake@params[["merge_threshold"]]
deepsplit       <- snakemake@params[["deepsplit"]]
network_type    <- snakemake@params[["network_type"]]
cor_type        <- snakemake@params[["cor_type"]]
max_block_size  <- snakemake@params[["max_block_size"]]

powers <- c(1:10, seq(12, 30, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers,
                         networkType = network_type, verbose = 2)

pdf(snakemake@output[["sft_plot"]], width = 9, height = 5)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology R^2",
     type = "n", main = chamber)
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = 0.7, col = "red")
abline(h = 0.85, col = "darkgreen")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = chamber)
text(sft$fitIndices[, 1], sft$fitIndices[, 5],
     labels = powers, cex = 0.7, col = "red")
dev.off()

net <- blockwiseModules(
  datExpr,
  power            = soft_power,
  networkType      = network_type,
  TOMType          = network_type,
  corType          = cor_type,
  minModuleSize    = min_module_size,
  mergeCutHeight   = merge_threshold,
  deepSplit        = deepsplit,
  maxBlockSize     = max_block_size,
  numericLabels    = TRUE,
  saveTOMs         = FALSE,
  verbose          = 3
)

moduleColors <- labels2colors(net$colors)
MEs <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs)
geneTree <- net$dendrograms[[1]]

modules_dt <- data.table(gene = colnames(datExpr), module = moduleColors)
fwrite(modules_dt, snakemake@output[["modules"]], sep = "\t")

eigen_dt <- data.table(sample = rownames(MEs), MEs)
fwrite(eigen_dt, snakemake@output[["eigengenes"]], sep = "\t")

pdf(snakemake@output[["dendro"]], width = 12, height = 6)
plotDendroAndColors(geneTree, moduleColors,
                    groupLabels = "Module colors",
                    dendroLabels = FALSE,
                    hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                    main = paste(chamber, "gene dendrogram and module colors"))
dev.off()

save(datExpr, moduleColors, MEs, geneTree, net, sft,
     soft_power, chamber,
     file = snakemake@output[["workspace"]])
