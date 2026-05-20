suppressPackageStartupMessages({
  library(WGCNA)
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

allowWGCNAThreads(snakemake@threads)

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

lv_env <- new.env(); load(snakemake@input[["lv"]], envir = lv_env)
rv_env <- new.env(); load(snakemake@input[["rv"]], envir = rv_env)

direction <- snakemake@params[["direction"]]
set.seed(snakemake@params[["random_seed"]])

if (direction == "LV_in_RV") {
  ref_expr <- lv_env$datExpr; ref_colors <- lv_env$moduleColors
  test_expr <- rv_env$datExpr
} else {
  ref_expr <- rv_env$datExpr; ref_colors <- rv_env$moduleColors
  test_expr <- lv_env$datExpr
}

common <- intersect(colnames(ref_expr), colnames(test_expr))
ref_expr  <- ref_expr[, common]
test_expr <- test_expr[, common]
ref_colors <- ref_colors[match(common, colnames(ref_expr))]

multiExpr   <- list(ref = list(data = ref_expr), test = list(data = test_expr))
multiColor  <- list(ref = ref_colors)

mp <- modulePreservation(
  multiExpr, multiColor,
  referenceNetworks = 1,
  nPermutations     = snakemake@params[["n_permutations"]],
  randomSeed        = snakemake@params[["random_seed"]],
  quickCor          = 0,
  verbose           = 3
)

z <- mp$preservation$Z$ref.test
out <- data.table(
  module      = rownames(z),
  Z_summary   = z$Zsummary.pres,
  median_rank = mp$preservation$observed$ref.test$medianRank.pres,
  module_size = mp$preservation$Z$ref.test$moduleSize
)
fwrite(out, snakemake@output[["table"]], sep = "\t")

out_plot <- out[!module %in% c("gold", "grey")]
p <- ggplot(out_plot, aes(x = module_size, y = Z_summary, label = module)) +
  geom_hline(yintercept = c(2, 10), linetype = "dashed", colour = "grey50") +
  geom_point(size = 3, colour = "steelblue") +
  geom_text_repel(size = 3, max.overlaps = 30) +
  scale_x_log10() +
  labs(x = "Module size", y = "Preservation Z-summary",
       title = paste("Module preservation:", direction)) +
  theme_bw(base_size = 11)
ggsave(snakemake@output[["plot"]], p, width = 8, height = 6)
