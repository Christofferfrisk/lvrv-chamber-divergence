suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

lv_env <- new.env(); load(snakemake@input[["lv_workspace"]], envir = lv_env)
rv_env <- new.env(); load(snakemake@input[["rv_workspace"]], envir = rv_env)
clinical <- fread(snakemake@input[["clinical"]])

mc <- lv_env$moduleColors; names(mc) <- colnames(lv_env$datExpr)
common_g <- intersect(colnames(lv_env$datExpr), colnames(rv_env$datExpr))
pat_ids  <- sub("_LV$", "", rownames(lv_env$datExpr))

clinical[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]
normal_pats <- clinical[hf_class == "Normal", patient]

lv_n <- lv_env$datExpr[paste0(normal_pats, "_LV"), common_g]
rv_n <- rv_env$datExpr[paste0(normal_pats, "_RV"), common_g]
diff_mat <- lv_n - rv_n
pvals <- apply(diff_mat, 2, function(d) {
  if (sd(d) == 0) return(1)
  t.test(d)$p.value
})

deg_n <- data.table(
  gene  = common_g,
  delta = colMeans(lv_n) - colMeans(rv_n),
  p     = pvals
)
deg_n[, padj := p.adjust(p, method = "BH")]
deg_n[, Significant := padj < 0.05]
deg_n[, Direction   := ifelse(delta > 0, "Up_in_LV", "Up_in_RV")]
deg_n[, module := mc[gene]]

dir_pct  <- snakemake@params[["directional_pct"]]
min_degs <- snakemake@params[["min_degs"]]

dir_n <- deg_n[Significant & !is.na(module) & module != "grey",
                .(n_total = .N,
                  pct_LV  = 100 * sum(Direction == "Up_in_LV") / .N,
                  pct_RV  = 100 * sum(Direction == "Up_in_RV") / .N),
                by = module]
lv_spec_n <- dir_n[pct_LV >= dir_pct & n_total >= min_degs, module]
rv_spec_n <- dir_n[pct_RV >= dir_pct & n_total >= min_degs, module]
spec_all_n <- c(lv_spec_n, rv_spec_n)

delta_list <- lapply(spec_all_n, function(mod) {
  genes <- intersect(names(mc)[mc == mod], common_g)
  if (length(genes) < 3) return(NULL)
  raw <- rowMeans(lv_env$datExpr[, genes, drop = FALSE]) -
         rowMeans(rv_env$datExpr[, genes, drop = FALSE])
  data.table(patient = pat_ids, module = mod,
             delta = if (mod %in% lv_spec_n) raw else -raw)
})
ds_n <- rbindlist(delta_list)[, .(divergence = mean(delta)), by = patient]
ds_n <- merge(ds_n, clinical[, .(patient, hf_class)], by = "patient")

tt_hfpef <- t.test(divergence ~ hf_class, data = ds_n[hf_class %in% c("Normal", "HFpEF")])
tt_hfref <- t.test(divergence ~ hf_class, data = ds_n[hf_class %in% c("Normal", "HFrEF")])

out <- data.table(
  contrast  = c("Normal vs HFpEF", "Normal vs HFrEF"),
  p_value   = c(tt_hfpef$p.value, tt_hfref$p.value),
  modules_used = length(spec_all_n),
  modules_list = paste(spec_all_n, collapse = ",")
)
fwrite(out, snakemake@output[["table"]], sep = "\t")

hf_cols <- c(Normal = "#2196F3", HFpEF = "#FF9800", HFrEF = "#F44336")
p <- ggplot(ds_n, aes(x = hf_class, y = divergence, fill = hf_class)) +
  geom_boxplot(width = 0.5, outlier.size = 1.5, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.6, colour = "grey30") +
  scale_fill_manual(values = hf_cols) +
  labs(x = "HF class", y = "Chamber divergence score",
       subtitle = sprintf("Normal-only module selection. Normal vs HFpEF p=%.3f",
                           tt_hfpef$p.value)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")
ggsave(snakemake@output[["plot"]], p, width = 6, height = 5)

scores_orig <- fread(file.path(dirname(snakemake@input[["clinical"]]),
                                "..", "results", "divergence",
                                "per_patient_score.tsv"))
if (file.exists(scores_orig)) {
  cmp <- merge(ds_n[, .(patient, div_normal = divergence, hf_class)],
                scores_orig[, .(patient, div_original = divergence)],
                by = "patient")
  r_val <- cor(cmp$div_normal, cmp$div_original)
  p_cor <- ggplot(cmp, aes(x = div_original, y = div_normal, colour = hf_class)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(size = 3, alpha = 0.85) +
    scale_colour_manual(values = hf_cols, name = "HF class") +
    annotate("text", x = Inf, y = -Inf,
             label = sprintf("Pearson r = %.3f", r_val),
             hjust = 1.1, vjust = -0.5, size = 4) +
    labs(x = "Original divergence (all-patient modules)",
         y = "Sensitivity divergence (Normal-only modules)") +
    theme_bw(base_size = 12)
  ggsave(snakemake@output[["correlation"]], p_cor, width = 7, height = 5)
}
