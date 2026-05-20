suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

scores   <- fread(snakemake@input[["scores"]])
clinical <- fread(snakemake@input[["clinical"]])

dt <- merge(scores, clinical[, .(patient, hf_class)], by = "patient")
dt[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]

tt_hfpef <- t.test(divergence ~ hf_class, data = dt[hf_class %in% c("Normal", "HFpEF")])
tt_hfref <- t.test(divergence ~ hf_class, data = dt[hf_class %in% c("Normal", "HFrEF")])
anova_p  <- summary(aov(divergence ~ hf_class, data = dt))[[1]][["Pr(>F)"]][1]

out <- data.table(
  contrast = c("Normal vs HFpEF", "Normal vs HFrEF", "ANOVA (3-group)"),
  statistic = c(tt_hfpef$statistic, tt_hfref$statistic, NA_real_),
  p_value   = c(tt_hfpef$p.value,   tt_hfref$p.value,   anova_p)
)
fwrite(out, snakemake@output[["test"]], sep = "\t")

hf_cols <- c(Normal = "#2196F3", HFpEF = "#FF9800", HFrEF = "#F44336")
p <- ggplot(dt, aes(x = hf_class, y = divergence, fill = hf_class)) +
  geom_boxplot(width = 0.5, outlier.size = 1.5, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.6, colour = "grey30") +
  scale_fill_manual(values = hf_cols) +
  labs(x = "HF class", y = "Chamber divergence score",
       subtitle = sprintf("ANOVA p=%.3f  |  Normal vs HFpEF p=%.3f  |  Normal vs HFrEF p=%.3f",
                          anova_p, tt_hfpef$p.value, tt_hfref$p.value)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")
ggsave(snakemake@output[["boxplot"]], p, width = 6, height = 5)

per_module_path <- file.path(dirname(snakemake@input[["scores"]]),
                              "per_patient_per_module.tsv")
deltas <- fread(per_module_path)
dt_mod <- merge(deltas, clinical[, .(patient, hf_class)], by = "patient")

mod_stats <- dt_mod[, {
  norm <- delta[hf_class == "Normal"]
  hfp  <- delta[hf_class == "HFpEF"]
  tt   <- if (length(norm) >= 3 & length(hfp) >= 3) t.test(hfp, norm) else list(p.value = 1)
  .(effect = mean(hfp) - mean(norm), p = tt$p.value, bias = unique(bias))
}, by = module]
mod_stats[, sig := ifelse(p < 0.05, "*", "")]
mod_stats[, module := factor(module, levels = module[order(effect)])]

bias_cols <- c("LV-specific" = "#E57373", "RV-specific" = "#64B5F6")
p_lol <- ggplot(mod_stats, aes(x = module, y = effect, colour = bias)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_segment(aes(xend = module, y = 0, yend = effect), linewidth = 1) +
  geom_point(size = 3.5) +
  geom_text(aes(label = sig, y = effect + sign(effect) * 0.02),
            size = 5, colour = "black") +
  scale_colour_manual(values = bias_cols, name = "Chamber bias") +
  coord_flip() +
  labs(x = NULL, y = "Mean divergence difference (HFpEF - Normal)",
       subtitle = "Positive = greater LV-RV separation in HFpEF. * p<0.05") +
  theme_bw(base_size = 11)
ggsave(snakemake@output[["per_module_lollipop"]], p_lol, width = 8, height = 6)
