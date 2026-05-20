suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(gridExtra)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

scores      <- fread(snakemake@input[["scores"]])
per_module  <- fread(snakemake@input[["per_module"]])
sensitivity <- fread(snakemake@input[["sensitivity"]])
quadrant    <- fread(snakemake@input[["quadrant"]])
clinical    <- fread(snakemake@input[["clinical"]])

dt <- merge(scores, clinical[, .(patient, hf_class)], by = "patient")
dt[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]
hf_cols <- c(Normal = "#2196F3", HFpEF = "#FF9800", HFrEF = "#F44336")

tt_p <- t.test(divergence ~ hf_class,
                data = dt[hf_class %in% c("Normal", "HFpEF")])$p.value
tt_r <- t.test(divergence ~ hf_class,
                data = dt[hf_class %in% c("Normal", "HFrEF")])$p.value

p_a <- ggplot(dt, aes(x = hf_class, y = divergence, fill = hf_class)) +
  geom_boxplot(width = 0.55, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.6, colour = "grey30") +
  scale_fill_manual(values = hf_cols) +
  labs(title = "A. Chamber divergence by HF class",
       subtitle = sprintf("Normal vs HFpEF p=%.3f | Normal vs HFrEF p=%.3f",
                           tt_p, tt_r),
       x = NULL, y = "Chamber divergence score") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

sens_p <- sensitivity[contrast == "Normal vs HFpEF", p_value]
p_b <- p_a + labs(title = "B. Sensitivity: Normal-only module selection",
                   subtitle = sprintf("Modules defined on Normal patients only. p=%.3f", sens_p))

dt_mod <- merge(per_module, clinical[, .(patient, hf_class)], by = "patient")
mod_stats <- dt_mod[, {
  hfp <- delta[hf_class == "HFpEF"]; nor <- delta[hf_class == "Normal"]
  tt  <- if (length(hfp) >= 3 & length(nor) >= 3) t.test(hfp, nor) else list(p.value = 1)
  .(effect = mean(hfp) - mean(nor), p = tt$p.value, bias = unique(bias))
}, by = module]
mod_stats[, sig := ifelse(p < 0.05, "*", "")]
mod_stats[, module := factor(module, levels = module[order(effect)])]

p_c <- ggplot(mod_stats, aes(x = module, y = effect, colour = bias)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_segment(aes(xend = module, y = 0, yend = effect), linewidth = 1) +
  geom_point(size = 3) +
  geom_text(aes(label = sig), nudge_y = 0.02, colour = "black", size = 5) +
  scale_colour_manual(values = c("LV-specific" = "#E57373",
                                  "RV-specific" = "#64B5F6")) +
  coord_flip() +
  labs(title = "C. Per-module contribution",
       x = NULL, y = "HFpEF - Normal mean delta") +
  theme_bw(base_size = 10)

quadrant[, sig := ifelse(p_hfpef < 0.05, "p<0.05", "n.s.")]
quad_cols <- c(
  "Preserved + high HFpEF effect"     = "#7B1FA2",
  "Not preserved + high HFpEF effect" = "#E57373",
  "Preserved + low HFpEF effect"      = "#B39DDB",
  "Not preserved + low HFpEF effect"  = "#CFD8DC"
)
p_d <- ggplot(quadrant, aes(x = Z_summary, y = abs(effect))) +
  geom_vline(xintercept = 10, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = median(abs(quadrant$effect)),
             linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = quadrant, shape = sig, size = module_size), alpha = 0.9) +
  geom_text_repel(aes(label = module, colour = quadrant),
                  size = 3, max.overlaps = 25, show.legend = FALSE) +
  scale_colour_manual(values = quad_cols, name = NULL) +
  scale_shape_manual(values = c("p<0.05" = 16, "n.s." = 1), name = "HFpEF p") +
  scale_size_continuous(range = c(2, 6), name = "Module size") +
  labs(title = "D. Module preservation vs HFpEF-vs-Normal effect size",
       x = "Preservation Z-summary", y = "|HFpEF effect|") +
  theme_bw(base_size = 10) +
  theme(legend.text = element_text(size = 7))

g <- arrangeGrob(p_a, p_b, p_c, p_d, ncol = 2)
ggsave(snakemake@output[[1]], g, width = 14, height = 10)
