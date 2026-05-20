suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

scores    <- fread(snakemake@input[["scores"]])
bootstrap <- fread(snakemake@input[["bootstrap"]])
loocv     <- fread(snakemake@input[["loocv"]])
direc     <- fread(snakemake@input[["directionality"]])
clinical  <- fread(snakemake@input[["clinical"]])

loocv[, model := factor(model, levels = c("Clinical only", "Divergence only", "Combined"))]
p_a <- ggplot(loocv, aes(x = model, y = AUC, fill = model)) +
  geom_col(width = 0.5, alpha = 0.85) +
  geom_text(aes(label = sprintf("%.2f", AUC)), vjust = -0.5, size = 4) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  scale_fill_brewer(palette = "Set2") +
  ylim(0, 1) +
  labs(title = "A. LOOCV classification performance",
       x = NULL, y = "AUC") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

boot_text <- sprintf("Bootstrap stability\n\n%d iterations\nMedian p = %.3f\n%.0f%% p<0.05",
                      bootstrap$n_iter, bootstrap$median_p, bootstrap$pct_sig)
p_b <- ggplot() +
  annotate("text", x = 0, y = 0, label = boot_text, size = 5, hjust = 0.5) +
  theme_void() + xlim(-1, 1) + ylim(-1, 1) +
  labs(title = "B. Bootstrap stability summary")

direc[, module := factor(module, levels = module[order(pct_LV)])]
p_c <- ggplot(direc, aes(x = module, y = pct_LV - 50, fill = chamber_bias)) +
  geom_col() +
  scale_fill_manual(values = c("LV-specific" = "#E57373",
                                "RV-specific" = "#64B5F6",
                                "Shared"      = "#81C784"),
                    name = "Chamber bias") +
  coord_flip() +
  scale_y_continuous(breaks = c(-50, 0, 50),
                     labels = c("100% RV", "50/50", "100% LV")) +
  labs(title = "C. Module directional bias", x = NULL, y = NULL) +
  theme_bw(base_size = 9)

dt <- merge(scores, clinical[, .(patient, hf_class)], by = "patient")
dt[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]
hf_cols <- c(Normal = "#2196F3", HFpEF = "#FF9800", HFrEF = "#F44336")
p_d <- ggplot(dt, aes(x = hf_class, y = divergence, fill = hf_class)) +
  geom_boxplot(width = 0.55, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.4, alpha = 0.6, colour = "grey30") +
  scale_fill_manual(values = hf_cols) +
  labs(title = "D. Divergence summary", x = NULL, y = "Divergence score") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

g <- arrangeGrob(p_a, p_b, p_c, p_d, ncol = 2)
ggsave(snakemake@output[[1]], g, width = 12, height = 9)
