suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

samples <- fread(snakemake@input[["samples"]])
clin    <- fread(snakemake@input[["clinical"]])
direc   <- fread(snakemake@input[["directionality"]])

hf_cols <- c(Normal = "#2196F3", HFpEF = "#FF9800", HFrEF = "#F44336")

cohort_dt <- merge(unique(samples[, .(patient)]),
                    clin[, .(patient, hf_class)], by = "patient")
cohort_dt[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]
p_b <- ggplot(cohort_dt, aes(x = hf_class, fill = hf_class)) +
  geom_bar(width = 0.6) +
  scale_fill_manual(values = hf_cols) +
  labs(x = NULL, y = "Patients", title = "B. Cohort composition") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

direc[, module := factor(module, levels = module[order(pct_LV)])]
p_c <- ggplot(direc, aes(x = module, y = pct_LV - 50, fill = chamber_bias)) +
  geom_col() +
  geom_hline(yintercept = c(-45, 45), linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c("LV-specific" = "#E57373",
                                "RV-specific" = "#64B5F6",
                                "Shared"      = "#81C784"),
                    name = "Chamber bias") +
  coord_flip() +
  scale_y_continuous(breaks = c(-50, -25, 0, 25, 50),
                     labels = c("100% RV", "75% RV", "50/50", "75% LV", "100% LV")) +
  labs(x = NULL, y = "DEG directional bias",
       title = "C. Module-level directional bias") +
  theme_bw(base_size = 10)

design_text <- "A. Study design\n\n40 patients undergoing CABG\nPaired LV + RV biopsies\nWGCNA + chamber divergence"
p_a <- ggplot() +
  annotate("text", x = 0, y = 0, label = design_text, size = 5, hjust = 0.5) +
  theme_void() +
  xlim(-1, 1) + ylim(-1, 1)

g <- arrangeGrob(p_a, p_b, p_c, ncol = 3, widths = c(1, 1, 1.4))
ggsave(snakemake@output[[1]], g, width = 14, height = 5,
       dpi = snakemake@params[["dpi"]])
