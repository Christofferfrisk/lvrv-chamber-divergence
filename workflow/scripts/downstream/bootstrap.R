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
dt <- dt[hf_class %in% c("Normal", "HFpEF")]
dt[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF"))]

set.seed(snakemake@params[["random_seed"]])
n_boot <- snakemake@params[["iterations"]]
boot_p <- vapply(seq_len(n_boot), function(i) {
  idx <- sample(nrow(dt), replace = TRUE)
  bd  <- dt[idx]
  if (length(unique(bd$hf_class)) < 2) return(NA_real_)
  tryCatch(t.test(divergence ~ hf_class, data = bd)$p.value,
           error = function(e) NA_real_)
}, numeric(1))
boot_p <- boot_p[!is.na(boot_p)]

out <- data.table(
  n_iter    = length(boot_p),
  median_p  = median(boot_p),
  mean_p    = mean(boot_p),
  pct_sig   = mean(boot_p < 0.05) * 100,
  q025_p    = quantile(boot_p, 0.025),
  q975_p    = quantile(boot_p, 0.975)
)
fwrite(out, snakemake@output[["table"]], sep = "\t")

boot_df <- data.frame(p = boot_p)
p <- ggplot(boot_df, aes(x = p)) +
  geom_histogram(binwidth = 0.05, fill = "#90CAF9", colour = "white") +
  geom_vline(xintercept = 0.05, linetype = "dashed", colour = "red") +
  annotate("text", x = 0.5, y = Inf,
           label = sprintf("Median p = %.3f\n%d%% of resamples p<0.05",
                           median(boot_p), round(100 * mean(boot_p < 0.05))),
           vjust = 1.3, size = 4) +
  labs(x = "Bootstrap p-value (HFpEF vs Normal)", y = "Count",
       title = sprintf("Bootstrap stability (%d resamples)", length(boot_p))) +
  theme_bw(base_size = 12)
ggsave(snakemake@output[["plot"]], p, width = 7, height = 5)
