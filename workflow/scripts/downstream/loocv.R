suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

scores   <- fread(snakemake@input[["scores"]])
clinical <- fread(snakemake@input[["clinical"]])

dt <- merge(scores, clinical[, .(patient, hf_class, EF, E_e)], by = "patient")
dt <- dt[hf_class %in% c("Normal", "HFpEF") & !is.na(E_e)]
dt[, is_hfpef   := as.integer(hf_class == "HFpEF")]
dt[, div_scaled := as.numeric(scale(divergence))]
dt[, ef_scaled  := as.numeric(scale(EF))]
dt[, ee_scaled  := as.numeric(scale(E_e))]

n <- nrow(dt)
loocv_clin <- numeric(n); loocv_div <- numeric(n); loocv_both <- numeric(n)
for (i in seq_len(n)) {
  tr <- dt[-i]; te <- dt[i]
  m_c <- glm(is_hfpef ~ ef_scaled + ee_scaled,                  data = tr, family = binomial)
  m_d <- glm(is_hfpef ~ div_scaled,                             data = tr, family = binomial)
  m_b <- glm(is_hfpef ~ div_scaled + ef_scaled + ee_scaled,     data = tr, family = binomial)
  loocv_clin[i] <- predict(m_c, newdata = te, type = "response")
  loocv_div[i]  <- predict(m_d, newdata = te, type = "response")
  loocv_both[i] <- predict(m_b, newdata = te, type = "response")
}

auc_fn <- function(probs, labels) {
  ord <- order(probs, decreasing = TRUE)
  n_pos <- sum(labels); n_neg <- length(labels) - n_pos
  tp <- cumsum(labels[ord]); fp <- cumsum(!labels[ord])
  sum(diff(c(0, fp / n_neg)) * (c(0, tp[-length(tp)] / n_pos) + tp / n_pos) / 2)
}
auc_c <- auc_fn(loocv_clin, dt$is_hfpef)
auc_d <- auc_fn(loocv_div,  dt$is_hfpef)
auc_b <- auc_fn(loocv_both, dt$is_hfpef)

out <- data.table(model = c("Clinical only", "Divergence only", "Combined"),
                   AUC = c(auc_c, auc_d, auc_b),
                   n   = n)
fwrite(out, snakemake@output[["table"]], sep = "\t")

loo_df <- data.table(
  prob  = c(loocv_clin, loocv_div, loocv_both),
  label = rep(dt$is_hfpef, 3),
  model = rep(c(sprintf("Clinical only\nAUC=%.2f", auc_c),
                sprintf("Divergence only\nAUC=%.2f", auc_d),
                sprintf("Combined\nAUC=%.2f", auc_b)), each = n)
)
loo_df[, model := factor(model, levels = unique(model))]

p <- ggplot(loo_df, aes(x = prob, fill = factor(label))) +
  geom_histogram(binwidth = 0.1, position = "identity", alpha = 0.7) +
  scale_fill_manual(values = c("0" = "#2196F3", "1" = "#FF9800"),
                    labels = c("Normal", "HFpEF"), name = "True class") +
  facet_wrap(~ model, ncol = 3) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40") +
  labs(x = "LOOCV predicted P(HFpEF)", y = "Count") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(size = 9, face = "bold"),
        legend.position = "bottom")
ggsave(snakemake@output[["plot"]], p, width = 10, height = 4.5)
