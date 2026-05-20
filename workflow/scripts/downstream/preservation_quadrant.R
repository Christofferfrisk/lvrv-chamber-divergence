suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

pres   <- fread(snakemake@input[["preservation"]])
deltas <- fread(snakemake@input[["per_module"]])
spec   <- fread(snakemake@input[["chamber_specific"]])
clin   <- fread(snakemake@input[["clinical"]])

dt <- merge(deltas, clin[, .(patient, hf_class)], by = "patient")

mod_eff <- dt[, {
  hfp <- delta[hf_class == "HFpEF"]
  nor <- delta[hf_class == "Normal"]
  tt  <- if (length(hfp) >= 3 & length(nor) >= 3) t.test(hfp, nor) else list(p.value = 1)
  .(effect = mean(hfp) - mean(nor), p_hfpef = tt$p.value, bias = unique(bias))
}, by = module]

pres_lv <- pres[, .(module, Z_summary, module_size)]
pres_eff <- merge(pres_lv, mod_eff, by = "module")
pres_eff[, sig := ifelse(p_hfpef < 0.05, "p<0.05", "n.s.")]

eff_thresh <- median(abs(pres_eff$effect))
z_thresh   <- 10

pres_eff[, quadrant := fcase(
  Z_summary >= z_thresh & abs(effect) >= eff_thresh, "Preserved + high HFpEF effect",
  Z_summary >= z_thresh & abs(effect) <  eff_thresh, "Preserved + low HFpEF effect",
  Z_summary <  z_thresh & abs(effect) >= eff_thresh, "Not preserved + high HFpEF effect",
  Z_summary <  z_thresh & abs(effect) <  eff_thresh, "Not preserved + low HFpEF effect"
)]
fwrite(pres_eff, snakemake@output[["table"]], sep = "\t")

quad_cols <- c(
  "Preserved + high HFpEF effect"     = "#7B1FA2",
  "Not preserved + high HFpEF effect" = "#E57373",
  "Preserved + low HFpEF effect"      = "#B39DDB",
  "Not preserved + low HFpEF effect"  = "#CFD8DC"
)

p <- ggplot(pres_eff, aes(x = Z_summary, y = abs(effect))) +
  geom_vline(xintercept = z_thresh,   linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = eff_thresh, linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = quadrant, shape = sig, size = module_size), alpha = 0.9) +
  geom_text_repel(aes(label = module, colour = quadrant),
                  size = 3, max.overlaps = 25, show.legend = FALSE) +
  scale_colour_manual(values = quad_cols, name = NULL) +
  scale_shape_manual(values = c("p<0.05" = 16, "n.s." = 1), name = "HFpEF p") +
  scale_size_continuous(range = c(2, 7), name = "Module size") +
  labs(x = "Preservation Z-summary (LV network in RV)",
       y = "|HFpEF divergence effect|") +
  theme_bw(base_size = 11) +
  theme(legend.text = element_text(size = 8))
ggsave(snakemake@output[["plot"]], p, width = 10, height = 7)
