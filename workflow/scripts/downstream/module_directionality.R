suppressPackageStartupMessages({
  library(data.table)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

degs    <- fread(snakemake@input[["degs"]])
modules <- fread(snakemake@input[["lv_modules"]])

sig <- degs[Significant == TRUE]
sig <- merge(sig, modules, by = "gene")
sig <- sig[module != "grey"]

dir_pct  <- snakemake@params[["directional_pct"]]
min_degs <- snakemake@params[["min_degs"]]

summary_dt <- sig[, .(
  n_DEGs    = .N,
  n_up_LV   = sum(Direction == "Up_in_LV"),
  n_up_RV   = sum(Direction == "Up_in_RV"),
  pct_LV    = 100 * sum(Direction == "Up_in_LV") / .N,
  pct_RV    = 100 * sum(Direction == "Up_in_RV") / .N
), by = module]

summary_dt[, chamber_bias := fcase(
  pct_LV >= dir_pct & n_DEGs >= min_degs, "LV-specific",
  pct_RV >= dir_pct & n_DEGs >= min_degs, "RV-specific",
  default = "Shared"
)]

fwrite(summary_dt, snakemake@output[["directionality"]], sep = "\t")

chamber_specific <- summary_dt[chamber_bias %in% c("LV-specific", "RV-specific")]
fwrite(chamber_specific, snakemake@output[["chamber_specific"]], sep = "\t")
