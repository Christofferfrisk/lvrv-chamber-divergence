suppressPackageStartupMessages({
  library(data.table)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

lv_env <- new.env(); load(snakemake@input[["lv_workspace"]], envir = lv_env)
rv_env <- new.env(); load(snakemake@input[["rv_workspace"]], envir = rv_env)

chamber_spec <- fread(snakemake@input[["chamber_specific"]])
clinical     <- fread(snakemake@input[["clinical"]])

datLV <- lv_env$datExpr
datRV <- rv_env$datExpr
mc    <- lv_env$moduleColors; names(mc) <- colnames(datLV)
common_g <- intersect(colnames(datLV), colnames(datRV))

pat_ids <- sub("_LV$", "", rownames(datLV))
lv_spec <- chamber_spec[chamber_bias == "LV-specific", module]
rv_spec <- chamber_spec[chamber_bias == "RV-specific", module]
spec_all <- c(lv_spec, rv_spec)

min_genes <- snakemake@params[["min_genes"]]

delta_list <- lapply(spec_all, function(mod) {
  genes <- intersect(names(mc)[mc == mod], common_g)
  if (length(genes) < min_genes) return(NULL)
  raw <- rowMeans(datLV[, genes, drop = FALSE]) -
         rowMeans(datRV[, genes, drop = FALSE])
  data.table(
    patient = pat_ids,
    module  = mod,
    bias    = ifelse(mod %in% lv_spec, "LV-specific", "RV-specific"),
    delta   = if (mod %in% lv_spec) raw else -raw
  )
})
deltas    <- rbindlist(delta_list)
div_score <- deltas[, .(divergence = mean(delta)), by = patient]

fwrite(deltas,    snakemake@output[["per_module"]],  sep = "\t")
fwrite(div_score, snakemake@output[["per_patient"]], sep = "\t")
