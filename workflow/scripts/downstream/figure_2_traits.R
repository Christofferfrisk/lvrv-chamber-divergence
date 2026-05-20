suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
  library(WGCNA)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

lv_env <- new.env(); load(snakemake@input[["lv_workspace"]], envir = lv_env)
rv_env <- new.env(); load(snakemake@input[["rv_workspace"]], envir = rv_env)
clin   <- fread(snakemake@input[["clinical"]])

traits <- intersect(c("EF", "E_e", "LAVI", "NTproBNP"), colnames(clin))

mod_trait_heatmap <- function(MEs, clin, traits, label) {
  pat <- sub("_LV$|_RV$", "", rownames(MEs))
  trait_mat <- clin[match(pat, clin$patient), traits, with = FALSE]
  cor_mat <- cor(MEs, trait_mat, use = "pairwise.complete.obs")
  cor_dt <- as.data.table(cor_mat, keep.rownames = "module")
  cor_long <- melt(cor_dt, id.vars = "module", variable.name = "trait",
                    value.name = "r")
  ggplot(cor_long, aes(x = trait, y = module, fill = r)) +
    geom_tile() +
    scale_fill_gradient2(low = "#64B5F6", mid = "white", high = "#E57373",
                          midpoint = 0, limits = c(-1, 1)) +
    labs(title = label, x = NULL, y = NULL) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

p_a <- mod_trait_heatmap(lv_env$MEs, clin, traits, "A. LV module-trait correlations")
p_b <- mod_trait_heatmap(rv_env$MEs, clin, traits, "B. RV module-trait correlations")

g <- arrangeGrob(p_a, p_b, ncol = 2)
ggsave(snakemake@output[[1]], g, width = 12, height = 6)
