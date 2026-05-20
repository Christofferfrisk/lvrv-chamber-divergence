suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(gridExtra)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

clusters   <- fread(snakemake@input[["clusters"]])
per_module <- fread(snakemake@input[["per_module"]])
clinical   <- fread(snakemake@input[["clinical"]])

cluster_cols <- c("HFpEF-1" = "#78909C", "HFpEF-2" = "#7B1FA2")

div_wide <- dcast(per_module, patient ~ module, value.var = "delta")
mat_all  <- as.matrix(div_wide[, -1, with = FALSE])
rownames(mat_all) <- div_wide$patient

pca <- prcomp(mat_all, scale. = TRUE)
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_dt <- data.table(patient = rownames(pca$x),
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2])
pca_dt <- merge(pca_dt, clinical[, .(patient, hf_class)], by = "patient")
pca_dt <- merge(pca_dt, clusters[, .(patient, cluster)], by = "patient", all.x = TRUE)
pca_dt[, group := as.character(hf_class)]
pca_dt[!is.na(cluster), group := as.character(cluster)]
pca_dt[, group := factor(group, levels = c("Normal", "HFpEF-1", "HFpEF-2", "HFrEF"))]

grp_cols <- c(Normal = "#2196F3", "HFpEF-1" = "#78909C",
              "HFpEF-2" = "#7B1FA2", HFrEF = "#F44336")
grp_shapes <- c(Normal = 16, "HFpEF-1" = 17, "HFpEF-2" = 17, HFrEF = 16)

p_a <- ggplot(pca_dt, aes(x = PC1, y = PC2, colour = group, shape = group)) +
  geom_point(size = 3, alpha = 0.9) +
  scale_colour_manual(values = grp_cols, name = "Group") +
  scale_shape_manual(values = grp_shapes, name = "Group") +
  labs(title = "A. PCA of divergence profiles",
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
  theme_bw(base_size = 11)

hfpef_pats <- clusters$patient
mat_hfpef  <- per_module[patient %in% hfpef_pats]
mat_hfpef  <- merge(mat_hfpef, clusters[, .(patient, cluster)], by = "patient")
pat_order  <- clusters[order(cluster, divergence), patient]
mat_hfpef[, patient := factor(patient, levels = pat_order)]

p_b <- ggplot(mat_hfpef, aes(x = patient, y = module, fill = delta)) +
  geom_tile() +
  scale_fill_gradient2(low = "#64B5F6", mid = "white", high = "#E57373",
                       midpoint = 0, name = "Delta") +
  facet_grid(bias ~ ., scales = "free_y", space = "free_y") +
  labs(title = "B. Per-module divergence by HFpEF patient",
       x = "HFpEF patient", y = NULL) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

trait_cols <- intersect(c("divergence", "EF", "E_e", "LAVI", "NTproBNP"),
                         colnames(clusters))
clust_long <- melt(clusters[, c("patient", "cluster", trait_cols), with = FALSE],
                    id.vars = c("patient", "cluster"),
                    variable.name = "trait", value.name = "value")
p_c <- ggplot(clust_long[!is.na(value)],
               aes(x = cluster, y = value, fill = cluster)) +
  geom_boxplot(width = 0.5, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.7, colour = "grey30") +
  scale_fill_manual(values = cluster_cols) +
  facet_wrap(~ trait, scales = "free_y", ncol = 5) +
  labs(title = "C. Cluster clinical traits", x = NULL, y = "Value") +
  theme_bw(base_size = 9) +
  theme(legend.position = "none")

g <- arrangeGrob(arrangeGrob(p_a, p_b, ncol = 2), p_c, ncol = 1, heights = c(2, 1))
ggsave(snakemake@output[[1]], g, width = 13, height = 11)
