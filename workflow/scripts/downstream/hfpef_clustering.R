suppressPackageStartupMessages({
  library(data.table)
  library(cluster)
  library(ggplot2)
  library(ggrepel)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

deltas       <- fread(snakemake@input[["per_module"]])
scores       <- fread(snakemake@input[["per_patient"]])
clinical     <- fread(snakemake@input[["clinical"]])

div_wide <- dcast(deltas, patient ~ module, value.var = "delta")
mat_all  <- as.matrix(div_wide[, -1, with = FALSE])
rownames(mat_all) <- div_wide$patient

dt <- merge(scores, clinical[, .(patient, hf_class)], by = "patient")
dt[, hf_class := factor(hf_class, levels = c("Normal", "HFpEF", "HFrEF"))]
hfpef_pats <- dt[hf_class == "HFpEF", patient]
mat_hfpef  <- mat_all[hfpef_pats, , drop = FALSE]
mat_scaled <- if (snakemake@params[["scale"]]) scale(mat_hfpef) else mat_hfpef

set.seed(snakemake@params[["random_seed"]])
km <- kmeans(mat_scaled, centers = snakemake@params[["k"]], nstart = 50)

clust_dt <- data.table(patient = rownames(mat_hfpef),
                       cluster = factor(paste0("HFpEF-", km$cluster)))
clust_dt <- merge(clust_dt, dt[, .(patient, divergence)], by = "patient")

clust_means <- clust_dt[, .(m = mean(divergence)), by = cluster]
if (clust_means[cluster == "HFpEF-1", m] > clust_means[cluster == "HFpEF-2", m]) {
  clust_dt[, cluster := ifelse(cluster == "HFpEF-1", "HFpEF-2", "HFpEF-1")]
  clust_dt[, cluster := factor(cluster)]
}

cluster_cols <- c("HFpEF-1" = "#78909C", "HFpEF-2" = "#7B1FA2")
trait_cols   <- intersect(c("EF", "E_e", "LAVI", "NTproBNP"), colnames(clinical))
clust_with_traits <- merge(clust_dt,
                            clinical[, c("patient", trait_cols), with = FALSE],
                            by = "patient")
fwrite(clust_with_traits, snakemake@output[["clusters"]], sep = "\t")

sil_obj <- silhouette(as.integer(factor(clust_dt$cluster,
                                          levels = c("HFpEF-1", "HFpEF-2"))),
                       dist(mat_scaled))
sil_df  <- as.data.table(sil_obj[,])
sil_df[, patient := clust_dt$patient]
sil_df[, cluster := clust_dt$cluster]
sil_df  <- sil_df[order(cluster, sil_width)]
sil_df[, patient := factor(patient, levels = patient)]

p_sil <- ggplot(sil_df, aes(x = patient, y = sil_width, fill = cluster)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey40") +
  scale_fill_manual(values = cluster_cols, name = "Cluster") +
  annotate("text", x = Inf, y = Inf,
           label = sprintf("Mean silhouette = %.3f", mean(sil_df$sil_width)),
           hjust = 1.1, vjust = 1.4, size = 4, colour = "grey20") +
  labs(x = NULL, y = "Silhouette width",
       title = "HFpEF divergence clusters (k=2)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))
ggsave(snakemake@output[["silhouette"]], p_sil, width = 7, height = 4.5)

pca <- prcomp(mat_all, scale. = TRUE)
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_dt <- data.table(patient = rownames(pca$x),
                     PC1 = pca$x[, 1], PC2 = pca$x[, 2])
pca_dt <- merge(pca_dt, dt[, .(patient, hf_class)], by = "patient")
pca_dt <- merge(pca_dt, clust_dt[, .(patient, cluster)], by = "patient", all.x = TRUE)
pca_dt[, group := as.character(hf_class)]
pca_dt[!is.na(cluster), group := as.character(cluster)]
pca_dt[, group := factor(group, levels = c("Normal", "HFpEF-1", "HFpEF-2", "HFrEF"))]

grp_cols   <- c(Normal = "#2196F3", "HFpEF-1" = "#78909C",
                "HFpEF-2" = "#7B1FA2", HFrEF = "#F44336")
grp_shapes <- c(Normal = 16, "HFpEF-1" = 17, "HFpEF-2" = 17, HFrEF = 16)

p_pca <- ggplot(pca_dt, aes(x = PC1, y = PC2, colour = group, shape = group)) +
  stat_ellipse(data = pca_dt[group == "Normal"],
               aes(x = PC1, y = PC2), type = "t", level = 0.80,
               linetype = "dashed", colour = "#2196F3", inherit.aes = FALSE) +
  stat_ellipse(data = pca_dt[group == "HFrEF"],
               aes(x = PC1, y = PC2), type = "t", level = 0.80,
               linetype = "dashed", colour = "#F44336", inherit.aes = FALSE) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_text_repel(data = pca_dt[group == "HFpEF-2"],
                  aes(label = patient), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = grp_cols, name = "Group") +
  scale_shape_manual(values = grp_shapes, name = "Group") +
  labs(x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
  theme_bw(base_size = 12)
ggsave(snakemake@output[["pca"]], p_pca, width = 9, height = 6)

clust_long <- melt(clust_with_traits, id.vars = c("patient", "cluster"),
                   measure.vars = c("divergence", trait_cols),
                   variable.name = "trait", value.name = "value")
p_traits <- ggplot(clust_long[!is.na(value)],
                    aes(x = cluster, y = value, fill = cluster)) +
  geom_boxplot(width = 0.5, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.8, alpha = 0.7, colour = "grey30") +
  scale_fill_manual(values = cluster_cols) +
  facet_wrap(~ trait, scales = "free_y") +
  labs(x = NULL, y = "Value") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")
ggsave(snakemake@output[["cluster_traits"]], p_traits, width = 11, height = 4)
