# ============================================================
# 02_preprocessing.R — Filtrage, normalisation, QC
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

cat("  Chargement des données...\n")

# ── Chargement des données ────────────────────────────────────
counts_raw <- readRDS("data/counts_raw.rds")
pheno_data <- readRDS("data/pheno_data.rds")

# ── Construction de la matrice de counts ─────────────────────
# Adapter selon la structure réelle du fichier GEO
# Ici on suppose : colonne 1 = gene_id, reste = samples

if (is.data.frame(counts_raw)) {
  gene_ids  <- counts_raw[[1]]
  count_mat <- as.matrix(counts_raw[, -1])
  rownames(count_mat) <- gene_ids
} else {
  count_mat <- counts_raw
}

# Assurer des entiers (DESeq2 requiert des counts bruts)
count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

cat(paste0("  Matrice initiale : ", nrow(count_mat),
           " gènes × ", ncol(count_mat), " échantillons\n"))

# ── Définition des groupes expérimentaux ─────────────────────
# À adapter selon les métadonnées réelles du dataset

# Recherche automatique de la colonne condition
condition_col <- pheno_data %>%
  select(where(~ any(grepl("covid|severe|healthy|control|normal|disease",
                            ., ignore.case = TRUE)))) %>%
  names() %>%
  .[1]

if (!is.na(condition_col) && length(condition_col) > 0) {
  condition_raw <- pheno_data[[condition_col]]
} else {
  # Assignation manuelle si détection automatique échoue
  # Modifier ici selon le dataset réel
  cat("  ⚠ Assignation manuelle des groupes (vérifier metadata.csv)\n")
  condition_raw <- rep(c("COVID_severe", "Healthy"), length.out = ncol(count_mat))
}

# Standardisation des labels de condition
condition <- case_when(
  grepl("severe|covid|disease|case", condition_raw, ignore.case = TRUE) ~ "COVID_severe",
  grepl("healthy|control|normal|sain", condition_raw, ignore.case = TRUE) ~ "Healthy",
  TRUE ~ condition_raw
)

# DataFrame des métadonnées pour DESeq2
col_data <- data.frame(
  sample    = colnames(count_mat),
  condition = factor(condition, levels = c("Healthy", "COVID_severe")),
  row.names = colnames(count_mat)
)

cat(paste0("  Groupes : ",
           sum(col_data$condition == "Healthy"), " Sains | ",
           sum(col_data$condition == "COVID_severe"), " COVID sévère\n"))

# ── Filtrage des gènes à faible expression ────────────────────
# Garder uniquement les gènes avec counts > 10 dans au moins 3 échantillons
min_count   <- 10
min_samples <- max(3, floor(ncol(count_mat) * 0.1))

keep <- rowSums(count_mat >= min_count) >= min_samples
count_filtered <- count_mat[keep, ]

cat(paste0("  Filtrage : ", sum(keep), "/", nrow(count_mat),
           " gènes conservés (≥", min_count, " counts dans ≥",
           min_samples, " échantillons)\n"))

# ── Création de l'objet DESeqDataSet ─────────────────────────
dds <- DESeqDataSetFromMatrix(
  countData = count_filtered,
  colData   = col_data,
  design    = ~ condition
)

# ── Normalisation VST pour visualisation ─────────────────────
cat("  Normalisation VST (variance stabilizing transformation)...\n")
vst_data <- vst(dds, blind = TRUE)

# ── PCA — Contrôle qualité ────────────────────────────────────
cat("  Génération du graphique ACP...\n")

pca_data <- plotPCA(vst_data, intgroup = "condition", returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"), 1)

pca_plot <- ggplot(pca_data, aes(PC1, PC2,
                                  color = condition,
                                  label = name)) +
  geom_point(size = 4, alpha = 0.85) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = 15) +
  scale_color_manual(
    values = c("Healthy" = "#2ecc71", "COVID_severe" = "#e74c3c"),
    labels = c("Sain", "COVID-19 Sévère")
  ) +
  labs(
    title    = "ACP — Données RNA-Seq normalisées (VST)",
    subtitle = paste0("Dataset : GSE152418 | ", nrow(count_filtered), " gènes"),
    x        = paste0("PC1 (", pct_var[1], "% variance)"),
    y        = paste0("PC2 (", pct_var[2], "% variance)"),
    color    = "Condition"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave("results/figures/pca_plot.png", pca_plot,
       width = 8, height = 6, dpi = 300)
cat("  ✓ ACP sauvegardée : results/figures/pca_plot.png\n")

# ── Heatmap corrélations inter-échantillons ───────────────────
sample_dists <- dist(t(assay(vst_data)))
dist_matrix  <- as.matrix(sample_dists)

annotation_col <- data.frame(
  Condition = col_data$condition,
  row.names = rownames(dist_matrix)
)
ann_colors <- list(Condition = c(Healthy = "#2ecc71", COVID_severe = "#e74c3c"))

png("results/figures/sample_correlation_heatmap.png",
    width = 900, height = 800, res = 150)
pheatmap(
  dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  col                      = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  annotation_col           = annotation_col,
  annotation_colors        = ann_colors,
  main                     = "Distances inter-échantillons (VST)",
  fontsize                 = 10
)
dev.off()
cat("  ✓ Heatmap corrélations : results/figures/sample_correlation_heatmap.png\n")

# ── Sauvegarde ────────────────────────────────────────────────
saveRDS(dds,      "data/dds.rds")
saveRDS(vst_data, "data/vst_data.rds")
saveRDS(col_data, "data/col_data.rds")

cat(paste0("\n  📊 Preprocessing terminé :\n"))
cat(paste0("     Gènes après filtrage : ", nrow(dds), "\n"))
cat(paste0("     Échantillons analysés : ", ncol(dds), "\n"))
