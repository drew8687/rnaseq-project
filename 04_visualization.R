# ============================================================
# 04_visualization.R — Figures de l'analyse DEG
# ============================================================
# Volcano plot | MA plot | Heatmap top DEGs | Boxplots
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(EnhancedVolcano)
  library(scales)
})

cat("  Chargement des données...\n")
res_df   <- readRDS("data/res_df.rds")
vst_data <- readRDS("data/vst_data.rds")
col_data <- readRDS("data/col_data.rds")

PADJ_THRESHOLD <- 0.05
LFC_THRESHOLD  <- 1.0

# ── 1. VOLCANO PLOT ───────────────────────────────────────────
cat("  Génération du Volcano plot...\n")

# Labels pour les top gènes les plus extrêmes
top_labels <- res_df %>%
  filter(regulation != "Non significatif") %>%
  arrange(padj) %>%
  slice_head(n = 20) %>%
  pull(gene_symbol)

volcano_colors <- c(
  "Surexprimé"       = "#e74c3c",
  "Sous-exprimé"     = "#3498db",
  "Non significatif" = "#bdc3c7"
)

n_up   <- sum(res_df$regulation == "Surexprimé",   na.rm = TRUE)
n_down <- sum(res_df$regulation == "Sous-exprimé", na.rm = TRUE)

volcano_plot <- ggplot(
  res_df %>% filter(!is.na(padj), !is.na(log2FoldChange)),
  aes(x = log2FoldChange, y = -log10(padj),
      color = regulation, size = regulation)
) +
  geom_point(alpha = 0.6) +
  geom_text_repel(
    data = res_df %>% filter(gene_symbol %in% top_labels),
    aes(label = gene_symbol),
    size = 3, color = "black", fontface = "italic",
    max.overlaps = 20, box.padding = 0.4
  ) +
  geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD),
             linetype = "dashed", color = "grey40", linewidth = 0.7) +
  geom_hline(yintercept = -log10(PADJ_THRESHOLD),
             linetype = "dashed", color = "grey40", linewidth = 0.7) +
  scale_color_manual(
    values = volcano_colors,
    labels = c(
      paste0("Surexprimé (n=", n_up, ")"),
      paste0("Sous-exprimé (n=", n_down, ")"),
      "Non significatif"
    )
  ) +
  scale_size_manual(values = c(2, 2, 0.8), guide = "none") +
  annotate("text", x =  max(res_df$log2FoldChange, na.rm=T) * 0.8,
           y = max(-log10(res_df$padj), na.rm=T) * 0.95,
           label = paste0("↑ COVID: ", n_up),
           color = "#e74c3c", fontface = "bold", size = 4) +
  annotate("text", x =  min(res_df$log2FoldChange, na.rm=T) * 0.8,
           y = max(-log10(res_df$padj), na.rm=T) * 0.95,
           label = paste0("↓ COVID: ", n_down),
           color = "#3498db", fontface = "bold", size = 4) +
  labs(
    title    = "Volcano Plot — Gènes Différentiellement Exprimés",
    subtitle = "COVID-19 Sévère vs Contrôles Sains (GSE152418) | DESeq2 + apeglm",
    x        = expression(log[2]~"Fold Change (COVID vs Sain)"),
    y        = expression(-log[10]~"(padj)"),
    color    = "Expression"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 14),
    plot.subtitle   = element_text(color = "grey50", size = 10),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave("results/figures/volcano_plot.png", volcano_plot,
       width = 10, height = 7, dpi = 300)
cat("  ✓ Volcano plot : results/figures/volcano_plot.png\n")

# ── 2. MA PLOT ────────────────────────────────────────────────
cat("  Génération du MA plot...\n")

ma_plot <- ggplot(
  res_df %>% filter(!is.na(baseMean), !is.na(log2FoldChange)),
  aes(x = log10(baseMean + 1), y = log2FoldChange, color = regulation)
) +
  geom_point(alpha = 0.5, size = 0.8) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed",
             color = "grey40", linewidth = 0.6) +
  scale_color_manual(values = volcano_colors) +
  labs(
    title = "MA Plot — COVID-19 vs Sain",
    x     = expression(log[10]~"(Moyenne d'expression + 1)"),
    y     = expression(log[2]~"Fold Change"),
    color = "Régulation"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank())

ggsave("results/figures/ma_plot.png", ma_plot,
       width = 8, height = 6, dpi = 300)
cat("  ✓ MA plot : results/figures/ma_plot.png\n")

# ── 3. HEATMAP TOP 50 DEGs ────────────────────────────────────
cat("  Génération de la heatmap (top 50 DEGs)...\n")

# Sélection des top 50 DEGs (selon padj)
top50_genes <- res_df %>%
  filter(regulation != "Non significatif") %>%
  slice_min(padj, n = 50) %>%
  pull(gene_symbol)

# Extraire les données VST pour ces gènes
vst_mat <- assay(vst_data)
genes_present <- intersect(top50_genes, rownames(vst_mat))

if (length(genes_present) > 0) {
  heatmap_mat <- vst_mat[genes_present, ]

  # Centrage des données (z-score par gène)
  heatmap_scaled <- t(scale(t(heatmap_mat)))

  # Annotations des colonnes
  annotation_col <- data.frame(
    Condition = col_data$condition,
    row.names = colnames(heatmap_scaled)
  )
  ann_colors <- list(
    Condition = c(Healthy = "#2ecc71", COVID_severe = "#e74c3c")
  )

  png("results/figures/heatmap_top50.png",
      width = 1200, height = 1400, res = 150)
  pheatmap(
    heatmap_scaled,
    annotation_col   = annotation_col,
    annotation_colors = ann_colors,
    color            = colorRampPalette(c("#3498db", "white", "#e74c3c"))(100),
    cluster_rows     = TRUE,
    cluster_cols     = TRUE,
    show_rownames    = TRUE,
    show_colnames    = FALSE,
    fontsize_row     = 8,
    main             = "Heatmap — Top 50 DEGs (z-score VST)\nCOVID-19 Sévère vs Sain",
    border_color     = NA,
    cutree_rows      = 2
  )
  dev.off()
  cat("  ✓ Heatmap : results/figures/heatmap_top50.png\n")
}

# ── 4. BARPLOT résumé DEGs ────────────────────────────────────
cat("  Génération du barplot résumé...\n")

summary_df <- data.frame(
  Direction = c("Surexprimés\n(COVID vs Sain)", "Sous-exprimés\n(COVID vs Sain)"),
  Count     = c(n_up, n_down),
  Color     = c("#e74c3c", "#3498db")
)

barplot_summary <- ggplot(summary_df,
       aes(x = Direction, y = Count, fill = Direction)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = Count), vjust = -0.4, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("#e74c3c", "#3498db")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title    = "Résumé des Gènes Différentiellement Exprimés",
    subtitle = paste0("GSE152418 | padj < ", PADJ_THRESHOLD,
                      " & |log₂FC| > ", LFC_THRESHOLD),
    x = NULL, y = "Nombre de gènes"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 11),
    panel.grid.major.x = element_blank()
  )

ggsave("results/figures/barplot_summary.png", barplot_summary,
       width = 6, height = 5, dpi = 300)
cat("  ✓ Barplot résumé : results/figures/barplot_summary.png\n")

cat("\n  📊 Figures générées :\n")
cat("     - results/figures/pca_plot.png\n")
cat("     - results/figures/volcano_plot.png\n")
cat("     - results/figures/ma_plot.png\n")
cat("     - results/figures/heatmap_top50.png\n")
cat("     - results/figures/barplot_summary.png\n")
cat("     - results/figures/dispersion_plot.png\n")
cat("     - results/figures/sample_correlation_heatmap.png\n")
