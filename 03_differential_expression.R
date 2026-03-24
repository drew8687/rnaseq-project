# ============================================================
# 03_differential_expression.R — Analyse DESeq2
# ============================================================
# Test de Wald : COVID_severe vs Healthy
# Seuils : padj < 0.05 | |log2FC| > 1
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

cat("  Chargement de l'objet DESeq2...\n")
dds <- readRDS("data/dds.rds")

# ── Estimation des tailles de librairies & dispersions ───────
cat("  Ajustement du modèle DESeq2 (peut prendre quelques minutes)...\n")

dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds)

# Graphique de dispersion
png("results/figures/dispersion_plot.png", width = 800, height = 600, res = 150)
plotDispEsts(dds, main = "Estimation des dispersions (DESeq2)")
dev.off()
cat("  ✓ Graphique dispersions : results/figures/dispersion_plot.png\n")

# ── Test de Wald ──────────────────────────────────────────────
cat("  Test de Wald : COVID_severe vs Healthy...\n")
dds <- nbinomWaldTest(dds)

# Extraction des résultats
res <- results(
  dds,
  contrast  = c("condition", "COVID_severe", "Healthy"),
  alpha     = 0.05,
  pAdjustMethod = "BH"   # Benjamini-Hochberg (FDR)
)

cat("  ✓ Test terminé\n")
cat(summary(res))

# ── Shrinkage log2FC (recommandé pour la visualisation) ───────
cat("  Application du shrinkage apeglm...\n")
res_shrunk <- lfcShrink(
  dds,
  coef   = "condition_COVID_severe_vs_Healthy",
  type   = "apeglm"
)

# ── Conversion en data.frame ──────────────────────────────────
res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("gene_id") %>%
  arrange(padj) %>%
  filter(!is.na(padj))

# ── Annotation des symboles de gènes (si Ensembl IDs) ─────────
# Vérification du format des IDs
if (grepl("^ENSG", res_df$gene_id[1])) {
  cat("  Annotation Ensembl → symboles officiels...\n")
  gene_symbols <- mapIds(
    org.Hs.eg.db,
    keys    = res_df$gene_id,
    column  = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  gene_names <- mapIds(
    org.Hs.eg.db,
    keys    = res_df$gene_id,
    column  = "GENENAME",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  res_df <- res_df %>%
    mutate(
      gene_symbol = gene_symbols[gene_id],
      gene_name   = gene_names[gene_id]
    )
} else {
  # Supposer que gene_id est déjà le symbole
  res_df <- res_df %>%
    mutate(gene_symbol = gene_id, gene_name = NA)
}

# ── Classification des gènes ──────────────────────────────────
PADJ_THRESHOLD <- 0.05
LFC_THRESHOLD  <- 1.0

res_df <- res_df %>%
  mutate(
    regulation = case_when(
      padj < PADJ_THRESHOLD & log2FoldChange >  LFC_THRESHOLD ~ "Surexprimé",
      padj < PADJ_THRESHOLD & log2FoldChange < -LFC_THRESHOLD ~ "Sous-exprimé",
      TRUE                                                     ~ "Non significatif"
    ),
    regulation = factor(regulation,
                        levels = c("Surexprimé", "Sous-exprimé", "Non significatif"))
  )

# ── Statistiques des DEGs ─────────────────────────────────────
degs_up   <- sum(res_df$regulation == "Surexprimé",   na.rm = TRUE)
degs_down <- sum(res_df$regulation == "Sous-exprimé", na.rm = TRUE)
degs_ns   <- sum(res_df$regulation == "Non significatif", na.rm = TRUE)

cat("\n  ═══════════════════════════════════════\n")
cat("  📊 Résultats DESeq2 — COVID vs Sain\n")
cat("  ═══════════════════════════════════════\n")
cat(paste0("  Gènes testés          : ", nrow(res_df), "\n"))
cat(paste0("  Surexprimés (COVID)   : ", degs_up, "\n"))
cat(paste0("  Sous-exprimés (COVID) : ", degs_down, "\n"))
cat(paste0("  Total DEGs signif.    : ", degs_up + degs_down, "\n"))
cat(paste0("  (seuils : padj < ", PADJ_THRESHOLD, " & |log2FC| > ", LFC_THRESHOLD, ")\n"))
cat("  ═══════════════════════════════════════\n")

# ── Export des résultats ──────────────────────────────────────
# Tous les gènes
write_csv(res_df, "results/tables/DEGs_all.csv")
cat("  ✓ Tous les résultats : results/tables/DEGs_all.csv\n")

# DEGs significatifs seulement
degs_sig <- res_df %>%
  filter(regulation != "Non significatif") %>%
  arrange(padj)

write_csv(degs_sig, "results/tables/DEGs_significant.csv")
cat(paste0("  ✓ DEGs significatifs (", nrow(degs_sig),
           " gènes) : results/tables/DEGs_significant.csv\n"))

# Top 20 surexprimés / sous-exprimés
top20_up <- res_df %>%
  filter(regulation == "Surexprimé") %>%
  slice_max(log2FoldChange, n = 20)

top20_down <- res_df %>%
  filter(regulation == "Sous-exprimé") %>%
  slice_min(log2FoldChange, n = 20)

write_csv(top20_up,   "results/tables/top20_upregulated.csv")
write_csv(top20_down, "results/tables/top20_downregulated.csv")

# ── Sauvegarde des objets R ───────────────────────────────────
saveRDS(dds,    "data/dds_fitted.rds")
saveRDS(res_df, "data/res_df.rds")
saveRDS(degs_sig, "data/degs_significant.rds")

cat("\n  Top 10 gènes les plus surexprimés :\n")
top20_up %>%
  select(gene_symbol, log2FoldChange, padj) %>%
  head(10) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  print()

cat("\n  Top 10 gènes les plus sous-exprimés :\n")
top20_down %>%
  select(gene_symbol, log2FoldChange, padj) %>%
  head(10) %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  print()
