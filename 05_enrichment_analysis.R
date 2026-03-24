# ============================================================
# 05_enrichment_analysis.R — GO & KEGG Enrichment
# ============================================================
# Analyse fonctionnelle des DEGs via clusterProfiler
# Termes GO (BP) et voies métaboliques KEGG
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(tidyverse)
  library(ggplot2)
  library(RColorBrewer)
})

cat("  Chargement des DEGs...\n")
degs_sig <- readRDS("data/degs_significant.rds")
res_df   <- readRDS("data/res_df.rds")

# ── Conversion en Entrez IDs ──────────────────────────────────
# clusterProfiler nécessite des Entrez Gene IDs

# Détection du type d'identifiant
is_ensembl <- grepl("^ENSG", degs_sig$gene_id[1])

if (is_ensembl) {
  gene_universe_entrez <- bitr(
    res_df$gene_id,
    fromType = "ENSEMBL",
    toType   = c("ENTREZID", "SYMBOL"),
    OrgDb    = org.Hs.eg.db
  )
  deg_entrez <- bitr(
    degs_sig$gene_id,
    fromType = "ENSEMBL",
    toType   = c("ENTREZID", "SYMBOL"),
    OrgDb    = org.Hs.eg.db
  )
} else {
  gene_universe_entrez <- bitr(
    res_df$gene_symbol,
    fromType = "SYMBOL",
    toType   = c("ENTREZID", "SYMBOL"),
    OrgDb    = org.Hs.eg.db
  )
  deg_entrez <- bitr(
    degs_sig$gene_symbol,
    fromType = "SYMBOL",
    toType   = c("ENTREZID", "SYMBOL"),
    OrgDb    = org.Hs.eg.db
  )
}

cat(paste0("  DEGs convertis : ", nrow(deg_entrez), " / ",
           nrow(degs_sig), " gènes\n"))

# Vecteur des Entrez IDs
deg_ids      <- unique(deg_entrez$ENTREZID)
universe_ids <- unique(gene_universe_entrez$ENTREZID)

# ── Gene Ontology (Biological Process) ───────────────────────
cat("  Enrichissement Gene Ontology (BP)...\n")

go_bp <- enrichGO(
  gene          = deg_ids,
  universe      = universe_ids,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",          # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE           # Convertit Entrez → symboles
)

if (!is.null(go_bp) && nrow(go_bp@result) > 0) {
  go_bp_df <- as.data.frame(go_bp)
  write_csv(go_bp_df, "results/tables/GO_enrichment_BP.csv")
  cat(paste0("  ✓ ", nrow(go_bp_df), " termes GO-BP enrichis\n"))

  # Dotplot GO
  go_plot <- dotplot(go_bp, showCategory = 20) +
    labs(
      title    = "Enrichissement GO — Biological Process",
      subtitle = "COVID-19 Sévère vs Sain (GSE152418)"
    ) +
    theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(color = "grey50", size = 10),
      axis.text.y   = element_text(size = 9)
    )

  ggsave("results/figures/go_enrichment.png", go_plot,
         width = 10, height = 8, dpi = 300)
  cat("  ✓ GO dotplot : results/figures/go_enrichment.png\n")

  # Cnetplot (réseau gènes-termes)
  tryCatch({
    cnet <- cnetplot(go_bp, showCategory = 8,
                     colorEdge = TRUE, circular = FALSE) +
      labs(title = "Réseau Gènes-Termes GO")
    ggsave("results/figures/go_cnetplot.png", cnet,
           width = 12, height = 10, dpi = 300)
    cat("  ✓ Cnetplot : results/figures/go_cnetplot.png\n")
  }, error = function(e) {
    cat("  ⚠ Cnetplot ignoré (données insuffisantes)\n")
  })
} else {
  cat("  ⚠ Aucun terme GO enrichi avec ces seuils\n")
}

# ── Molecular Function ────────────────────────────────────────
cat("  Enrichissement GO Molecular Function...\n")
go_mf <- enrichGO(
  gene          = deg_ids,
  universe      = universe_ids,
  OrgDb         = org.Hs.eg.db,
  ont           = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)

if (!is.null(go_mf) && nrow(go_mf@result) > 0) {
  write_csv(as.data.frame(go_mf), "results/tables/GO_enrichment_MF.csv")
  cat(paste0("  ✓ ", nrow(go_mf@result), " termes GO-MF enrichis\n"))
}

# ── KEGG Pathway Analysis ─────────────────────────────────────
cat("  Enrichissement KEGG...\n")

kegg <- enrichKEGG(
  gene          = deg_ids,
  organism      = "hsa",         # Homo sapiens
  universe      = universe_ids,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH"
)

if (!is.null(kegg) && nrow(kegg@result) > 0) {
  kegg_readable <- setReadable(kegg, OrgDb = org.Hs.eg.db,
                                keyType = "ENTREZID")
  kegg_df <- as.data.frame(kegg_readable)
  write_csv(kegg_df, "results/tables/KEGG_enrichment.csv")
  cat(paste0("  ✓ ", nrow(kegg_df), " voies KEGG enrichies\n"))

  kegg_plot <- dotplot(kegg_readable, showCategory = 15) +
    labs(
      title    = "Enrichissement KEGG Pathway",
      subtitle = "COVID-19 Sévère vs Sain (GSE152418)"
    ) +
    theme(
      plot.title  = element_text(face = "bold", size = 13),
      axis.text.y = element_text(size = 9)
    )

  ggsave("results/figures/kegg_enrichment.png", kegg_plot,
         width = 10, height = 7, dpi = 300)
  cat("  ✓ KEGG dotplot : results/figures/kegg_enrichment.png\n")
} else {
  cat("  ⚠ Aucune voie KEGG enrichie\n")
}

# ── GSEA (Gene Set Enrichment Analysis) ───────────────────────
cat("  Gene Set Enrichment Analysis (GSEA)...\n")

# Créer un vecteur trié par log2FC (requis pour GSEA)
gsea_input <- res_df %>%
  filter(!is.na(log2FoldChange), !is.na(gene_symbol)) %>%
  distinct(gene_symbol, .keep_all = TRUE)

# Conversion en Entrez IDs pour GSEA
gsea_entrez <- bitr(
  gsea_input$gene_symbol,
  fromType = "SYMBOL", toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gsea_vec <- gsea_input %>%
  left_join(gsea_entrez, by = c("gene_symbol" = "SYMBOL")) %>%
  filter(!is.na(ENTREZID)) %>%
  arrange(desc(log2FoldChange)) %>%
  pull(log2FoldChange, name = ENTREZID)

tryCatch({
  gsea_result <- gseKEGG(
    geneList     = gsea_vec,
    organism     = "hsa",
    nPermSimple  = 1000,
    pvalueCutoff = 0.05,
    verbose      = FALSE
  )

  if (nrow(gsea_result@result) > 0) {
    gsea_readable <- setReadable(gsea_result, OrgDb = org.Hs.eg.db,
                                  keyType = "ENTREZID")
    write_csv(as.data.frame(gsea_readable), "results/tables/GSEA_KEGG.csv")

    gsea_plot <- dotplot(gsea_readable, showCategory = 15,
                          split = ".sign") +
      facet_grid(. ~ .sign) +
      labs(title = "GSEA — Voies KEGG activées/supprimées")
    ggsave("results/figures/gsea_plot.png", gsea_plot,
           width = 12, height = 8, dpi = 300)
    cat(paste0("  ✓ GSEA : ", nrow(gsea_result@result),
               " voies enrichies\n"))
  }
}, error = function(e) {
  cat("  ⚠ GSEA ignoré : ", conditionMessage(e), "\n")
})

# ── Résumé final ──────────────────────────────────────────────
cat("\n  📁 Fichiers d'enrichissement :\n")
cat("     results/tables/GO_enrichment_BP.csv\n")
cat("     results/tables/GO_enrichment_MF.csv\n")
cat("     results/tables/KEGG_enrichment.csv\n")
cat("     results/figures/go_enrichment.png\n")
cat("     results/figures/kegg_enrichment.png\n")
