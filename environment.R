# ============================================================
# environment.R — Installation des packages requis
# RNA-Seq Analysis Pipeline
# ============================================================
# Exécuter une seule fois avant de lancer le pipeline

cat("📦 Installation des packages RNA-Seq...\n\n")

# ── Bioconductor ──────────────────────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c(
  "GEOquery",          # Téléchargement données GEO
  "DESeq2",            # Analyse différentielle
  "EnhancedVolcano",   # Volcano plot
  "clusterProfiler",   # Enrichissement GO/KEGG
  "org.Hs.eg.db",      # Annotation génome humain
  "AnnotationDbi",     # Accès aux annotations
  "tximport",          # Import données RNA-Seq
  "biomaRt"            # Requêtes Ensembl
)

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(paste0("  → Installation de ", pkg, "...\n"))
    BiocManager::install(pkg, ask = FALSE)
  } else {
    cat(paste0("  ✓ ", pkg, " déjà installé\n"))
  }
}

# ── CRAN ──────────────────────────────────────────────────────
cran_packages <- c(
  "tidyverse",   # Manipulation données
  "ggplot2",     # Visualisation
  "pheatmap",    # Heatmaps
  "RColorBrewer",# Palettes de couleurs
  "ggrepel",     # Labels non-superposés
  "scales",      # Axes des graphiques
  "knitr",       # Rapports
  "here"         # Gestion des chemins
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(paste0("  → Installation de ", pkg, "...\n"))
    install.packages(pkg)
  } else {
    cat(paste0("  ✓ ", pkg, " déjà installé\n"))
  }
}

cat("\n✅ Tous les packages sont installés !\n")
cat("👉 Vous pouvez maintenant lancer : source('run_pipeline.R')\n")
