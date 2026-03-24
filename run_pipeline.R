# ============================================================
# run_pipeline.R — Script maître du pipeline RNA-Seq
# ============================================================
# Lance toutes les étapes dans l'ordre
# Usage : source("run_pipeline.R")

cat("═══════════════════════════════════════════════════════\n")
cat("   🧬 PIPELINE RNA-Seq — GEO GSE152418\n")
cat("   COVID-19 Sévère vs Contrôles Sains\n")
cat("═══════════════════════════════════════════════════════\n\n")

start_time <- Sys.time()

# ── Étape 1 : Téléchargement ──────────────────────────────────
cat("📥 ÉTAPE 1/5 : Téléchargement des données GEO...\n")
source("R/01_download_data.R")
cat("✓ Terminé\n\n")

# ── Étape 2 : Préprocessing ───────────────────────────────────
cat("🔧 ÉTAPE 2/5 : Préprocessing & Contrôle qualité...\n")
source("R/02_preprocessing.R")
cat("✓ Terminé\n\n")

# ── Étape 3 : Analyse différentielle ─────────────────────────
cat("📊 ÉTAPE 3/5 : Analyse différentielle (DESeq2)...\n")
source("R/03_differential_expression.R")
cat("✓ Terminé\n\n")

# ── Étape 4 : Visualisation ───────────────────────────────────
cat("🎨 ÉTAPE 4/5 : Génération des figures...\n")
source("R/04_visualization.R")
cat("✓ Terminé\n\n")

# ── Étape 5 : Enrichissement ──────────────────────────────────
cat("🔍 ÉTAPE 5/5 : Analyse d'enrichissement GO/KEGG...\n")
source("R/05_enrichment_analysis.R")
cat("✓ Terminé\n\n")

# ── Résumé ────────────────────────────────────────────────────
elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 1)

cat("═══════════════════════════════════════════════════════\n")
cat(paste0("✅ Pipeline terminé en ", elapsed, " minutes\n\n"))
cat("📁 Résultats disponibles dans :\n")
cat("   • results/tables/DEGs_significant.csv\n")
cat("   • results/figures/volcano_plot.png\n")
cat("   • results/figures/heatmap_top50.png\n")
cat("   • results/figures/pca_plot.png\n")
cat("   • results/figures/go_enrichment.png\n")
cat("═══════════════════════════════════════════════════════\n")
