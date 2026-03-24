# ============================================================
# 01_download_data.R — Téléchargement depuis GEO
# ============================================================
# Dataset : GSE152418
# Arunachalam et al., Science 2020
# COVID-19 sévère vs contrôles sains (PBMC, RNA-Seq)
# ============================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(tidyverse)
})

# ── Configuration ─────────────────────────────────────────────
GEO_ID      <- "GSE152418"
DATA_DIR    <- "data"
RESULTS_DIR <- "results"

# Créer les dossiers si nécessaire
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(RESULTS_DIR, "tables"),  showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(RESULTS_DIR, "figures"), showWarnings = FALSE, recursive = TRUE)

# ── Téléchargement depuis GEO ─────────────────────────────────
cat(paste0("  Téléchargement du dataset ", GEO_ID, " depuis NCBI GEO...\n"))

# Télécharge le GEO Series (métadonnées + données de comptage)
gse <- getGEO(
  GEO_ID,
  GSEMatrix   = TRUE,
  getGPL      = FALSE,
  destdir     = DATA_DIR
)

# Extraire l'objet ExpressionSet
eset <- gse[[1]]

cat(paste0("  ✓ Dataset chargé : ", ncol(eset), " échantillons, ",
           nrow(eset), " features\n"))

# ── Extraction des métadonnées cliniques ──────────────────────
cat("  Extraction des métadonnées cliniques...\n")

pheno_data <- pData(eset) %>%
  select(
    geo_accession,
    title,
    contains("disease"),
    contains("condition"),
    contains("severity"),
    contains("Status"),
    contains("characteristics")
  )

# Sauvegarder les métadonnées
write_csv(pheno_data, file.path(DATA_DIR, "metadata.csv"))
cat("  ✓ Métadonnées sauvegardées : data/metadata.csv\n")

# ── Téléchargement des fichiers de comptage supplémentaires ───
# Les données de counts bruts sont dans les fichiers supplémentaires
cat("  Téléchargement des fichiers de comptage bruts...\n")

supp_files <- getGEOSuppFiles(
  GEO_ID,
  makeDirectory = FALSE,
  baseDir       = DATA_DIR
)

cat("  ✓ Fichiers supplémentaires téléchargés :\n")
print(rownames(supp_files))

# ── Chargement de la matrice de counts ───────────────────────
# Identifier le fichier counts (format typique GEO)
count_file <- list.files(DATA_DIR, pattern = "count|Count|matrix|Matrix",
                          full.names = TRUE)

if (length(count_file) > 0) {
  # Décompresser si nécessaire
  if (grepl("\\.gz$", count_file[1])) {
    cat("  Décompression du fichier...\n")
    R.utils::gunzip(count_file[1], overwrite = TRUE)
    count_file[1] <- sub("\\.gz$", "", count_file[1])
  }

  counts_raw <- read_tsv(count_file[1], comment = "#")
  cat(paste0("  ✓ Matrice de counts : ",
             nrow(counts_raw), " gènes × ",
             ncol(counts_raw) - 1, " échantillons\n"))

  saveRDS(counts_raw, file.path(DATA_DIR, "counts_raw.rds"))
} else {
  # Fallback : utiliser les données de l'ExpressionSet directement
  cat("  Utilisation de la matrice de l'ExpressionSet...\n")
  counts_raw <- exprs(eset)
  saveRDS(counts_raw, file.path(DATA_DIR, "counts_raw.rds"))
}

# ── Sauvegarde de l'objet GEO complet ─────────────────────────
saveRDS(eset, file.path(DATA_DIR, "eset.rds"))
saveRDS(pheno_data, file.path(DATA_DIR, "pheno_data.rds"))

cat("\n  📋 Résumé du dataset :\n")
cat(paste0("     Accession  : ", GEO_ID, "\n"))
cat(paste0("     Organisme  : ", annotation(eset), "\n"))
cat(paste0("     Échantillons: ", ncol(eset), "\n"))
cat(paste0("     Gènes      : ", nrow(eset), "\n"))
