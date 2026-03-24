# 🧬 Analyse RNA-Seq : Identification de Gènes Différentiellement Exprimés

> Pipeline complet d'analyse RNA-Seq à partir de données publiques GEO  
> **Étude de cas** : COVID-19 sévère vs contrôles sains (GSE152418)

---

## 📋 Description

Ce projet implémente un pipeline bioinformatique reproductible pour identifier les **gènes différentiellement exprimés (DEG)** entre des patients COVID-19 sévères et des individus sains, en utilisant les données publiques de la base **GEO (Gene Expression Omnibus)**.

### Dataset utilisé
| Paramètre | Valeur |
|-----------|--------|
| **GEO Accession** | GSE152418 |
| **Organisme** | *Homo sapiens* |
| **Technologie** | RNA-Seq (Illumina) |
| **Conditions** | COVID-19 sévère vs Sain |
| **Échantillons** | ~17 patients + 4 contrôles |
| **Publication** | Arunachalam et al., *Science* 2020 |

---

## 🗂️ Structure du projet

```
rnaseq-project/
│
├── R/
│   ├── 01_download_data.R        # Téléchargement depuis GEO
│   ├── 02_preprocessing.R        # Contrôle qualité & normalisation
│   ├── 03_differential_expression.R  # Analyse DESeq2
│   ├── 04_visualization.R        # Figures & graphiques
│   └── 05_enrichment_analysis.R  # GO & KEGG enrichment
│
├── data/
│   └── (données brutes — non versionnées, voir .gitignore)
│
├── results/
│   ├── figures/                  # Volcano plot, heatmap, PCA...
│   └── tables/                   # Liste des DEGs (CSV)
│
├── docs/
│   └── rapport_analyse.md        # Rapport d'interprétation biologique
│
├── environment.R                 # Installation des packages
├── run_pipeline.R                # Script maître (lance tout)
├── .gitignore
└── README.md
```

---

## ⚙️ Installation & Prérequis

### R (≥ 4.2.0) + Bioconductor

```r
# Lancer ce script une seule fois
source("environment.R")
```

Packages installés automatiquement :
- `GEOquery` — téléchargement des données GEO
- `DESeq2` — analyse différentielle
- `ggplot2` + `pheatmap` — visualisation
- `clusterProfiler` — enrichissement GO/KEGG
- `EnhancedVolcano` — volcano plot

---

## 🚀 Utilisation

### Option 1 — Pipeline complet (recommandé)
```r
source("run_pipeline.R")
```

### Option 2 — Étape par étape
```r
source("R/01_download_data.R")          # ~5 min (téléchargement)
source("R/02_preprocessing.R")          # Normalisation
source("R/03_differential_expression.R") # DESeq2
source("R/04_visualization.R")          # Figures
source("R/05_enrichment_analysis.R")    # Voies biologiques
```

---

## 📊 Résultats attendus

| Fichier | Description |
|---------|-------------|
| `results/tables/DEGs_all.csv` | Tous les gènes testés |
| `results/tables/DEGs_significant.csv` | DEGs (padj < 0.05, |log2FC| > 1) |
| `results/figures/pca_plot.png` | ACP des échantillons |
| `results/figures/volcano_plot.png` | Volcano plot interactif |
| `results/figures/heatmap_top50.png` | Heatmap des 50 top DEGs |
| `results/figures/ma_plot.png` | MA plot |
| `results/figures/go_enrichment.png` | Termes GO enrichis |

---

## 🔬 Méthodes

### Pipeline analytique

```
Données brutes (counts) ──► Filtrage faible expression
                         ──► Normalisation DESeq2 (VST)
                         ──► ACP (contrôle qualité)
                         ──► Test de Wald (DESeq2)
                         ──► Correction FDR (Benjamini-Hochberg)
                         ──► Seuils : padj < 0.05 & |log2FC| > 1
                         ──► Enrichissement GO/KEGG
```

### Critères de sélection des DEGs
- **p-value ajustée** (FDR) < 0.05
- **|log2 Fold Change|** > 1 (soit un facteur 2)

---

## 📈 Interprétation biologique

L'analyse identifie typiquement dans ce dataset :
- **Gènes surexprimés dans COVID sévère** : gènes pro-inflammatoires, interférons de type I, chimiokines (IFN-α, IL-6, CXCL10...)
- **Gènes sous-exprimés** : marqueurs lymphocytaires T, signalisation immunitaire adaptative

Voir `docs/rapport_analyse.md` pour l'interprétation détaillée.

---

## 📚 Références

- Love MI, Huber W, Anders S. *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2*. Genome Biology, 2014.
- Arunachalam PS et al. *Systems biological assessment of immunity to mild versus severe COVID-19 infection in humans*. Science, 2020.
- [GEO Dataset GSE152418](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152418)

---

## 👤 Auteur

**Driss** — Analyse bioinformatique  
📧 Contact via GitHub Issues

---

*Pipeline testé sous R 4.3.1 | Bioconductor 3.18*
