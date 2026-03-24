# Rapport d'Analyse RNA-Seq — GSE152418

## COVID-19 Sévère vs Contrôles Sains

---

## 1. Contexte biologique

L'étude GSE152418 (Arunachalam et al., *Science* 2020) a profié le transcriptome de cellules mononucléées du sang périphérique (PBMC) de patients COVID-19 à différents stades de sévérité comparés à des contrôles sains. L'objectif est de caractériser la réponse immunitaire systémique au SARS-CoV-2.

**Hypothèse biologique :** La forme sévère de COVID-19 est associée à une réponse inflammatoire excessive ("tempête cytokinique") accompagnée d'une dérégulation de l'immunité adaptative.

---

## 2. Méthodes statistiques

| Étape | Méthode | Paramètres |
|-------|---------|------------|
| Normalisation | DESeq2 (median of ratios) | — |
| Visualisation | Variance Stabilizing Transformation (VST) | blind=TRUE |
| Test différentiel | Test de Wald (modèle binomial négatif) | ~ condition |
| Shrinkage LFC | apeglm | — |
| Correction multiple | Benjamini-Hochberg (FDR) | — |
| Seuils significativité | padj < 0.05 ET \|log₂FC\| > 1 | — |
| Filtrage préalable | ≥10 counts dans ≥10% des échantillons | — |

---

## 3. Résultats attendus

### Gènes surexprimés dans COVID-19 sévère

Typiquement observés dans ce type d'étude :

- **IFN-stimulated genes (ISGs)** : *IFIT1*, *IFIT3*, *MX1*, *OAS1*, *OAS2*
  - Reflet d'une forte réponse interféron de type I
- **Chimiokines inflammatoires** : *CXCL10* (IP-10), *CCL2*, *CCL7*
  - Recrutement massif de leucocytes
- **Cytokines pro-inflammatoires** : *IL6*, *IL1B*, *TNF*
  - Marqueurs de la tempête cytokinique
- **Gènes de stress oxydatif** : *SOD2*, *HMOX1*

### Gènes sous-exprimés dans COVID-19 sévère

- **Marqueurs lymphocytaires T** : *CD3D*, *CD3E*, *CD8A*, *CD8B*
  - Lymphopénie T observée cliniquement
- **Récepteurs NK** : *KLRD1*, *KLRB1*
  - Déplétion des cellules Natural Killer
- **Gènes de l'immunité adaptative** : *TCF7*, *LEF1*

---

## 4. Voies biologiques enrichies

### GO Biological Process (attendu)
- `GO:0045087` — Innate immune response
- `GO:0034340` — Response to type I interferon
- `GO:0006954` — Inflammatory response
- `GO:0070098` — Chemokine-mediated signaling pathway
- `GO:0002250` — Adaptive immune response (**sous-activé**)

### KEGG Pathways (attendu)
- `hsa05171` — Coronavirus disease (COVID-19)
- `hsa04620` — Toll-like receptor signaling pathway
- `hsa04060` — Cytokine-cytokine receptor interaction
- `hsa04630` — JAK-STAT signaling pathway
- `hsa05164` — Influenza A (réponse IFN)

---

## 5. Contrôle qualité

### ACP (Analyse en Composantes Principales)
- Les échantillons doivent se séparer clairement selon la condition (PC1)
- Une forte dispersion intra-groupe peut indiquer des covariables confondantes (âge, sexe, comorbidités)

### Heatmap de corrélation inter-échantillons
- Les corrélations intra-groupe doivent être > 0.90
- Les outliers doivent être investigués

---

## 6. Interprétation biologique

La signature transcriptomique COVID-19 sévère reflète :

1. **Une activation massive de la voie IFN de type I** — réponse antivirale systémique
2. **Une inflammation non contrôlée** — activation NF-κB, JAK-STAT
3. **Un épuisement lymphocytaire** — down-régulation des marqueurs T et NK
4. **Un déséquilibre immunité innée/adaptative** — signature d'immunopathologie

Ces observations sont cohérentes avec les marqueurs cliniques de gravité (ferritine élevée, D-dimères, CRP) et le pronostic sévère des patients.

---

## 7. Limites de l'analyse

- Les données PBMC ne reflètent pas le microenvironnement pulmonaire
- Les covariables (âge, sexe, IMC, comorbidités) ne sont pas toutes contrôlées
- La causalité ne peut être établie à partir d'une analyse transversale
- La définition "sévère" peut varier entre études

---

## 8. Références

1. Arunachalam PS et al. Systems biological assessment of immunity to mild versus severe COVID-19 infection in humans. *Science* 2020;369(6508):1210-1220.
2. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 2014;15:550.
3. Yu G, Wang L, Han Y, He Q. clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS* 2012;16(5):284-287.

---

*Analyse réalisée avec R/Bioconductor | Pipeline disponible sur GitHub*
