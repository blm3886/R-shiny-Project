<div align="center">

# 🧬 TCGA Pan-Cancer Gene Expression Explorer

![R](https://img.shields.io/badge/R-276DC3?style=for-the-badge&logo=r&logoColor=white)
![Shiny](https://img.shields.io/badge/R_Shiny-447099?style=for-the-badge&logo=rstudio&logoColor=white)
![Bioinformatics](https://img.shields.io/badge/Bioinformatics-8b5cf6?style=for-the-badge)
![TCGA](https://img.shields.io/badge/Data-TCGA-06b6d4?style=for-the-badge)

**An interactive R Shiny tool for exploring RNA-Seq gene expression across TCGA cancer cohorts** — pick genes and studies, then generate heatmaps, clinical boxplots, correlation, and survival analyses on the fly. Built as an analysis tool for the **Gupta Lab**.

</div>

---

## 🔭 Overview

The app sits on top of **TCGA** (The Cancer Genome Atlas) RNA-Seq data — gene-level transcription estimates as **log2(x+1)-transformed, RSEM-normalized counts** — and turns it into a point-and-click exploration tool. Select one or more genes and one or more cancer studies, and the app renders publication-style plots and statistics without writing any R.

## ✨ Features

- 🔥 **Expression heatmaps** — visualize gene-expression patterns, stratified by clinical variables (Normal vs. Tumor, pharmaceutical therapy, radiation treatment, and more), with adjustable **Z-score** thresholds
- 📦 **Clinical boxplots** — expression grouped by attributes like Age, Cancer Stage, Metastasis/Nodal stage, Sex, Race, and treatment
- 🔗 **Correlation analysis** — gene–gene and sample–sample correlation
- ⏳ **Survival analysis** — **Kaplan-Meier** curves stratified by expression level or clinical covariates (`survival` / `survminer` / `KMsurv`)
- 🧪 **Pathway analysis** — results linked out to external pathway databases
- 🧫 **Single or multi-study** comparison across cohorts
- 🩺 **30+ TCGA cancer studies**, organized by developmental germ layer (Ectoderm · Mesoderm · Endoderm)

## 📊 Supported analyses

| Analysis | Description |
|----------|-------------|
| **Heatmap** | Expression across samples/genes, clinical-variable stratification, Z-score scaling |
| **Boxplot** | Expression distribution grouped by clinical/demographic attributes |
| **Correlation** | Gene and sample correlation matrices |
| **Survival** | Kaplan-Meier survival curves by expression or covariate |
| **Pathway** | Pathway results with links to external databases |

## 🚀 Run it locally

**Prerequisites:** R (with the packages below). The app follows the classic two-file Shiny layout ([`ui.R`](ui.R) + [`server.R`](server.R)).

```r
install.packages(c(
  "shiny", "gplots", "survival", "survminer",
  "KMsurv", "gridExtra", "DT"
))
# cgdsr (CGDS-R, cBioPortal access) may need installing from source/archive

# from the repository directory:
shiny::runApp()
```

> The app loads bundled `*.RData` datasets (`ServerData.RData`, `StudyList.RData`, gene lists). Larger per-study expression matrices may need to be supplied separately.

## 🛠️ Tech

`R` · `Shiny` · `gplots` (heatmaps) · `survival` / `survminer` / `KMsurv` (survival) · `cgdsr` (cBioPortal) · `gridExtra` · `DT`

## 📚 Context

Developed as an interactive analysis and visualization tool for the **Gupta Lab**, making TCGA pan-cancer RNA-Seq accessible to researchers through a no-code Shiny interface.

---

<div align="center"><sub>Part of <a href="https://github.com/blm3886">@blm3886</a>'s project portfolio.</sub></div>
