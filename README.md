# HGSOC FOLR2-positive macrophage analysis

This repository contains R scripts for the single-cell transcriptomic analysis of FOLR2-positive macrophages in high-grade serous ovarian cancer.

## Contents

- `scripts/FOLR2_macrophage_analysis.R`: main analysis script

## Main analyses

- Single-cell RNA-seq quality control
- Doublet detection
- Seurat integration and Harmony batch correction
- Macrophage subtype characterization
- Cell proportion and Ro/e analysis
- Pathway activity scoring
- Differential expression and enrichment analysis
- CellChat analysis
- Trajectory analysis
- Survival and deconvolution analyses

## Requirements

The analysis uses R packages including Seurat, Harmony, scDblFinder, CellChat, clusterProfiler, fgsea, GSVA, ComplexHeatmap, and survival.
