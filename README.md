# single-gene-tipping-points
Code for single-gene detection of differentiation tipping points with dynamic eigenvalue.



## Upstream analysis notebook (Python / Jupyter)

This notebook reproduces the Wishbone pseudotime ordering, t-SNE visualization, differential expression analysis and DC2-based gene selection (Fig. 3–6):

- GitHub: `1_wishbone_trajectory_and_gene_selection.ipynb`
- nbviewer preview:
  https://nbviewer.org/github/bob1dcsd/single-gene-tipping-points/blob/main/1_wishbone_trajectory_and_gene_selection.ipynb




# Single-gene detection of differentiation tipping points with dynamic eigenvalue

Code repository for the paper:

> **Single-gene detection of differentiation tipping points with dynamic eigenvalue**  
> Bo Cheng, Dewei Xu, Ruiqi Wang  
> Department of Mathematics, Shanghai University  
> Newtouch Center for Mathematics of Shanghai University  
> *Preprint submitted to Mathematical Biosciences*

---

## Overview

This repository contains the analysis code for detecting single-gene differentiation tipping points using the **Dynamic Eigenvalue (DEV)** framework.

The workflow combines:

1. **Upstream trajectory inference and gene selection (Python / Jupyter)**  
   Wishbone pseudotime ordering, lineage partitioning, differential expression analysis, and diffusion-component-based candidate gene selection.

2. **Downstream tipping-point detection (R)**  
   Multi-stage dropout denoising (Hampel filtering + moving-average smoothing), Takens delay embedding, S-map local Jacobian approximation, and `|DEV|` quantification.

The key idea is that `|DEV|` computed from a univariate gene-expression trajectory approaches unity as the cell population approaches a fate bifurcation, providing a network-free early-warning indicator of critical transitions in scRNA-seq data.

---

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── requirements.txt
├── 1_wishbone_trajectory_and_gene_selection.ipynb
├── scripts/
│   └── [your R scripts, e.g. 01_denoising.R, 02_dev_calculation.R, ...]
├── data/
│   └── README.md
└── results/
