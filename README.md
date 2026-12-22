# Single-gene detection of differentiation tipping points with dynamic eigenvalue

Code repository for the paper:

> **Single-gene detection of differentiation tipping points with dynamic eigenvalue**  
> Bo Cheng, Dewei Xu, Ruiqi Wang  
> Department of Mathematics, Shanghai University  
> Newtouch Center for Mathematics of Shanghai University  
---

## Overview

This repository contains the analysis code for detecting single-gene differentiation tipping points using the **Dynamic Eigenvalue (DEV)** framework.

The workflow combines:

1. **Upstream trajectory inference and gene selection (Python / Jupyter)**  
   Wishbone pseudotime ordering, lineage partitioning, differential expression analysis, and diffusion-component-based candidate gene selection.

2. **Downstream tipping-point detection (R)**  
   Multi-stage dropout denoising (Hampel filtering + moving-average smoothing), Takens delay embedding, S-map local Jacobian approximation, and `|DEV|` quantification.

The core idea of this data-driven framework is to construct univariate gene-expression trajectories via pseudotime ordering and compute the dynamic eigenvalue magnitude `|DEV|` from them; as the cell population approaches a fate bifurcation, `|DEV|` approaches unity, offering a network-free early-warning indicator of critical transitions in scRNA-seq data.

---

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── requirements.txt
├── 1_wishbone_trajectory_and_gene_selection.ipynb
├── scripts/
│   └── downstream R scripts (denoising, DEV calculation, comparison)
├── data/
│   └── README.md
└── results/
```

---

## Upstream analysis (Python / Jupyter)

The notebook `1_wishbone_trajectory_and_gene_selection.ipynb` reproduces the upstream analysis:

- Load the mouse haematopoietic progenitor scRNA-seq dataset (4,423 cells × 2,312 genes)
- Run Wishbone to reconstruct pseudotime and branch assignments
- Visualize t-SNE coloured by pseudotime and lineage labels (Fig. 3)
- Perform differential expression analysis between myeloid and erythroid lineages (Fig. 4)
- Select candidate lineage genes using DC2 correlation filtering (Fig. 5–6)

**Preview on nbviewer:**  
https://nbviewer.org/github/bob1dcsd/single-gene-tipping-points/blob/main/1_wishbone_trajectory_and_gene_selection.ipynb

### Python environment

```bash
pip install -r requirements.txt
```

`requirements.txt` lists the Python packages and versions used in the upstream notebook.

### Wishbone dependency

**Wishbone is not included in this repository.** It is used as an external tool and is licensed under **GNU GPL-2.0**.

Please install Wishbone separately from its official repository:

- https://github.com/dpeerlab/wishbone

If you use Wishbone trajectory results, please also cite the original Wishbone paper:

```bibtex
@article{setty2016wishbone,
  title   = {Wishbone identifies bifurcating developmental trajectories from single-cell data},
  author  = {Setty, Manu and Tadmor, Michelle D and Reich-Zeliger, Shlomit and Angel, Omer and Salame, Tomer Meir and Kathail, Pooja and Choi, Kristy and Bendall, Sean and Friedman, Nir and Pe'er, Dana},
  journal = {Nature Biotechnology},
  volume  = {34},
  number  = {6},
  pages   = {637--645},
  year    = {2016},
  doi     = {10.1038/nbt.3569}
}
```

### Input data

The notebook expects the example scRNA-seq dataset at:

```text
data/sample_scseq_data.csv
```

You can also obtain the dataset from the Wishbone repository, or update `data_path` in the notebook to point to your local copy.

---

## Downstream analysis (R)

The downstream R scripts in `scripts/` implement:

- Multi-stage denoising of pseudotime-ordered single-gene expression profiles (Fig. 7)
- Computation of `|DEV|`, sliding-window variance, and Lag-1 autocorrelation (Fig. 8)
- Detection-rate comparison across candidate genes (Fig. 9)
- Parameter sensitivity analysis of Takens embedding dimension `E` and delay `τ` (Fig. 10)

### R environment

Install the R packages required by the scripts before running them. The main packages include `ggplot2`, `dplyr`, `tidyr`, and other packages listed at the top of each script.

Run the scripts in order, for example:

```bash
Rscript scripts/01_denoising.R
Rscript scripts/02_dev_calculation.R
```

> Replace the script names above with your actual files in `scripts/`.  
> If an `renv.lock` file is provided, restore the environment with `renv::restore()`.

---

## Figure / Result Mapping

| Figure | Description | File |
|---|---|---|
| Fig. 1 | Computational workflow schematic | Schematic in paper |
| Fig. 2 | Synthetic coupled ODE validation | Python/Jupyter code |
| Fig. 3 | Wishbone pseudotime and lineage t-SNE | `1_wishbone_trajectory_and_gene_selection.ipynb` |
| Fig. 4 | Volcano plot of lineage DEGs | `1_wishbone_trajectory_and_gene_selection.ipynb` |
| Fig. 5–6 | Top DC2-correlated gene dynamics | `1_wishbone_trajectory_and_gene_selection.ipynb` |
| Fig. 7 | Denoising of MPO trajectory | `scripts/` (R) |
| Fig. 8 | `|DEV|` vs variance / Lag-1 | `scripts/` (R) |
| Fig. 9 | Detection rates across genes | `scripts/` (R) |
| Fig. 10 | Embedding parameter sensitivity | `scripts/` (R) |

---

## Data availability

- Mouse haematopoietic progenitor scRNA-seq example data: available from the Wishbone repository.
- Mouse single-cell RNA-seq data: the raw data are available from GEO GEO accession **GSE72857**.
- Other datasets: please refer to the paper and the corresponding public repositories.

---

## Citation

If you use this code, please cite our paper:

```bibtex
@article{cheng2026single,
  title   = {Single-gene detection of differentiation tipping points with dynamic eigenvalue},
  author  = {Cheng, Bo and Xu, Dewei and Wang, Ruiqi}
}
```

This work builds on Wishbone. Please also cite:

```bibtex
@article{setty2016wishbone,
  title   = {Wishbone identifies bifurcating developmental trajectories from single-cell data},
  author  = {Setty, Manu and Tadmor, Michelle D and Reich-Zeliger, Shlomit and Angel, Omer and Salame, Tomer Meir and Kathail, Pooja and Choi, Kristy and Bendall, Sean and Friedman, Nir and Pe'er, Dana},
  journal = {Nature Biotechnology},
  volume  = {34},
  number  = {6},
  pages   = {637--645},
  year    = {2016},
  doi     = {10.1038/nbt.3569}
}
```

---

## License

The code written by the authors of this repository is released under the **MIT License**. See `LICENSE`.

This repository does **not** include Wishbone source code. Wishbone is an external dependency licensed under **GNU GPL-2.0**. Users are responsible for complying with Wishbone's license when installing and using it.

---

## Contact

- Bo Cheng
- Dewei Xu
- Ruiqi Wang (corresponding author): rqwang@shu.edu.cn

