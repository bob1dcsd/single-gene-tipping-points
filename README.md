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
└── scripts/
    ├── README.md
    ├── hampel_filter.R
    ├── calculate_dev.R
    ├── fig2_a.R
    ├── fig2_b.R
    ├── fig2_c.R
    ├── fig7_a.R
    ├── fig7_b.R
    ├── fig8_a_1.R
    ├── fig8_a_2.R
    ├── fig8_a_3.R
    ├── fig8_b_1.R
    ├── fig8_b_2.R
    ├── fig8_b_3.R
    ├── fig8_c_1.R
    ├── fig8_c_2.R
    ├── fig8_c_3.R
    ├── fig9.R
    ├── fig10_11_generate_data.R
    ├── fig10.R
    ├── fig11.R
    └── data/
        ├── trunk_cells_all_genes_sorted.csv
        └── sensitivity_anal/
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

The downstream R scripts in `scripts/` 

### R environment

The downstream R analysis was performed with:

- **R version**: 4.4.2 (2024-10-31 ucrt), x86_64-w64-mingw32/x64 (Windows 11 x64)
- **Key R packages and versions**:
  - `rEDM` 1.15.4
  - `ggplot2` 4.0.2
  - `dplyr` 1.2.0
  - `tidyr` 1.3.2
  - `pracma` 2.4.6
  - `data.table` 1.18.2.1
  - `readr` 2.2.0
  - `readxl` 1.4.5
  - `RColorBrewer` 1.1-3
  - `scales` 1.4.0
  - `tibble` 3.3.1

Installation example:

```r
install.packages(c(
  "rEDM",
  "ggplot2",
  "dplyr",
  "tidyr",
  "pracma",
  "data.table",
  "readr",
  "readxl",
  "RColorBrewer",
  "scales",
  "tibble"
))
```

Please check `library()` / `require()` calls at the top of each script for any additional packages.

Run scripts from the `scripts/` directory, for example:

```bash
Rscript fig2_a.R
Rscript fig2_b.R
Rscript fig2_c.R
Rscript fig7_a.R
Rscript fig7_b.R
Rscript fig8_a_1.R
Rscript fig9.R
Rscript fig10_11_generate_data.R
Rscript fig10.R
Rscript fig11.R
```

## Figure / Result Mapping

| Figure | File |
|---|---|
| Fig. 2 | `scripts/fig2_a.R`, `fig2_b.R`, `fig2_c.R` |
| Fig. 3 |  `1_wishbone_trajectory_and_gene_selection.ipynb` |
| Fig. 4 | `1_wishbone_trajectory_and_gene_selection.ipynb` |
| Fig. 5–6 | T `1_wishbone_trajectory_and_gene_selection.ipynb` |
| Fig. 7 |  `scripts/fig7_a.R`, `fig7_b.R` |
| Fig. 8 |  `scripts/fig8_a_1.R`–`fig8_c_3.R` |
| Fig. 9 | `scripts/fig9.R` |
| Fig. 10 |  `scripts/fig10.R` (data generated by `fig10_11_generate_data.R`) |
| Fig. 11 |  `scripts/fig11.R` (data generated by `fig10_11_generate_data.R`) |
---

## Data availability

- Mouse haematopoietic progenitor scRNA-seq example data: available from the Wishbone repository (https://github.com/dpeerlab/wishbone).
- Mouse single-cell RNA-seq data: the raw data are available from GEO under accession number **GSE72857**.
- Data used by the downstream R scripts: the processed pre-bifurcation expression matrix `scripts/data/trunk_cells_all_genes_sorted.csv`  is generated by the upstream notebook `1_wishbone_trajectory_and_gene_selection.ipynb`.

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

