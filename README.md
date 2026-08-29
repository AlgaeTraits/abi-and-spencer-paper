# Turbinaria Manuscript Analysis

This folder contains the clean manuscript analysis for the Turbinaria reef-zone trait dataset.

## Files

- `Turb_traits.csv`: Abi's original trait data file.
- `turb_manuscript_reset_analysis.R`: one complete R script that cleans the data, removes `Mid02_t`, runs the analyses, and regenerates outputs.
- `outputs/figures/`: manuscript-style figure exports as PNG and PDF.

Generated CSV summaries are written to `outputs/` when the script runs, but they are ignored by Git to keep the repository light.

## Analyses

The script runs:

- Global PCA
- PERMANOVA
- PERMDISP
- Pairwise PERMANOVA
- Within-zone PCAs
- Univariate ANOVA and Tukey post-hoc tests
- SIMPER-style Euclidean trait contribution analysis
- LDA
- Mantel tests comparing within-zone trait-correlation structure

## Reproducibility Notes

The script uses the final nine-trait manuscript matrix:

`Height_cm`, `SA_DW`, `Prop_blade`, `Toughness_g`, `DW_WW`, `DW_H`, `Prop_holdfast`, `Tensile_kg`, and `Mean_tooth_abundance_per_blade`.

The known outlier `Mid02_t` is removed by default:

```r
remove_outlier_replicate <- TRUE
```

To rerun the analysis, open the folder in R/RStudio and run:

```r
source("turb_manuscript_reset_analysis.R")
```

Required R packages:

- tidyverse
- vegan
- MASS
- patchwork
- ggrepel
