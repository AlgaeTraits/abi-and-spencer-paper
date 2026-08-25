# 9 Traits Analysis

This folder contains Spencer and Abi's reduced **9 traits analysis** for the *Turbinaria* trait manuscript.

It is intentionally separate from the files that were already in the repository. Caitlin's existing scripts, figures, logs, and draft remain in place at the repository root.

## What This Adds

- `scripts/analysis_9_traits.R`  
  Reproducible R script for the reduced 9-trait workflow.

- `outputs/`  
  CSV outputs from the 9-trait analysis, including PCA eigenvalues/loadings, PERMANOVA, PERMDISP, univariate tests, trait transformations, and redundancy checks.

- `figures/`  
  Manuscript-style figures generated from the 9-trait analysis.

- `manuscript/results_2nd_try.docx`  
  Results draft written from the 9-trait analysis.

- `data/README.md`  
  Notes on the shared raw data file used for this analysis.

## Raw Data

This analysis uses the shared raw data file at the repository root:

`Turb_traits.csv`

That file matches the fixed data file used locally for the 9-trait analysis (`Turb_traits-2.csv`). The raw data file was not moved, renamed, or replaced.

## Retained Traits

The reduced matrix contains:

- `Height_cm`
- `SA_DW`
- `Prop_blade`
- `Toughness_g`
- `DW_WW`
- `WW_H`
- `Prop_holdfast`
- `Tensile_kg`
- `Mean_tooth_abundance_per_blade`

## Comparisons

- `reef_zone_results2`: crest vs mid-reef vs fringe using bommie-top samples only.
- `mid_bommie_results2`: mid-reef bommie top vs bottom.

## Notes

The labels `results2` in file names refer to the version of the reduced analysis that retains mean tooth abundance per blade rather than tooth density per centimetre of blade.

This folder should be read as an added 9-trait analysis, not as a replacement for Caitlin's existing repository materials.
