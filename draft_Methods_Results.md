# Methods and Results — draft (Journal of Ecology style)
# Turbinaria functional traits across reef zones and bommie positions
# Numbers verified from analysis script (cat.R), 2026-07-16

---

## Materials and methods

### Study design and sampling

We measured functional traits of the canopy-forming tropical alga *Turbinaria* across three reef zones (crest, mid-reef and fringe) at a single site. To avoid confounding reef zone with vertical position on the bommie, the primary zone comparison was restricted to individuals sampled from the tops of bommies (n = 59 after quality filtering: crest n = 20, mid-reef n = 19, fringe n = 20). One mid-reef individual with an anomalous thickness value was excluded prior to analysis. At mid-reef only, we additionally sampled bommie bottoms, allowing a paired comparison of top versus bottom positions within that zone (complete cases: top n = 19, bottom n = 20).

### Trait measurement and derived variables

For each individual we recorded morphological traits (thallus height, thickness, wet weight, volume, surface area, blade number), mechanical traits (tensile strength, toughness), dentition metrics (tooth counts by thallus region, and tooth densities relative to surface area, blade length and thallus height), dry-mass compartment weights (holdfast, stipe and blades) and composite ratios already present in the data set (surface area:volume, dry:wet mass, surface area:dry mass).

We derived additional traits to emphasise size-independent allocation and shape: mean tooth count across thallus regions; proportional biomass in holdfast, stipe and blades (compartment dry mass / total dry mass); surface area relative to wet mass (SA:WW); and wet mass relative to height (WW:H). The final trait matrix used throughout comprised 20 traits spanning biomechanics, morphology and biomass allocation (including size-standardised shape and dentition metrics). Analyses used individuals with complete, finite values for all 20 traits.

### Multivariate analyses of trait composition and dispersion

We tested whether multivariate trait profiles differed among reef zones using permutational multivariate analysis of variance (PERMANOVA; Anderson 2001) on Euclidean distances among z-scored traits (`adonis2` in vegan; Oksanen et al. 2022), with 999 free permutations, equalising each trait's contribution. As a sensitivity analysis, we also ran PERMANOVA on Bray–Curtis dissimilarities computed from the unstandardized trait matrix. When the omnibus PERMANOVA was significant, we ran pairwise PERMANOVAs among the three zones and controlled the false discovery rate (FDR) across the three comparisons (Benjamini & Hochberg 1995).

To separate differences in multivariate location from differences in within-zone spread, we tested homogeneity of multivariate dispersions (PERMDISP; Anderson 2006) with `betadisper`, applying a sample-size bias correction (Stier et al. 2013), and assessed significance with 999 permutations of residuals (`permutest`; vegan default), including pairwise tests among zones, using the same primary (z-scored Euclidean) and sensitivity (Bray–Curtis) distance matrices.

We visualised trait space with principal component analysis (PCA) on the correlation matrix (traits scaled to unit variance; `rda` in vegan). Relative contributions of each trait to PC1 and PC2 were calculated from squared species scores (scaling = 0), and compared against a null expectation of equal contribution (100% / 20 traits = 5%). As a descriptive complement to PERMDISP, we also calculated functional dispersion (FDis; Laliberté & Legendre 2010) within each zone using `dbFD` (FD package; Laliberté et al. 2014) with traits standardised and functional richness omitted (unstable given more traits than individuals per group).

The same PERMANOVA–PERMDISP–PCA–FDis sequence was applied to the mid-reef top versus bottom comparison, again with z-scored Euclidean distances as primary and Bray–Curtis on raw traits as sensitivity.

### Univariate trait tests

To identify which traits differed among reef zones, each of the 20 traits was tested individually. Where ANOVA residuals were approximately normal (Shapiro–Wilk *P* > 0.05) and group variances were homogeneous (Levene’s test *P* > 0.05), we used one-way ANOVA with Tukey HSD post hoc comparisons. Otherwise we used Kruskal–Wallis tests with Dunn’s post hoc tests (Benjamini–Hochberg adjustment within trait). Omnibus *P*-values across the 20 traits were FDR-corrected. Compact letter displays were assigned so that the lowest-mean group received letter “a” and higher means received later letters; groups sharing a letter were not significantly different. The same adaptive framework was used for top versus bottom comparisons (two groups: Wilcoxon rank-sum when nonparametric assumptions were required).

All analyses were conducted in R (R Core Team).

---

## Results

### Multivariate trait composition across reef zones

Multivariate trait profiles of *Turbinaria* differed strongly among reef zones (PERMANOVA on Euclidean distances among z-scored traits: *F*₂,₅₆ = 14.79, *R*² = 0.346, *P* = 0.001). Pairwise PERMANOVAs indicated that all three zones differed from one another after FDR correction (crest vs mid-reef: *F*₁,₃₇ = 11.78, *R*² = 0.242; crest vs fringe: *F*₁,₃₈ = 17.80, *R*² = 0.319; mid-reef vs fringe: *F*₁,₃₇ = 14.00, *R*² = 0.275; all *P*_adj = 0.001).

Zones also differed in multivariate dispersion (PERMDISP: *F*₂,₅₆ = 3.29, *P* = 0.047). Mean distance to centroid was greatest at the fringe (3.93) and lowest at mid-reef (3.02), with the crest intermediate (3.57). Pairwise PERMDISP tests showed greater dispersion at the fringe than at mid-reef (*P*_perm ≈ 0.022); crest versus mid-reef and crest versus fringe did not differ. Thus reef zones differed in the average location of trait space and, more weakly, in within-zone spread (driven by mid-reef vs fringe).

Sensitivity analyses on Bray–Curtis dissimilarities of unstandardized traits supported the same location conclusions with larger effect sizes (PERMANOVA: *F*₂,₅₆ = 33.27, *R*² = 0.543, *P* = 0.001; all pairwise *P*_adj = 0.001), and a stronger PERMDISP result (*F*₂,₅₆ = 6.33, *P* = 0.003; fringe more dispersed than crest and mid-reef), consistent with high-magnitude traits amplifying multivariate distances when left unstandardized.

PCA of the scaled trait matrix summarised these patterns in two axes explaining 38.6% (PC1) and 19.2% (PC2) of trait variation (57.8% cumulative). PC1 was most strongly associated with wet weight, wet mass relative to height, blade number, mean tooth count, tooth density along the thallus and proportional blade biomass (each contributing >7.5% to PC1; null expectation = 5%). PC2 was dominated by teeth relative to surface area, surface area itself and tooth density along the blade (each >11%). Zone centroids separated along both axes, with fringe individuals tending toward higher PC1 scores and mid-reef individuals toward lower PC2 scores. Descriptive FDis values were similar among zones (crest 4.25, mid-reef 4.16, fringe 4.22), underscoring that the significant PERMDISP result reflects distance-based spread in Bray–Curtis space rather than a large difference in the FDis index alone.

### Univariate trait differences among reef zones

Sixteen of 20 traits differed among reef zones after FDR correction (Table X). The strongest differences were in surface area, wet weight, blade number, height and volume (all ANOVA, *P*_adj ≤ 2.2 × 10⁻⁸). Fringe thalli were consistently smaller and less elaborately branched than crest and mid-reef thalli: mean surface area was 194 cm² at the fringe versus 283 cm² (crest) and 382 cm² (mid-reef); wet weight averaged 13.8 g versus 25.8–26.1 g; blade number 28.7 versus ~45; and height 16.5 cm versus 22.5–24.6 cm. Crest and mid-reef often formed a homogeneous group for these size and architecture traits (shared compact letter), while fringe was distinct and lowest.

Allocation and size-standardised traits also differed. Proportional blade biomass was lower at the fringe (0.63) than at crest and mid-reef (0.72–0.73), whereas proportional stipe biomass was higher at mid-reef and fringe than at the crest. Surface area relative to wet mass (SA:WW) and surface area:volume were higher at mid-reef and fringe than at the crest, and surface area relative to dry mass (SA:DW) followed the same pattern. Dentition metrics differed as well: mean tooth count declined from crest (28.7) to mid-reef (25.0) to fringe (22.3), and several tooth-density metrics were elevated at the crest relative to mid-reef and/or fringe.

Four traits showed no significant zone differences after FDR correction: tensile strength, toughness, proportional holdfast biomass and dry:wet mass ratio (*P*_adj = 0.13–0.42). Thus biomechanical strength and tissue compactness were comparatively conserved across the reef-zone gradient, whereas morphology, architecture, allocation and dentition tracked zone identity.

### Top versus bottom of mid-reef bommies

Within mid-reef, multivariate trait composition differed between bommie tops and bottoms (PERMANOVA, z-scored Euclidean: *F*₁,₃₇ = 7.07, *R*² = 0.161, *P* = 0.001). Multivariate dispersions did not differ (PERMDISP: *F*₁,₃₇ = 2.51, *P* = 0.12), indicating a shift in trait-space location without a change in within-position spread. The Bray–Curtis sensitivity analysis likewise supported a location difference (*F*₁,₃₇ = 20.98, *R*² = 0.362, *P* = 0.001) without a dispersion difference (*F*₁,₃₇ = 1.22, *P* = 0.30). PCA of the mid-reef subset explained 29.9% and 21.7% of variation on PC1 and PC2, respectively (51.6% cumulative). Descriptive FDis was nearly identical for tops and bottoms (4.16 for both).

Eight of 20 traits differed between positions after FDR correction. Bottom-position thalli had higher tooth density relative to surface area and along the blade, but lower surface area (266 vs 382 cm²), wet weight (21.6 vs 26.1 g), volume, SA:WW, WW:H and SA:DW than top-position thalli. Height, blade number, tensile strength, toughness and most biomass proportions did not differ after correction. Together, these results indicate that vertical position on mid-reef bommies reorganises aspects of surface deployment and dentition without altering overall size architecture or mechanics as strongly as the among-zone contrast.

---

## Suggested table / figure callouts (for you to wire in)

- **Table X**: Per-trait tests among reef zones (test used, *P*, *P*_adj, compact letters, means) — matches `results_combined` / `logs/results_zone_traits.csv`.
- **Table Y**: Per-trait top vs bottom tests — `logs/results_tb_traits.csv`.
- **Fig. X**: Univariate panels by trait group (`09_univariate_zones`).
- **Fig. Y**: PCA biplot + contribution bars (`11_pca_zones`, `11_pca_contributions`).
- **Fig. Z**: Top vs bottom univariate panels (`13_univariate_top_bottom`).

## Key citations to add (standard forms)

- Anderson, M.J. (2001) A new method for non-parametric multivariate analysis of variance. *Austral Ecology*, **26**, 32–46.
- Anderson, M.J. (2006) Distance-based tests for homogeneity of multivariate dispersions. *Biometrics*, **62**, 245–253.
- Benjamini, Y. & Hochberg, Y. (1995) Controlling the false discovery rate. *Journal of the Royal Statistical Society B*, **57**, 289–300.
- Laliberté, E. & Legendre, P. (2010) A distance-based framework for measuring functional diversity from multiple traits. *Ecology*, **91**, 299–305.
- Oksanen, J. *et al.* (2022) vegan: Community Ecology Package. R package.
- Stier, A.C. *et al.* (2013) [bias correction for multivariate dispersion / related application — confirm exact Stier et al. citation used by vegan help for `bias.adjust`].
