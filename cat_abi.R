## =============================================================================
## TURBINARIA FUNCTIONAL TRAIT ANALYSIS
## =============================================================================
## Question: do functional traits of Turbinaria differ across reef zones
## (Crest / Mid / Fringe), and how does trait space compare between bommie
## Top and Bottom at the one site sampled at both positions?
##
## Structure of this script (read top to bottom, nothing out of order):
##   1. Setup
##   2. Import & clean data
##   3. Restrict to comparable samples (Top only, for the zone comparison)
##   4. Derive traits
##   5. Build the trait matrix (ONE canonical version, used everywhere below)
##   6. Helper function: per-trait group test + compact letter display (CLD)
##   7. PERMANOVA + PERMDISP: z-scored Euclidean (primary), Bray-Curtis sensitivity
##   8. Per-trait tests: WHICH traits differ, and between which zones?
##   9. Univariate plot: raw points + mean +/- SE + CLD letters  [saved]
##  10. Correlation matrix among traits                          [saved]
##  11. PCA: trait space by zone + contribution bar plot         [saved]
##  12. Functional dispersion (FDis): descriptive trait spread   [saved]
##  13. TOP vs BOTTOM comparison (plots saved alongside zone figs)
##
## Figures write to figures/ as PDF + PNG (created in Setup).
## =============================================================================


## =============================================================================
## 1. SETUP
## =============================================================================

library(tidyverse)
library(vegan)          # PERMANOVA (adonis2), PERMDISP (betadisper), PCA (rda)
library(corrplot)       # trait correlation matrix
library(FD)             # functional dispersion (dbFD)
library(car)            # Levene's test
library(multcompView)   # compact letter displays (multcompLetters / multcompLetters4)
library(dunn.test)      # Dunn's post-hoc test (non-parametric path)
library(patchwork)      # stack zone univariate rows by response pattern
library(ggrepel)        # non-overlapping PCA loading labels

# Figures land in figures/ (created if missing). PDF for print; PNG for slides.
fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE)

# Save a ggplot as PDF + PNG (300 dpi). Returns the PDF path invisibly.
save_fig <- function(plot, filename, width = 10, height = 8) {
  pdf_path <- file.path(fig_dir, paste0(filename, ".pdf"))
  png_path <- file.path(fig_dir, paste0(filename, ".png"))
  ggsave(pdf_path, plot, width = width, height = height)
  ggsave(png_path, plot, width = width, height = height, dpi = 300)
  message("Saved: ", pdf_path, " / ", basename(png_path))
  invisible(pdf_path)
}

## =============================================================================
## 2. IMPORT & CLEAN DATA
## =============================================================================

# Each row = one Turbinaria individual sampled from one reef zone.
turb <- read.csv("C:/Users/Abigail Gretta/Desktop/Abi's Stuff/Moorea/Turb_traits.csv")

# Remove one individual with an anomalously high thickness value for Mid.
turb <- filter(turb, Replicate != "Mid02_t")

# Remove accidental leading/trailing spaces from reef zone names so that,
# e.g., "Fringe" and "Fringe " aren't treated as separate groups.
turb <- turb %>%
  mutate(Reef_area = str_trim(Reef_area))


## =============================================================================
## 3. RESTRICT TO COMPARABLE SAMPLES (Top only)
## =============================================================================
## Habitat position (Top vs Bottom of bommie) can influence morphology
## independently of reef zone. Restricting the zone comparison to a single
## position (Top) removes that source of variation, so any differences we
## find across Crest/Mid/Fringe aren't confounded by position.
## (Bottom-position samples exist only for one site - see Section 13.)

turb1 <- turb %>%
  filter(Bommie == "Top")

# Reef zone as an ordered factor, used consistently in every plot/model below.
# Display / axis order: Fringe -> Mid -> Crest (across-reef gradient).
turb1$Reef_area <- factor(turb1$Reef_area, levels = c("Fringe", "Mid", "Crest"))


## =============================================================================
## 4. DERIVE TRAITS
## =============================================================================

turb1 <- turb1 %>%
  mutate(
    # --- Dentition -------------------------------------------------------
    # Average tooth counts across blade regions. Top/middle/bottom of a
    # thallus can differ slightly, but we care about overall dentition
    # intensity per individual, not within-individual spatial variation.
    Teeth_avg = rowMeans(
      dplyr::select(., Bottom_total_teeth, Middle_total_teeth, Top_total_teeth),
      na.rm = TRUE
    ),
    
    # --- Biomass allocation ------------------------------------------------
    # Dry-weight components as proportions of total dry mass, rather than
    # absolute masses (which are driven mostly by overall thallus size).
    # Describes allocation strategy: how biomass is split between holdfast,
    # stipe, and blades.
    Prop_holdfast = DW_Holdfast / DW_total,
    Prop_stipe    = DW_Stipe    / DW_total,
    Prop_blades   = DW_Blades   / DW_total,
    
    # --- Size-standardized shape metrics ------------------------------------
    # Describe shape/structure independent of absolute size - more
    # ecologically informative than raw size when comparing across a
    # reef-zone gradient.
    SA_WW = SA_cm2 / Wet_weight_g,     # surface area relative to mass
    WW_H  = Wet_weight_g / Height_cm   # mass relative to thallus height
  )


## =============================================================================
## 5. BUILD THE TRAIT MATRIX (canonical version - reused in every section below)
## =============================================================================
## Excluded from this matrix: metadata (site/replicate/zone), raw compartment
## masses (converted to proportions above), and individual tooth counts
## (represented by Teeth_avg). Traits are selected by NAME, not column index,
## so this survives any reordering of the source CSV.

trait_names <- c(
  # morphology
  "Height_cm", "Thick_cm", "Wet_weight_g", "Vol_ml", "SA_cm2",
  # mechanics
  "Tensile_kg", "Toughness_g",
  # size-standardized shape
  "SA_V", "SA_WW", "WW_H",
  # biomass allocation
  "Prop_holdfast", "Prop_stipe", "Prop_blades",
  # dentition
  "Teeth_avg", "Tooth_SA", "Tooth_cm_blade", "Tooth_cm_thallus",
  # architecture
  "Blade_num",
  # compactness
  "DW_WW", "SA_DW"
)

# Trait_group lookup (functional categories) + Pattern for zone-panel layout.
trait_groups <- tibble::tribble(
  ~Trait,              ~Trait_group,
  "Height_cm",         "Morphology",
  "Thick_cm",          "Morphology",
  "Wet_weight_g",      "Morphology",
  "Vol_ml",            "Morphology",
  "SA_cm2",            "Morphology",
  "Tensile_kg",        "Biomechanics",
  "Toughness_g",       "Biomechanics",
  "SA_V",              "Biomass allocation",
  "SA_WW",             "Biomass allocation",
  "WW_H",              "Biomass allocation",
  "Prop_holdfast",     "Biomass allocation",
  "Prop_stipe",        "Biomass allocation",
  "Prop_blades",       "Biomass allocation",
  "Teeth_avg",         "Morphology",
  "Tooth_SA",          "Biomass allocation",
  "Tooth_cm_blade",    "Biomass allocation",
  "Tooth_cm_thallus",  "Biomass allocation",
  "Blade_num",         "Morphology",
  "DW_WW",             "Biomass allocation",
  "SA_DW",             "Biomass allocation"
)

# Zone univariate figure: panels ordered by Fringe->Crest response pattern.
# Letters (a.), b.), ...) follow this order.
pattern_order <- c(
  "Increase Fringe to Crest",
  "Decrease Fringe to Crest",
  "Non-monotonic / unimodal",
  "No significant difference"
)

trait_patterns <- tibble::tribble(
  ~Trait,              ~Pattern,
  # --- Increase Fringe -> Crest ---
  "Teeth_avg",         "Increase Fringe to Crest",
  "Blade_num",         "Increase Fringe to Crest",
  "Prop_blades",       "Increase Fringe to Crest",
  "Thick_cm",          "Increase Fringe to Crest",
  "WW_H",              "Increase Fringe to Crest",
  "Tooth_cm_thallus",  "Increase Fringe to Crest",
  "Wet_weight_g",      "Increase Fringe to Crest",
  "Height_cm",         "Increase Fringe to Crest",
  "Vol_ml",            "Increase Fringe to Crest",
  # --- Decrease Fringe -> Crest ---
  "Prop_stipe",        "Decrease Fringe to Crest",
  "SA_WW",             "Decrease Fringe to Crest",
  "SA_V",              "Decrease Fringe to Crest",
  "SA_DW",             "Decrease Fringe to Crest",
  # --- Weird / unimodal ---
  "SA_cm2",            "Non-monotonic / unimodal",
  "Tooth_SA",          "Non-monotonic / unimodal",
  "Tooth_cm_blade",    "Non-monotonic / unimodal",
  # --- No FDR-significant zone difference ---
  "Tensile_kg",        "No significant difference",
  "Toughness_g",       "No significant difference",
  "Prop_holdfast",     "No significant difference",
  "DW_WW",             "No significant difference"
) %>%
  mutate(
    Pattern = factor(Pattern, levels = pattern_order),
    .row = dplyr::row_number()
  )

trait_plot_order <- trait_patterns %>%
  arrange(Pattern, .row) %>%
  pull(Trait)

# Publication display names (axis- and panel-friendly).
trait_labels <- c(
  Height_cm        = "Height (cm)",
  Thick_cm         = "Thickness (cm)",
  Wet_weight_g     = "Wet weight (g)",
  Vol_ml           = "Volume (ml)",
  SA_cm2           = "Surface area (cm\u00b2)",
  Tensile_kg       = "Tensile strength (kg)",
  Toughness_g      = "Toughness (g)",
  SA_V             = "SA:V",
  SA_WW            = "SA:WW",
  WW_H             = "WW:H",
  Prop_holdfast    = "Prop. holdfast",
  Prop_stipe       = "Prop. stipe",
  Prop_blades      = "Prop. blades",
  Teeth_avg        = "Mean teeth",
  Tooth_SA         = "Teeth:SA",
  Tooth_cm_blade   = "Teeth cm^-1 blade",
  Tooth_cm_thallus = "Teeth cm^-1 thallus",
  Blade_num        = "Blade number",
  DW_WW            = "DW:WW",
  SA_DW            = "SA:DW"
)

panel_labels <- setNames(
  paste0(letters[seq_along(trait_plot_order)], ".) ", trait_labels[trait_plot_order]),
  trait_plot_order
)

# Shared publication theme for faceted univariate panels.
theme_trait_panels <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", hjust = 0, size = rel(0.95)),
      axis.text = element_text(color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      # Box each panel; suppress classic axis lines so the border isn't doubled.
      axis.line = element_blank(),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      plot.margin = margin(6, 8, 6, 6)
    )
}

zone_colors <- c("Fringe" = "#009E73", "Mid" = "#56B4E9", "Crest" = "#E69F00")
bommie_colors <- c("Top" = "#E69F00", "Bottom" = "#56B4E9")

# Shared PCA biplot theme (publication).
theme_pca <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.line = element_line(linewidth = 0.4, color = "black"),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      legend.title = element_text(face = "bold", color = "black"),
      legend.text = element_text(color = "black"),
      legend.position = "bottom",
      legend.background = element_blank(),
      plot.margin = margin(8, 10, 8, 8)
    )
}

# Percent variance explained by each PC from a vegan rda/PCA object.
pca_var_pct <- function(pca_obj) {
  eig <- pca_obj$CA$eig
  100 * eig / sum(eig)
}

# Full trait matrix, numeric, with only complete/finite rows retained.
# `keep` is the single alignment mask used everywhere below - traits,
# reef zone labels, and sample IDs are all subset with it together, so
# they can never fall out of sync.
traits_all <- turb1 %>%
  dplyr::select(all_of(trait_names)) %>%
  mutate(across(everything(), as.numeric))

keep <- complete.cases(traits_all) &
  apply(traits_all, 1, function(x) all(is.finite(x)))

traits    <- traits_all[keep, , drop = FALSE]
reef_zone <- turb1$Reef_area[keep]
sample_id <- turb1$Replicate[keep]

rownames(traits) <- sample_id
names(reef_zone) <- sample_id

cat(sprintf("Retained %d of %d individuals with complete trait data.\n",
            nrow(traits), nrow(traits_all)))


## =============================================================================
## 6. HELPER: per-trait group comparison + compact letter display (CLD)
## =============================================================================
## Chooses the test automatically, per trait:
##   - PARAMETRIC path: ANOVA + Tukey HSD, used when residuals are
##     approximately normal (Shapiro-Wilk) AND variances are approximately
##     equal across groups (Levene's test).
##   - NON-PARAMETRIC path: used when either assumption is violated.
##     - >2 groups: Kruskal-Wallis + Dunn's post-hoc (BH-adjusted).
##       (Using Kruskal-Wallis here, not Kolmogorov-Smirnov: K-S compares
##       whether two distributions have the same shape/location, which
##       isn't built for a >2-group, ANOVA-style comparison. Kruskal-Wallis
##       is the standard non-parametric substitute for a 1-way ANOVA.)
##     - exactly 2 groups: Wilcoxon rank-sum test directly. dunn.test is
##       built as a post-hoc for Kruskal-Wallis across >2 groups and its
##       internal matrix indexing errors out with exactly 2 groups (this
##       is a dunn.test limitation, not a data problem) - Wilcoxon is the
##       natural non-parametric 2-group test and gives an equivalent result
##       to what a single Dunn comparison would anyway.
##
## Both paths are converted into a compact letter display (CLD): groups
## sharing a letter are NOT significantly different from one another. This
## is what gets read off the plot in Section 9, instead of a raw post-hoc
## printout.
##
## Letter ORDERING: after letters are assigned from the post-hoc, they are
## remapped so the alphabet tracks ascending group means - the lowest-mean
## group gets "a", higher means get later letters ("b", "c", ...). Shared
## letters (e.g. "ab") still mean "not significantly different"; traits
## with no pairwise differences stay "a"/"a"/"a".
##
## Returns a list with:
##   $summary - one row per trait: test used, omnibus p-value, assumption
##              check p-values
##   $letters - one row per trait x group: CLD letter for that group

# Remap CLD letter characters so alphabet order follows ascending means.
align_cld_by_means <- function(lv, means) {
  means <- means[names(lv)]
  chars <- sort(unique(unlist(strsplit(unname(lv), "", fixed = TRUE))))
  chars <- chars[chars %in% letters]
  if (length(chars) == 0L) return(lv)
  
  char_mean <- sapply(chars, function(ch) {
    min(means[grepl(ch, lv, fixed = TRUE)], na.rm = TRUE)
  })
  remap <- setNames(letters[seq_along(chars)], names(sort(char_mean)))
  
  setNames(
    vapply(lv, function(s) {
      ch <- strsplit(s, "", fixed = TRUE)[[1]]
      paste(sort(remap[ch]), collapse = "")
    }, character(1)),
    names(lv)
  )
}

# Pairwise PERMANOVA on a distance matrix + grouping factor; FDR across pairs.
pairwise_permanova <- function(dist_obj, group) {
  group <- droplevels(as.factor(group))
  pairs <- utils::combn(levels(group), 2, simplify = FALSE)
  purrr::map_dfr(pairs, function(pair) {
    keep_pair <- group %in% pair
    dist_pair <- as.dist(as.matrix(dist_obj)[keep_pair, keep_pair])
    group_pair <- droplevels(group[keep_pair])
    res <- adonis2(dist_pair ~ group_pair)
    tibble::tibble(
      comparison = paste(pair, collapse = " vs "),
      df1 = res$Df[1],
      df2 = res$Df[2],
      F = res$F[1],
      R2 = res$R2[1],
      p = res[["Pr(>F)"]][1]
    )
  }) %>%
    mutate(
      p_adj = p.adjust(p, method = "fdr"),
      sig   = p_adj < 0.05
    ) %>%
    arrange(p_adj)
}

compare_trait_by_group <- function(trait_name, trait_matrix, group) {
  
  df  <- tibble(Value = trait_matrix[[trait_name]], Group = group)
  means <- tapply(df$Value, as.character(df$Group), mean, na.rm = TRUE)
  mod <- aov(Value ~ Group, data = df)
  
  shapiro_p <- tryCatch(shapiro.test(residuals(mod))$p.value, error = function(e) NA)
  levene_p  <- tryCatch(car::leveneTest(Value ~ Group, data = df)[1, "Pr(>F)"],
                        error = function(e) NA)
  assumptions_ok <- isTRUE(shapiro_p > 0.05) && isTRUE(levene_p > 0.05)
  
  if (assumptions_ok) {
    
    ## --- Parametric: ANOVA + Tukey HSD -----------------------------------
    smry   <- summary(mod)[[1]]
    omni_p <- smry["Group", "Pr(>F)"]
    
    tukey       <- TukeyHSD(mod)
    letters_obj <- multcompView::multcompLetters4(mod, tukey)
    lv          <- letters_obj$Group$Letters
    lv          <- align_cld_by_means(lv, means)
    
    letters_df <- tibble(Group = names(lv), Letters = as.character(lv))
    test_used  <- "ANOVA + Tukey"
    
  } else if (nlevels(droplevels(as.factor(df$Group))) == 2) {
    
    ## --- Non-parametric, 2 groups: Wilcoxon rank-sum ----------------------
    wt     <- wilcox.test(Value ~ Group, data = df)
    omni_p <- wt$p.value
    
    # Assign a -> lowest mean, b -> highest mean when significant.
    ord <- names(sort(means))
    lv <- if (omni_p < 0.05) {
      setNames(c("a", "b"), ord)
    } else {
      setNames(rep("a", length(ord)), ord)
    }
    
    letters_df <- tibble(Group = names(lv), Letters = lv)
    test_used  <- "Wilcoxon rank-sum"
    
  } else {
    
    ## --- Non-parametric, >2 groups: Kruskal-Wallis + Dunn's test ----------
    kw     <- kruskal.test(Value ~ Group, data = df)
    omni_p <- kw$p.value
    
    dunn <- dunn.test::dunn.test(df$Value, df$Group, method = "bh",
                                 table = FALSE, list = FALSE)
    pvals <- dunn$P.adjusted
    names(pvals) <- gsub(" ", "", dunn$comparisons)   # e.g. "Crest-Fringe"
    
    lv <- multcompView::multcompLetters(pvals)$Letters
    lv <- align_cld_by_means(lv, means)
    letters_df <- tibble(Group = names(lv), Letters = as.character(lv))
    test_used  <- "Kruskal-Wallis + Dunn"
  }
  
  list(
    summary = tibble(
      Trait = trait_name, test = test_used, omnibus_p = omni_p,
      shapiro_p = shapiro_p, levene_p = levene_p, assumptions_ok = assumptions_ok
    ),
    letters = letters_df %>% mutate(Trait = trait_name)
  )
}


## =============================================================================
## 7. PERMANOVA + PERMDISP: location vs dispersion of trait space by zone
## =============================================================================
## Community-level (multivariate) tests - complement the per-trait tests in
## Section 8, which tell you WHICH individual traits differ.
##
##   PERMANOVA (adonis2): do zones differ in LOCATION (centroids) of trait
##     profiles?
##   PERMDISP (betadisper): do zones differ in DISPERSION (spread around
##     each group's centroid)? Anderson's multivariate Levene analogue.
##
## Read them together: a significant PERMANOVA can be driven by location,
## dispersion, or both. PERMDISP is the companion check that separates those.
##
## PRIMARY: z-scored traits + Euclidean (equalizes trait contributions;
##   natural companion to scaled PCA in Section 11).
## SENSITIVITY: raw traits + Bray-Curtis (scale-sensitive; for comparison).

## --- 7A. PRIMARY: z-scored traits + Euclidean --------------------------------

traits_z     <- scale(traits)
trait_dist   <- vegdist(traits_z, method = "euclidean")
permanova_zone <- adonis2(trait_dist ~ reef_zone)
permanova_zone

# Pairwise PERMANOVA; FDR across the three zone pairs.
# Top vs Bottom (Section 13b) has only two groups, so the omnibus there
# already IS the pairwise test - no follow-up needed.
permanova_pairs <- pairwise_permanova(trait_dist, reef_zone)
permanova_pairs

disp_zone <- betadisper(trait_dist, reef_zone, bias.adjust = TRUE)
disp_zone
permutest_zone <- permutest(disp_zone, pairwise = TRUE)
permutest_zone
# Optional visuals:
# plot(disp_zone); boxplot(disp_zone)

## --- 7B. SENSITIVITY: raw traits + Bray-Curtis -------------------------------

trait_dist_bray     <- vegdist(traits, method = "bray")
permanova_zone_bray <- adonis2(trait_dist_bray ~ reef_zone)
permanova_zone_bray

permanova_pairs_bray <- pairwise_permanova(trait_dist_bray, reef_zone)
permanova_pairs_bray

disp_zone_bray <- betadisper(trait_dist_bray, reef_zone, bias.adjust = TRUE)
disp_zone_bray
permutest_zone_bray <- permutest(disp_zone_bray, pairwise = TRUE)
permutest_zone_bray


## =============================================================================
## 8. PER-TRAIT TESTS: WHICH traits differ, and between which zones?
## =============================================================================
## Runs compare_trait_by_group() (Section 6) once per trait as an
## independent screen across ~20 traits, with FDR (Benjamini-Hochberg)
## correction applied to the omnibus p-values across that family of tests.
## Each trait's within-trait pairwise comparisons (Tukey or Dunn) get their
## own separate correction, appropriate to that pairwise test.

trait_tests <- purrr::map(trait_names, ~ compare_trait_by_group(.x, traits, reef_zone))

anova_results <- purrr::map_dfr(trait_tests, "summary") %>%
  mutate(
    p_adj = p.adjust(omnibus_p, method = "fdr"),
    sig   = p_adj < 0.05
  ) %>%
  arrange(p_adj)

anova_results
# columns: test = which path was used for that trait; omnibus_p = raw
# ANOVA/KW p-value; p_adj = FDR-corrected across all traits; shapiro_p /
# levene_p = assumption checks (< 0.05 triggered the non-parametric path);
# sig = FDR-corrected significance call.

cld_all <- purrr::map_dfr(trait_tests, "letters") %>%
  rename(Reef_area = Group)

cld_wide <- cld_all %>%
  pivot_wider(names_from = Reef_area, values_from = Letters)

# Single combined table, sorted by p_adj, so the significance call and the
# CLD letters for each trait sit on the same row - no more cross-referencing
# two differently-sorted tables by eye.
results_combined <- anova_results %>%
  left_join(cld_wide, by = "Trait") %>%
  arrange(p_adj)

results_combined
# Groups sharing a letter (Crest/Mid/Fringe columns) are NOT significantly
# different from each other WITHIN that trait. Letters are ordered by ascending
# group mean (lowest = "a", highest = later letter). Note: `sig` reflects the
# FDR-corrected omnibus test across all 20 traits, while the letters come
# from a separate within-trait correction (Tukey or Dunn's BH across that
# trait's 3 pairs) - these CAN diverge (an FDR-significant trait with no
# single pairwise letter difference is the classic "significant omnibus,
# no significant post-hoc pair" case), so it's worth reading both columns
# rather than only the `sig` flag.


## =============================================================================
## 9. UNIVARIATE PLOT: raw points + mean +/- SE + compact letter display
## =============================================================================
## X-axis: Fringe -> Mid -> Crest. Panels stacked by response pattern
## (increase / decrease / non-monotonic / no difference), re-lettered a-t.

trait_long <- traits %>%
  mutate(Reef_area = reef_zone, SampleID = sample_id) %>%
  pivot_longer(cols = all_of(trait_names), names_to = "Trait", values_to = "Value") %>%
  left_join(trait_groups, by = "Trait") %>%
  left_join(dplyr::select(trait_patterns, Trait, Pattern), by = "Trait") %>%
  mutate(Panel = factor(Trait, levels = trait_plot_order,
                        labels = panel_labels[trait_plot_order]))

trait_summary <- trait_long %>%
  group_by(Reef_area, Trait, Panel, Pattern) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    SD   = sd(Value, na.rm = TRUE),
    N    = sum(!is.na(Value)),
    SE   = SD / sqrt(N),
    .groups = "drop"
  )

# CLD label y-position: placed just above the highest point observed for
# that trait/zone, offset by a fraction of that trait's own value range
# (facets use free_y scales, so the offset has to be computed per trait,
# not globally, or labels will sit at the wrong height in most panels).
trait_range <- trait_long %>%
  group_by(Trait, Panel) %>%
  summarise(y_range = max(Value, na.rm = TRUE) - min(Value, na.rm = TRUE), .groups = "drop")

label_pos <- trait_long %>%
  group_by(Trait, Panel, Reef_area, Pattern) %>%
  summarise(y_max = max(Value, na.rm = TRUE), .groups = "drop") %>%
  left_join(trait_range, by = c("Trait", "Panel")) %>%
  mutate(y_label = y_max + 0.12 * y_range) %>%
  left_join(cld_all, by = c("Trait", "Reef_area"))

# Invisible placeholder with the same footprint as a real trait plot
# (axes + title space), so short bands don't stretch remaining facets.
make_empty_zone_panel <- function() {
  blank_df <- data.frame(
    Reef_area = factor(c("Fringe", "Mid", "Crest"),
                       levels = c("Fringe", "Mid", "Crest")),
    Value = c(0, 0.5, 1)
  )
  ggplot(blank_df, aes(x = Reef_area, y = Value)) +
    geom_blank() +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    theme_trait_panels() +
    theme(
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(color = NA, face = "bold", size = 9.5, hjust = 0),
      plot.margin = margin(4, 6, 4, 6)
    ) +
    labs(x = NULL, y = NULL, title = ".")  # title reserves vertical space; color NA
}

make_zone_one_panel <- function(panel_level, tl_all, ts_all, lp_all) {
  tl <- tl_all %>% filter(Panel == panel_level)
  ts <- ts_all %>% filter(Panel == panel_level)
  lp <- lp_all %>% filter(Panel == panel_level)

  ggplot() +
    geom_jitter(data = tl,
                aes(x = Reef_area, y = Value, colour = Reef_area),
                width = 0.12, alpha = 0.55, size = 1.4,
                shape = 16) +
    geom_errorbar(data = ts,
                  aes(x = Reef_area, ymin = Mean - SE, ymax = Mean + SE),
                  width = 0.15, linewidth = 0.45, color = "black") +
    geom_point(data = ts,
               aes(x = Reef_area, y = Mean),
               size = 2.2, shape = 21, fill = "white", color = "black",
               stroke = 0.7) +
    geom_text(data = lp,
              aes(x = Reef_area, y = y_label, label = Letters),
              fontface = "bold", size = 3.2, colour = "black",
              vjust = 0) +
    scale_colour_manual(values = zone_colors, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    theme_trait_panels() +
    labs(x = NULL, y = NULL, title = as.character(panel_level)) +
    theme(
      plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
      plot.margin = margin(4, 6, 4, 6)
    )
}

make_zone_pattern_row <- function(pattern_name, ncol = 5) {
  tl <- trait_long %>% filter(Pattern == pattern_name)
  ts <- trait_summary %>% filter(Pattern == pattern_name)
  lp <- label_pos %>% filter(Pattern == pattern_name)
  panels_in_order <- levels(droplevels(tl$Panel))

  panel_plots <- lapply(panels_in_order, make_zone_one_panel,
                        tl_all = tl, ts_all = ts, lp_all = lp)

  n_pad <- (ncol - (length(panel_plots) %% ncol)) %% ncol
  if (n_pad > 0) {
    panel_plots <- c(panel_plots, rep(list(make_empty_zone_panel()), n_pad))
  }

  wrap_plots(panel_plots, ncol = ncol, widths = rep(1, ncol)) +
    plot_annotation(
      title = pattern_name,
      theme = theme(plot.title = element_text(face = "bold", size = 11, hjust = 0))
    )
}

zone_rows <- lapply(pattern_order, make_zone_pattern_row)
# Relative heights ~ number of facet rows in each band (ceiling(n/5)).
zone_rel_heights <- vapply(pattern_order, function(p) {
  ceiling(sum(trait_patterns$Pattern == p) / 5)
}, numeric(1))

p_univar_zone <- wrap_plots(zone_rows, ncol = 1, heights = zone_rel_heights) +
  plot_annotation(
    caption = "Reef zone (Fringe → Mid → Crest)",
    theme = theme(plot.caption = element_text(hjust = 0.5, size = 10))
  )

p_univar_zone
save_fig(p_univar_zone, "09_univariate_zones", width = 14, height = 12)


## =============================================================================
## 10. CORRELATION MATRIX AMONG TRAITS
## =============================================================================
## Checked BEFORE the PCA below - highly correlated traits are expected to
## load together on the same PC axis, which helps interpret that ordination.

cor_mat <- cor(traits, use = "pairwise.complete.obs")

# corrplot is base graphics - open devices explicitly (not a ggplot).
png(file.path(fig_dir, "10_trait_correlation.png"),
    width = 8, height = 8, units = "in", res = 300)
corrplot(cor_mat, method = "square", type = "upper", order = "hclust",
         addCoef.col = "black", number.cex = 0.5, tl.cex = 0.7, diag = FALSE)
dev.off()

pdf(file.path(fig_dir, "10_trait_correlation.pdf"), width = 8, height = 8)
corrplot(cor_mat, method = "square", type = "upper", order = "hclust",
         addCoef.col = "black", number.cex = 0.5, tl.cex = 0.7, diag = FALSE)
dev.off()
message("Saved: ", file.path(fig_dir, "10_trait_correlation.pdf / .png"))

# Also draw in the interactive device when running interactively.
corrplot(cor_mat, method = "square", type = "upper", order = "hclust",
         addCoef.col = "black", number.cex = 0.5, tl.cex = 0.7, diag = FALSE)


## =============================================================================
## 11. PCA: visualize overall trait space by reef zone
## =============================================================================

pca <- rda(traits, scale = TRUE)
summary(pca)   # check cumulative variance explained by PC1-2 etc.
pca_pct <- pca_var_pct(pca)

site_scores <- as.data.frame(scores(pca, display = "sites", scaling = 2))
site_scores$Reef_area <- reef_zone

loadings <- as.data.frame(scores(pca, display = "species", scaling = 2))
loadings$Trait <- rownames(loadings)
loadings$Label <- trait_labels[loadings$Trait]

# Rescale loading arrows so they're visible at the same scale as the sample
# points (arrows are otherwise usually much smaller/larger than the site
# score spread and hard to read).
mult <- 0.75 * min(
  (max(site_scores$PC1) - min(site_scores$PC1)) / (max(loadings$PC1) - min(loadings$PC1)),
  (max(site_scores$PC2) - min(site_scores$PC2)) / (max(loadings$PC2) - min(loadings$PC2))
)
loadings <- loadings %>% mutate(PC1 = PC1 * mult, PC2 = PC2 * mult)

# Convex hulls (rather than confidence ellipses) show the full extent of
# each zone's occupied trait space.
hulls <- site_scores %>%
  group_by(Reef_area) %>%
  slice(chull(PC1, PC2))

p_pca_zone <- ggplot(site_scores, aes(PC1, PC2)) +
  geom_polygon(data = hulls, aes(fill = Reef_area, group = Reef_area),
               alpha = 0.12, color = "grey30", linewidth = 0.45) +
  geom_point(aes(color = Reef_area), size = 2.4, alpha = 0.85) +
  geom_segment(data = loadings,
               aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
               color = "grey20", linewidth = 0.35, alpha = 0.85) +
  ggrepel::geom_text_repel(
    data = loadings, aes(x = PC1, y = PC2, label = Label),
    size = 3, color = "grey10", max.overlaps = 40,
    box.padding = 0.28, point.padding = 0.15,
    segment.color = "grey70", segment.size = 0.2,
    min.segment.length = 0.1, seed = 1
  ) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "grey60") +
  scale_color_manual(values = zone_colors, name = "Reef zone") +
  scale_fill_manual(values = zone_colors, name = "Reef zone") +
  coord_equal() +
  theme_pca() +
  labs(
    x = sprintf("PC1 (%.1f%%)", pca_pct[1]),
    y = sprintf("PC2 (%.1f%%)", pca_pct[2])
  )

p_pca_zone
save_fig(p_pca_zone, "11_pca_zones", width = 7.5, height = 7)

## --- Trait contributions to PC1 / PC2 ---------------------------------------
## Relative contribution (%) of each trait to an axis = squared loading on
## that axis, as a share of the sum of squared loadings (scaling = 0).
## Horizontal line = null expectation if all traits contributed equally
## (100 / n_traits). Traits above the line disproportionately drive that PC.
## Each PC panel is ordered independently (high -> low contribution).

loadings0 <- as.data.frame(scores(pca, display = "species", scaling = 0))
loadings0$Trait <- rownames(loadings0)

contrib_df <- loadings0 %>%
  mutate(
    contrib_PC1 = 100 * (PC1^2 / sum(PC1^2)),
    contrib_PC2 = 100 * (PC2^2 / sum(PC2^2)),
    Label = trait_labels[Trait]
  ) %>%
  dplyr::select(Trait, Label, contrib_PC1, contrib_PC2) %>%
  pivot_longer(cols = starts_with("contrib_"),
               names_to = "Axis", values_to = "Contribution",
               names_prefix = "contrib_") %>%
  mutate(
    Axis = factor(
      Axis,
      levels = c("PC1", "PC2"),
      labels = c(sprintf("PC1 (%.1f%%)", pca_pct[1]),
                 sprintf("PC2 (%.1f%%)", pca_pct[2]))
    )
  ) %>%
  mutate(Label_axis = paste(Label, Axis, sep = "___")) %>%
  group_by(Axis) %>%
  mutate(Label_axis = forcats::fct_reorder(Label_axis, Contribution, .desc = TRUE)) %>%
  ungroup()

avg_contrib <- 100 / nrow(loadings0)

p_pca_contrib <- ggplot(contrib_df, aes(x = Label_axis, y = Contribution)) +
  geom_col(fill = "grey35", width = 0.75) +
  geom_hline(yintercept = avg_contrib, linetype = 2, color = "#B22222",
             linewidth = 0.6) +
  facet_wrap(~Axis, nrow = 1, scales = "free") +
  scale_x_discrete(labels = function(x) sub("___.*$", "", x)) +
  theme_classic(base_size = 10) +
  labs(x = NULL, y = "Contribution (%)",
       title = "Trait contributions to PCA axes",
       subtitle = sprintf("Dashed line = null expectation (100/%d = %.1f%%)",
                          nrow(loadings0), avg_contrib)) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9, color = "grey30"),
    plot.title = element_text(face = "bold")
  )

p_pca_contrib
save_fig(p_pca_contrib, "11_pca_contributions", width = 11, height = 5)


## =============================================================================
## 12. FUNCTIONAL DISPERSION (FDis) ACROSS REEF ZONES
## =============================================================================
## FDis (FD::dbFD) summarizes how spread out individuals are in multivariate
## trait space, per zone - a single descriptive number per zone. The formal
## test of whether dispersions differ among zones is PERMDISP in Section 7
## (betadisper on the primary z-scored Euclidean distances). FDis is kept
## as a complementary functional-diversity summary, not a substitute for it.

fdis_vals <- purrr::map(levels(reef_zone), function(g) {
  x <- traits[reef_zone == g, , drop = FALSE]
  if (nrow(x) < 3) return(NA)   # dbFD needs at least a few individuals per group
  # calc.FRic = FALSE intentionally (FRic needs a convex hull in trait
  # space, which is unstable with more traits than individuals per group
  # here) - dbFD prints an informational "FDiv: Cannot be computed..."
  # message as a result, which is expected and suppressed below since FDis
  # itself doesn't depend on FRic/FDiv.
  suppressMessages(dbFD(x = x, calc.FRic = FALSE, stand.x = TRUE)$FDis)
})
names(fdis_vals) <- levels(reef_zone)

fdis_df <- tibble(Reef_area = names(fdis_vals), FDis = as.numeric(fdis_vals))

p_fdis_zone <- ggplot(fdis_df, aes(x = Reef_area, y = FDis, fill = Reef_area)) +
  geom_col(alpha = 0.7) +
  geom_point(size = 3) +
  theme_bw() +
  scale_fill_manual(values = zone_colors) +
  labs(x = "Reef Zone", y = "Functional Dispersion (FDis)") +
  theme(legend.position = "none")

p_fdis_zone
save_fig(p_fdis_zone, "12_fdis_zones", width = 5, height = 4)


## =============================================================================
## 13. TOP vs BOTTOM COMPARISON (site sampled at both positions)
## =============================================================================
## Only one site was sampled at both bommie positions. This mirrors Sections
## 5, 7-12 above (trait matrix -> PERMANOVA + PERMDISP -> per-trait tests +
## CLD -> univariate plot -> PCA -> FDis) but grouped by Bommie (Top/Bottom)
## instead of Reef_area, restricted to that one site. Reuses the same
## compare_trait_by_group() helper from Section 6.
##
## ASSUMPTION: that site is Reef_area == "Mid" - update the filter below if
## a different zone is the one that has both positions.

turb_tb <- turb %>%
  filter(Reef_area == "Mid") %>%
  mutate(
    Teeth_avg = rowMeans(
      dplyr::select(., Bottom_total_teeth, Middle_total_teeth, Top_total_teeth),
      na.rm = TRUE
    ),
    Prop_holdfast = DW_Holdfast / DW_total,
    Prop_stipe    = DW_Stipe    / DW_total,
    Prop_blades   = DW_Blades   / DW_total,
    SA_WW = SA_cm2 / Wet_weight_g,
    WW_H  = Wet_weight_g / Height_cm
  )

turb_tb$Bommie <- factor(turb_tb$Bommie, levels = c("Top", "Bottom"))

## --- 13a. Trait matrix (Top vs Bottom) --------------------------------------

traits_tb_all <- turb_tb %>%
  dplyr::select(all_of(trait_names)) %>%
  mutate(across(everything(), as.numeric))

keep_tb <- complete.cases(traits_tb_all) &
  apply(traits_tb_all, 1, function(x) all(is.finite(x)))

traits_tb    <- traits_tb_all[keep_tb, , drop = FALSE]
bommie_group <- turb_tb$Bommie[keep_tb]
sample_id_tb <- turb_tb$Replicate[keep_tb]

rownames(traits_tb) <- sample_id_tb
names(bommie_group) <- sample_id_tb

cat(sprintf("Top vs Bottom comparison: n = %d (Top) vs n = %d (Bottom).\n",
            sum(bommie_group == "Top"), sum(bommie_group == "Bottom")))
# NOTE: check this printed sample size before trusting the tests below -
# Top/Bottom at a single site will have a much smaller n than the
# three-zone comparison, and PERMANOVA / PERMDISP / dbFD all get unstable
# at low n. Small n per group also makes the Shapiro-Wilk / Levene checks in
# compare_trait_by_group() less reliable, so expect more traits to route
# to the Kruskal-Wallis + Dunn path here than in Section 8.

## --- 13b. PERMANOVA + PERMDISP (Top vs Bottom) -------------------------------
## Same companion-pair logic as Section 7: PERMANOVA = location,
## PERMDISP = dispersion. Caution: low n at a single site makes both
## (especially betadisper centroids) less stable - check the n printed in 13a.
## PRIMARY: z-scored Euclidean; SENSITIVITY: raw Bray-Curtis.

## 13bA. PRIMARY: z-scored Euclidean
traits_tb_z  <- scale(traits_tb)
tb_dist      <- vegdist(traits_tb_z, method = "euclidean")
permanova_tb <- adonis2(tb_dist ~ bommie_group)
permanova_tb

disp_tb <- betadisper(tb_dist, bommie_group, bias.adjust = TRUE)
disp_tb
permutest_tb <- permutest(disp_tb, pairwise = TRUE)
permutest_tb

## 13bB. SENSITIVITY: raw Bray-Curtis
tb_dist_bray      <- vegdist(traits_tb, method = "bray")
permanova_tb_bray <- adonis2(tb_dist_bray ~ bommie_group)
permanova_tb_bray

disp_tb_bray <- betadisper(tb_dist_bray, bommie_group, bias.adjust = TRUE)
disp_tb_bray
permutest_tb_bray <- permutest(disp_tb_bray, pairwise = TRUE)
permutest_tb_bray

## --- 13c. Per-trait tests + CLD (Top vs Bottom) -----------------------------
## Two groups only, so the non-parametric path here is always Wilcoxon
## rank-sum (see compare_trait_by_group in Section 6). CLD: lowest mean = "a",
## highest = "b" when significant; both "a" when not.

trait_tests_tb <- purrr::map(trait_names, ~ compare_trait_by_group(.x, traits_tb, bommie_group))

anova_results_tb <- purrr::map_dfr(trait_tests_tb, "summary") %>%
  mutate(
    p_adj = p.adjust(omnibus_p, method = "fdr"),
    sig   = p_adj < 0.05
  ) %>%
  arrange(p_adj)

cld_all_tb <- purrr::map_dfr(trait_tests_tb, "letters") %>%
  rename(Bommie = Group)

cld_wide_tb <- cld_all_tb %>%
  pivot_wider(names_from = Bommie, values_from = Letters)

# Combined table, same reasoning as Section 8's results_combined.
results_combined_tb <- anova_results_tb %>%
  left_join(cld_wide_tb, by = "Trait") %>%
  arrange(p_adj)

results_combined_tb

## --- 13d. Univariate plot with CLD (Top vs Bottom) --------------------------
## Panels stacked by pattern: Top > Bottom, Bottom > Top, then no difference.
## Banding follows CLD letters (same letter = no difference), so borderline
## FDR cases like Prop_stipe stay with their letter pattern. Layout is a
## fixed 7-col cowplot grid; short rows padded with blank panels so every
## panel is the same size.

tb_means <- purrr::map_dfr(trait_names, function(tr) {
  tibble::tibble(
    Trait = tr,
    mean_Top = mean(traits_tb[[tr]][bommie_group == "Top"], na.rm = TRUE),
    mean_Bottom = mean(traits_tb[[tr]][bommie_group == "Bottom"], na.rm = TRUE)
  )
})

pattern_order_tb <- c("Top > Bottom", "Bottom > Top", "No significant difference")

trait_patterns_tb <- results_combined_tb %>%
  dplyr::select(Trait, Top, Bottom) %>%
  left_join(tb_means, by = "Trait") %>%
  mutate(
    Pattern = factor(
      dplyr::case_when(
        Top == Bottom ~ "No significant difference",
        mean_Top > mean_Bottom ~ "Top > Bottom",
        TRUE ~ "Bottom > Top"
      ),
      levels = pattern_order_tb
    ),
    delta = abs(mean_Top - mean_Bottom)
  ) %>%
  arrange(Pattern, desc(delta))

trait_plot_order_tb <- trait_patterns_tb$Trait
panel_labels_tb <- setNames(
  paste0(letters[seq_along(trait_plot_order_tb)], ".) ",
         trait_labels[trait_plot_order_tb]),
  trait_plot_order_tb
)

trait_long_tb <- traits_tb %>%
  mutate(Bommie = bommie_group, SampleID = sample_id_tb) %>%
  pivot_longer(cols = all_of(trait_names), names_to = "Trait", values_to = "Value") %>%
  left_join(trait_groups, by = "Trait") %>%
  left_join(dplyr::select(trait_patterns_tb, Trait, Pattern), by = "Trait") %>%
  mutate(Panel = factor(Trait, levels = trait_plot_order_tb,
                        labels = panel_labels_tb[trait_plot_order_tb]))

trait_summary_tb <- trait_long_tb %>%
  group_by(Bommie, Trait, Panel, Pattern) %>%
  summarise(Mean = mean(Value, na.rm = TRUE), SD = sd(Value, na.rm = TRUE),
            N = sum(!is.na(Value)), SE = SD / sqrt(N), .groups = "drop")

trait_range_tb <- trait_long_tb %>%
  group_by(Trait, Panel) %>%
  summarise(y_range = max(Value, na.rm = TRUE) - min(Value, na.rm = TRUE), .groups = "drop")

label_pos_tb <- trait_long_tb %>%
  group_by(Trait, Panel, Bommie, Pattern) %>%
  summarise(y_max = max(Value, na.rm = TRUE), .groups = "drop") %>%
  left_join(trait_range_tb, by = c("Trait", "Panel")) %>%
  mutate(y_label = y_max + 0.12 * y_range) %>%
  left_join(cld_all_tb, by = c("Trait", "Bommie"))

make_tb_one_panel <- function(panel_level, tl_all, ts_all, lp_all) {
  tl <- tl_all %>% filter(Panel == panel_level)
  ts <- ts_all %>% filter(Panel == panel_level)
  lp <- lp_all %>% filter(Panel == panel_level)

  ggplot() +
    geom_jitter(data = tl,
                aes(x = Bommie, y = Value, colour = Bommie),
                width = 0.12, alpha = 0.55, size = 1.4, shape = 16) +
    geom_errorbar(data = ts,
                  aes(x = Bommie, ymin = Mean - SE, ymax = Mean + SE),
                  width = 0.15, linewidth = 0.45, color = "black") +
    geom_point(data = ts, aes(x = Bommie, y = Mean),
               size = 2.2, shape = 21, fill = "white", color = "black",
               stroke = 0.7) +
    geom_text(data = lp, aes(x = Bommie, y = y_label, label = Letters),
              fontface = "bold", size = 3.2, colour = "black", vjust = 0) +
    scale_colour_manual(values = bommie_colors, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    theme_trait_panels() +
    labs(x = NULL, y = NULL, title = as.character(panel_level)) +
    theme(
      plot.title = element_text(face = "bold", size = 9.5, hjust = 0),
      plot.margin = margin(4, 6, 4, 6)
    )
}

make_tb_section_title <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = label, hjust = 0, vjust = 0.5,
             fontface = "bold", size = 4) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.5, 0.5), expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = margin(8, 4, 2, 4))
}

# Invisible placeholder with the same footprint as a real panel so short
# rows keep equal column widths under cowplot::plot_grid.
make_empty_tb_panel <- function() {
  blank_df <- data.frame(
    Bommie = factor(c("Top", "Bottom"), levels = c("Top", "Bottom")),
    Value = c(0, 1)
  )
  ggplot(blank_df, aes(x = Bommie, y = Value)) +
    geom_blank() +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    theme_trait_panels() +
    theme(
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(color = NA, face = "bold", size = 9.5, hjust = 0),
      plot.margin = margin(4, 6, 4, 6)
    ) +
    labs(x = NULL, y = NULL, title = ".")
}

tb_ncol <- 7
tb_sections <- list()
tb_section_heights <- numeric(0)

for (pat in pattern_order_tb) {
  traits_here <- trait_patterns_tb$Trait[trait_patterns_tb$Pattern == pat]
  panel_levels <- unname(panel_labels_tb[traits_here])
  panel_plots <- lapply(panel_levels, make_tb_one_panel,
                        tl_all = trait_long_tb,
                        ts_all = trait_summary_tb,
                        lp_all = label_pos_tb)
  n_pad <- (tb_ncol - (length(panel_plots) %% tb_ncol)) %% tb_ncol
  if (n_pad > 0) {
    panel_plots <- c(panel_plots, rep(list(make_empty_tb_panel()), n_pad))
  }
  n_rows <- length(panel_plots) / tb_ncol

  panels_grid <- cowplot::plot_grid(
    plotlist = panel_plots, ncol = tb_ncol, align = "hv", axis = "tblr"
  )
  section <- cowplot::plot_grid(
    make_tb_section_title(pat), panels_grid,
    ncol = 1, rel_heights = c(0.14, n_rows)
  )
  tb_sections <- c(tb_sections, list(section))
  tb_section_heights <- c(tb_section_heights, 0.14 + n_rows)
}

p_univar_tb <- cowplot::plot_grid(
  plotlist = tb_sections, ncol = 1, rel_heights = tb_section_heights
) +
  theme(plot.margin = margin(4, 4, 12, 4))

# Caption as a separate strip so it doesn't disturb panel alignment.
p_univar_tb <- cowplot::plot_grid(
  p_univar_tb,
  cowplot::ggdraw() +
    cowplot::draw_label("Bommie position (Top | Bottom)", size = 10, hjust = 0.5),
  ncol = 1, rel_heights = c(1, 0.04)
)

p_univar_tb
save_fig(p_univar_tb, "13_univariate_top_bottom", width = 16, height = 10)

## --- 13e. PCA (Top vs Bottom) ------------------------------------------------

pca_tb <- rda(traits_tb, scale = TRUE)
pca_tb_pct <- pca_var_pct(pca_tb)

site_tb <- as.data.frame(scores(pca_tb, display = "sites", scaling = 2))
site_tb$Bommie <- bommie_group

loadings_tb <- as.data.frame(scores(pca_tb, display = "species", scaling = 2))
loadings_tb$Trait <- rownames(loadings_tb)
loadings_tb$Label <- trait_labels[loadings_tb$Trait]

mult_tb <- 0.75 * min(
  (max(site_tb$PC1) - min(site_tb$PC1)) / (max(loadings_tb$PC1) - min(loadings_tb$PC1)),
  (max(site_tb$PC2) - min(site_tb$PC2)) / (max(loadings_tb$PC2) - min(loadings_tb$PC2))
)
loadings_tb <- loadings_tb %>% mutate(PC1 = PC1 * mult_tb, PC2 = PC2 * mult_tb)

hulls_tb <- site_tb %>%
  group_by(Bommie) %>%
  slice(chull(PC1, PC2))

p_pca_tb <- ggplot(site_tb, aes(PC1, PC2)) +
  geom_polygon(data = hulls_tb, aes(fill = Bommie, group = Bommie),
               alpha = 0.12, color = "grey30", linewidth = 0.45) +
  geom_point(aes(color = Bommie), size = 2.4, alpha = 0.85) +
  geom_segment(data = loadings_tb,
               aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
               color = "grey20", linewidth = 0.35, alpha = 0.85) +
  ggrepel::geom_text_repel(
    data = loadings_tb, aes(x = PC1, y = PC2, label = Label),
    size = 3, color = "grey10", max.overlaps = 40,
    box.padding = 0.28, point.padding = 0.15,
    segment.color = "grey70", segment.size = 0.2,
    min.segment.length = 0.1, seed = 1
  ) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "grey60") +
  scale_color_manual(values = bommie_colors, name = "Bommie position") +
  scale_fill_manual(values = bommie_colors, name = "Bommie position") +
  coord_equal() +
  theme_pca() +
  labs(
    x = sprintf("PC1 (%.1f%%)", pca_tb_pct[1]),
    y = sprintf("PC2 (%.1f%%)", pca_tb_pct[2])
  )

p_pca_tb
save_fig(p_pca_tb, "13_pca_top_bottom", width = 7.5, height = 7)

## --- 13f. Functional dispersion (Top vs Bottom) ------------------------------
## Descriptive FDis only; formal dispersion test is PERMDISP in 13b.
## dbFD requires >= 3 individuals per group - check n printed in 13a.

fdis_tb_vals <- purrr::map(levels(bommie_group), function(g) {
  x <- traits_tb[bommie_group == g, , drop = FALSE]
  if (nrow(x) < 3) return(NA)
  suppressMessages(dbFD(x = x, calc.FRic = FALSE, stand.x = TRUE)$FDis)
})
names(fdis_tb_vals) <- levels(bommie_group)

fdis_tb_df <- tibble(Bommie = names(fdis_tb_vals), FDis = as.numeric(fdis_tb_vals))

p_fdis_tb <- ggplot(fdis_tb_df, aes(x = Bommie, y = FDis, fill = Bommie)) +
  geom_col(alpha = 0.7) +
  geom_point(size = 3) +
  theme_bw() +
  scale_fill_manual(values = bommie_colors) +
  labs(x = "Bommie Position", y = "Functional Dispersion (FDis)") +
  theme(legend.position = "none")

p_fdis_tb
save_fig(p_fdis_tb, "13_fdis_top_bottom", width = 5, height = 4)
