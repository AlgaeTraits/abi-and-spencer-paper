## =============================================================================
## TRAIT CORRELATION STRUCTURE ACROSS REEF ZONES
## =============================================================================
## Question: are pairwise trait relationships (correlations / trade-offs)
## maintained across reef zones?
##
## Approach A:
##   - Z-score traits globally (all individuals), then correlate within zone
##   - All 36 trait pairs x 3 zone-pair comparisons (Fringe-Mid, Fringe-Crest,
##     Mid-Crest) with Fisher z tests; FDR across 108 tests
##   - Mantel tests comparing whole correlation structures between zones
##
## Uses the same sample filter and 9-trait set as cat.R (Top bommies only).
## Outputs: figures/14_correlation_* ; logs/correlation_structure*
##   - 14_correlation_structure: absolute r heatmaps (global + 3 zones)
##   - 14_correlation_mantel_pairs: genetics-style Mantel pairs scatter
##   - 14_correlation_delta_r: Delta-r heatmaps (which pairs differ)
##   - 14_correlation_drivers: ranked signed delta-r with bootstrap CIs
##   - 14_correlation_trajectories: Pass1 any-zone clear; Pass2 n=3/2/1 taxonomy
##   - 14_correlation_persistence: clustered pair heatmap of n zones clearing |r|>=0.4
##   - 14_correlation_pair_zones: compact pair x zone r heatmap (current / original)
##   - 14_correlation_pair_zones_A: alternative, rows grouped by correlation pattern
##   - 14_correlation_pair_zones_B: alternative, rows grouped by functional relationship
##   - 14_correlation_overlap_tally: pattern mix by shared vs no shared function
##   - 14_correlation_pair_synthesis: 36-pair table (r by zone, pattern, overlap)
##   - 14_correlation_ptn_zones: force-directed PTNs by zone (|r| >= 0.3)
## =============================================================================

library(tidyverse)
library(vegan)
library(corrplot)
library(patchwork)
library(igraph)
library(ggraph)
library(tidygraph)
library(ggforce)

fig_dir <- "figures"
log_dir <- "logs"
dir.create(fig_dir, showWarnings = FALSE)
dir.create(log_dir, showWarnings = FALSE)

save_fig <- function(plot, filename, width = 10, height = 8) {
  pdf_path <- file.path(fig_dir, paste0(filename, ".pdf"))
  png_path <- file.path(fig_dir, paste0(filename, ".png"))
  ggsave(pdf_path, plot, width = width, height = height)
  ggsave(png_path, plot, width = width, height = height, dpi = 300)
  message("Saved: ", pdf_path, " / ", basename(png_path))
  invisible(pdf_path)
}

## --- Data prep (matches cat.R) ------------------------------------------------

turb <- read.csv("Turb_traits.csv") %>%
  filter(Replicate != "Mid02_t") %>%
  mutate(Reef_area = str_trim(Reef_area)) %>%
  filter(Bommie == "Top") %>%
  mutate(
    Reef_area = factor(Reef_area, levels = c("Fringe", "Mid", "Crest")),
    Teeth_avg = rowMeans(
      dplyr::select(., Bottom_total_teeth, Middle_total_teeth, Top_total_teeth),
      na.rm = TRUE
    ),
    Prop_holdfast = DW_Holdfast / DW_total,
    Prop_blades   = DW_Blades   / DW_total,
    DW_H  = DW_total / Height_cm
  )

trait_names <- c(
  "Height_cm", "SA_DW", "Prop_blades", "Tooth_cm_blade",
  "Toughness_g", "DW_WW",
  "DW_H", "Prop_holdfast", "Tensile_kg"
)

trait_labels <- c(
  Height_cm      = "Height (cm)",
  SA_DW          = "SA:DW",
  Prop_blades    = "Prop. blades",
  Toughness_g    = "Toughness (g)",
  DW_WW          = "DW:WW",
  DW_H           = "DW:H",
  Prop_holdfast  = "Prop. holdfast",
  Tensile_kg     = "Tensile strength (kg)",
  Tooth_cm_blade = "Teeth cm^-1 blade"
)

# Short names for the compact pair-by-zone heatmap / synthesis table.
trait_labels_short <- c(
  Height_cm      = "Height",
  SA_DW          = "SA:DW",
  Prop_blades    = "P.blades",
  Toughness_g    = "Toughness",
  DW_WW          = "DW:WW",
  DW_H           = "DW:H",
  Prop_holdfast  = "P.holdfast",
  Tensile_kg     = "Tensile",
  Tooth_cm_blade = "Tooth dens."
)

# Abbreviations for the trait-network figure (He-style PTN panels).
trait_abbrev <- c(
  Height_cm      = "TH",
  SA_DW          = "SA:DW",
  Prop_blades    = "PBM",
  Toughness_g    = "BT",
  DW_WW          = "DW:WW",
  DW_H           = "DW:H",
  Prop_holdfast  = "PHB",
  Tensile_kg     = "TS",
  Tooth_cm_blade = "TP"
)

# Primary group (PTN node colour, univariate). Tooth dens. is resource
# acquisition; DW:WW is also disturbance (see trait_functions).
trait_group_short <- c(
  Height_cm      = "Resource",
  SA_DW          = "Resource",
  Prop_blades    = "Resource",
  Tooth_cm_blade = "Resource",
  Toughness_g    = "Herbivory",
  DW_WW          = "Herbivory",
  DW_H           = "Disturbance",
  Prop_holdfast  = "Disturbance",
  Tensile_kg     = "Disturbance"
)

# Dual membership: a pair shares a function if the two traits intersect here.
# DW:WW is herbivory AND disturbance.
trait_functions <- list(
  Height_cm      = "Resource",
  SA_DW          = "Resource",
  Prop_blades    = "Resource",
  Tooth_cm_blade = "Resource",
  Toughness_g    = "Herbivory",
  DW_WW          = c("Herbivory", "Disturbance"),
  DW_H           = "Disturbance",
  Prop_holdfast  = "Disturbance",
  Tensile_kg     = "Disturbance"
)

write_csv(
  tibble::tibble(
    Trait = rep(names(trait_functions), lengths(trait_functions)),
    Function = unlist(trait_functions, use.names = FALSE)
  ),
  file.path(log_dir, "trait_functional_groups.csv")
)

traits_all <- turb %>%
  dplyr::select(all_of(trait_names)) %>%
  mutate(across(everything(), as.numeric))

keep <- complete.cases(traits_all) &
  apply(traits_all, 1, function(x) all(is.finite(x)))

traits    <- traits_all[keep, , drop = FALSE]
reef_zone <- turb$Reef_area[keep]

cat(sprintf("Retained %d individuals with complete trait data.\n", nrow(traits)))
print(table(reef_zone))

## Global z-score (same scale in every zone), then Pearson r within group.
traits_z <- scale(traits)
colnames(traits_z) <- trait_names

zones <- levels(reef_zone)
zone_n  <- setNames(as.integer(table(reef_zone)), zones)

cor_global <- cor(traits_z, use = "pairwise.complete.obs")
cor_by_zone <- lapply(zones, function(z) {
  idx <- which(reef_zone == z)
  cor(traits_z[idx, , drop = FALSE], use = "pairwise.complete.obs")
})
names(cor_by_zone) <- zones

## --- Helpers ------------------------------------------------------------------

cor_mat_to_dist <- function(cm) {
  d <- 1 - abs(cm)
  diag(d) <- 0
  as.dist(d)
}

compare_indep_cor <- function(r1, n1, r2, n2) {
  r1 <- pmin(pmax(r1, -0.999999), 0.999999)
  r2 <- pmin(pmax(r2, -0.999999), 0.999999)
  if (n1 < 4L || n2 < 4L) {
    return(tibble(z = NA_real_, p = NA_real_))
  }
  z1 <- atanh(r1)
  z2 <- atanh(r2)
  se <- sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
  z  <- (z1 - z2) / se
  tibble(z = z, p = 2 * pnorm(-abs(z)))
}

get_r <- function(cm, tr1, tr2) {
  cm[tr1, tr2]
}

cor_long_df <- function(cm, group_label, n_ind) {
  as.data.frame(as.table(cm), stringsAsFactors = FALSE) %>%
    rename(trait1 = Var1, trait2 = Var2, r = Freq) %>%
    mutate(
      trait1 = as.character(trait1),
      trait2 = as.character(trait2),
      group = group_label,
      n = n_ind,
      label1 = unname(trait_labels[trait1]),
      label2 = unname(trait_labels[trait2])
    )
}

plot_cor_heatmap <- function(cm, title, n_ind) {
  df <- cor_long_df(cm, title, n_ind) %>%
    mutate(
      label1 = factor(label1, levels = unname(trait_labels[trait_names])),
      label2 = factor(label2, levels = rev(unname(trait_labels[trait_names])))
    )

  ggplot(df, aes(label2, label1, fill = r)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 2.6, color = "black") +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, limits = c(-1, 1), name = "r"
    ) +
    coord_fixed() +
    labs(title = sprintf("%s (n = %d)", title, n_ind), x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", size = 10)
    )
}

## --- Pairwise r table (all zones + global) ------------------------------------

trait_pairs <- combn(trait_names, 2, simplify = FALSE)

pairwise_r <- purrr::map_dfr(trait_pairs, function(pr) {
  tr1 <- pr[[1]]
  tr2 <- pr[[2]]
  out <- tibble(
    trait1 = tr1,
    trait2 = tr2,
    label1 = unname(trait_labels[tr1]),
    label2 = unname(trait_labels[tr2]),
    r_global = get_r(cor_global, tr1, tr2)
  )
  for (z in zones) {
    out[[paste0("r_", z)]] <- get_r(cor_by_zone[[z]], tr1, tr2)
    out[[paste0("n_", z)]] <- zone_n[[z]]
  }
  out
}) %>%
  mutate(
    sign_flip = (
      sign(r_Fringe) != sign(r_Mid) |
        sign(r_Fringe) != sign(r_Crest) |
        sign(r_Mid) != sign(r_Crest)
    ) &
      (abs(r_Fringe) > 0.3 | abs(r_Mid) > 0.3 | abs(r_Crest) > 0.3)
  )

write_csv(pairwise_r, file.path(log_dir, "correlation_structure_pairwise_r.csv"))

## --- Fisher z: all zone-pair comparisons (135 tests) --------------------------

zone_pairs <- list(
  c("Fringe", "Mid"),
  c("Fringe", "Crest"),
  c("Mid", "Crest")
)

pairwise_tests <- purrr::map_dfr(trait_pairs, function(pr) {
  tr1 <- pr[[1]]
  tr2 <- pr[[2]]
  purrr::map_dfr(zone_pairs, function(zp) {
    z1 <- zp[[1]]
    z2 <- zp[[2]]
    r1 <- get_r(cor_by_zone[[z1]], tr1, tr2)
    r2 <- get_r(cor_by_zone[[z2]], tr1, tr2)
    tst <- compare_indep_cor(r1, zone_n[[z1]], r2, zone_n[[z2]])
    tibble(
      trait1 = tr1,
      trait2 = tr2,
      label1 = unname(trait_labels[tr1]),
      label2 = unname(trait_labels[tr2]),
      comparison = paste(z1, "vs", z2),
      zone1 = z1,
      zone2 = z2,
      r_zone1 = r1,
      r_zone2 = r2,
      n_zone1 = zone_n[[z1]],
      n_zone2 = zone_n[[z2]],
      delta_r = r1 - r2,
      z = tst$z,
      p = tst$p
    )
  })
}) %>%
  mutate(
    p_adj = p.adjust(p, method = "BH"),
    sig = p_adj < 0.05
  ) %>%
  arrange(p_adj)

write_csv(pairwise_tests, file.path(log_dir, "correlation_structure_pairwise_tests.csv"))

cat(sprintf(
  "Pairwise correlation comparisons: %d tests, %d FDR-significant (BH < 0.05).\n",
  nrow(pairwise_tests), sum(pairwise_tests$sig, na.rm = TRUE)
))

## --- Mantel: whole correlation structure by zone pair -------------------------

mantel_rows <- purrr::map_dfr(zone_pairs, function(zp) {
  z1 <- zp[[1]]
  z2 <- zp[[2]]
  d1 <- cor_mat_to_dist(cor_by_zone[[z1]])
  d2 <- cor_mat_to_dist(cor_by_zone[[z2]])
  mt <- mantel(d1, d2, method = "pearson", permutations = 999)
  tibble(
    comparison = paste(z1, "vs", z2),
    zone1 = z1,
    zone2 = z2,
    mantel_r = unname(mt$statistic),
    p = mt$signif,
    n_zone1 = zone_n[[z1]],
    n_zone2 = zone_n[[z2]]
  )
})

write_csv(mantel_rows, file.path(log_dir, "correlation_structure_mantel.csv"))
print(mantel_rows)

## --- Figures ------------------------------------------------------------------

p_global <- plot_cor_heatmap(cor_global, "Global", nrow(traits_z))
p_fringe <- plot_cor_heatmap(cor_by_zone[["Fringe"]], "Fringe", zone_n[["Fringe"]])
p_mid    <- plot_cor_heatmap(cor_by_zone[["Mid"]], "Mid", zone_n[["Mid"]])
p_crest  <- plot_cor_heatmap(cor_by_zone[["Crest"]], "Crest", zone_n[["Crest"]])

p_cor_panels <- (p_global | p_fringe) / (p_mid | p_crest) +
  plot_annotation(
    title = "Trait correlation structure (globally z-scored traits)",
    subtitle = paste(
      "Pearson r within each group; Fisher z tests compare zone pairs for all 36 trait pairs.",
      sprintf("%d FDR-significant pairwise differences.", sum(pairwise_tests$sig, na.rm = TRUE))
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9)
    )
  )

save_fig(p_cor_panels, "14_correlation_structure", width = 14, height = 12)

# Sign-flip pairs (|r| > 0.3 in at least one zone, signs disagree across zones)
sig_diff <- pairwise_tests %>%
  filter(sig) %>%
  arrange(p_adj)

if (nrow(sig_diff) > 0) {
  p_diff <- ggplot(sig_diff, aes(x = reorder(paste(label1, label2, sep = " / "), p_adj),
                                 y = delta_r, fill = comparison)) +
    geom_col(width = 0.75) +
    coord_flip() +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    labs(
      title = "FDR-significant correlation differences between zones",
      x = NULL, y = expression(Delta * r ~ (zone1 - zone2)),
      fill = "Comparison"
    ) +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(face = "bold"))

  save_fig(p_diff, "14_correlation_structure_sig_diff",
           width = 10, height = max(4, 0.25 * nrow(sig_diff) + 2))
}

# Classic corrplot for global (compatibility with cat.R figure 10 style)
png(file.path(fig_dir, "14_correlation_structure_global.png"),
    width = 8, height = 8, units = "in", res = 300)
corrplot(cor_global, method = "square", type = "upper", order = "hclust",
         addCoef.col = "black", number.cex = 0.55, tl.cex = 0.75, diag = FALSE,
         title = "Global correlation (z-scored traits)", mar = c(0, 0, 2, 0))
dev.off()

## =============================================================================
## Genetics-style follow-up figures
## =============================================================================
## A) Mantel pairs plot: for each zone pair, scatter pairwise r values
##    (like metan::pairs_mantel) with Mantel r/p annotation.
## B) Delta-r heatmaps: Mid-Fringe, Crest-Fringe, Crest-Mid.
## C) Driver lollipop: top |delta r| pairs per zone comparison.

## --- A. Mantel pairs scatter -------------------------------------------------

mantel_lookup <- mantel_rows %>%
  mutate(key = paste(zone1, zone2, sep = "_"))

make_mantel_scatter <- function(z1, z2) {
  r1 <- pairwise_r[[paste0("r_", z1)]]
  r2 <- pairwise_r[[paste0("r_", z2)]]
  mt <- mantel_lookup %>% filter(zone1 == z1, zone2 == z2)
  df <- tibble(r1 = r1, r2 = r2, pair = paste(pairwise_r$label1, pairwise_r$label2, sep = " / "))

  ggplot(df, aes(r1, r2)) +
    geom_hline(yintercept = 0, linewidth = 0.3, color = "grey70") +
    geom_vline(xintercept = 0, linewidth = 0.3, color = "grey70") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
    geom_point(size = 2.2, alpha = 0.75, color = "#333333") +
    annotate(
      "label", x = -0.95, y = 0.95,
      label = sprintf("Mantel r = %.2f\np = %.3f", mt$mantel_r, mt$p),
      hjust = 0, vjust = 1, size = 3.2, fill = "white", label.size = 0.2
    ) +
    coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
    labs(x = paste0("r (", z1, ")"), y = paste0("r (", z2, ")"),
         title = paste(z1, "vs", z2)) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11))
}

p_mantel_pairs <- make_mantel_scatter("Fringe", "Mid") |
  make_mantel_scatter("Fringe", "Crest") |
  make_mantel_scatter("Mid", "Crest")

p_mantel_pairs <- p_mantel_pairs +
  plot_annotation(
    title = "Mantel pairs plot: trait-trait correlations across reef zones",
    subtitle = "Each point = one trait pair. Dashed line = identical r. Mantel tests compare whole correlation structures.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9)
    )
  )

save_fig(p_mantel_pairs, "14_correlation_mantel_pairs", width = 12, height = 4.5)

## --- B. Delta-r heatmaps -----------------------------------------------------

delta_specs <- list(
  list(name = "Mid - Fringe", z1 = "Mid", z2 = "Fringe"),
  list(name = "Crest - Fringe", z1 = "Crest", z2 = "Fringe"),
  list(name = "Crest - Mid", z1 = "Crest", z2 = "Mid")
)

plot_delta_heatmap <- function(spec) {
  dm <- cor_by_zone[[spec$z1]] - cor_by_zone[[spec$z2]]
  df <- as.data.frame(as.table(dm), stringsAsFactors = FALSE) %>%
    rename(trait1 = Var1, trait2 = Var2, delta_r = Freq) %>%
    mutate(
      trait1 = as.character(trait1),
      trait2 = as.character(trait2),
      label1 = factor(unname(trait_labels[trait1]),
                      levels = unname(trait_labels[trait_names])),
      label2 = factor(unname(trait_labels[trait2]),
                      levels = rev(unname(trait_labels[trait_names])))
    )

  ggplot(df, aes(label2, label1, fill = delta_r)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%+.2f", delta_r)), size = 2.4, color = "black") +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B",
      midpoint = 0, limits = c(-1, 1), name = expression(Delta * r)
    ) +
    coord_fixed() +
    labs(title = spec$name, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", size = 10)
    )
}

p_delta <- plot_delta_heatmap(delta_specs[[1]]) |
  plot_delta_heatmap(delta_specs[[2]]) |
  plot_delta_heatmap(delta_specs[[3]])

p_delta <- p_delta +
  plot_annotation(
    title = "Differential correlation (delta r) between reef zones",
    subtitle = "Positive = stronger positive (or weaker negative) correlation in the first zone named. Same trait order across panels.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9)
    )
  )

save_fig(p_delta, "14_correlation_delta_r", width = 16, height = 5.5)

## --- C. Full ranked delta-r panel with bootstrap CIs --------------------------
## X-axis = signed delta r (zone1 - zone2), bound [-1, 1].
## Zero = identical correlation in the two zones.
## Ordered biggest -> smallest (most positive delta r at top, most negative at bottom).
## Error bars = 95% bootstrap percentile CI for delta r (B = 999).

set.seed(1)
n_boot <- 999L

boot_delta_one_pair <- function(tr1, tr2, idx1, idx2, n_boot = 999L) {
  n1 <- length(idx1)
  n2 <- length(idx2)
  x1 <- traits_z[idx1, tr1]
  y1 <- traits_z[idx1, tr2]
  x2 <- traits_z[idx2, tr1]
  y2 <- traits_z[idx2, tr2]
  deltas <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    i1 <- sample.int(n1, n1, replace = TRUE)
    i2 <- sample.int(n2, n2, replace = TRUE)
    r1b <- suppressWarnings(cor(x1[i1], y1[i1]))
    r2b <- suppressWarnings(cor(x2[i2], y2[i2]))
    deltas[b] <- r1b - r2b
  }
  deltas <- deltas[is.finite(deltas)]
  tibble(
    ci_lo = as.numeric(quantile(deltas, 0.025, names = FALSE)),
    ci_hi = as.numeric(quantile(deltas, 0.975, names = FALSE))
  )
}

message("Bootstrapping delta-r CIs (", n_boot, " resamples per pair x comparison)...")
boot_cis <- purrr::pmap_dfr(
  list(
    pairwise_tests$trait1,
    pairwise_tests$trait2,
    pairwise_tests$zone1,
    pairwise_tests$zone2
  ),
  function(tr1, tr2, z1, z2) {
    idx1 <- which(reef_zone == z1)
    idx2 <- which(reef_zone == z2)
    boot_delta_one_pair(tr1, tr2, idx1, idx2, n_boot = n_boot) %>%
      mutate(trait1 = tr1, trait2 = tr2, zone1 = z1, zone2 = z2)
  }
)

drivers_full <- pairwise_tests %>%
  left_join(boot_cis, by = c("trait1", "trait2", "zone1", "zone2")) %>%
  mutate(
    pair = paste(label1, label2, sep = " / "),
    comparison = factor(
      comparison,
      levels = c("Fringe vs Mid", "Fringe vs Crest", "Mid vs Crest")
    ),
    sign_col = ifelse(delta_r >= 0, "positive", "negative"),
    ci_crosses_zero = ci_lo <= 0 & ci_hi >= 0,
    pair_key = paste(comparison, pair, sep = "___")
  ) %>%
  group_by(comparison) %>%
  # Biggest (most positive) at top: ascending delta_r => first levels at bottom
  arrange(delta_r, .by_group = TRUE) %>%
  mutate(pair_key = factor(pair_key, levels = unique(pair_key))) %>%
  ungroup()

write_csv(
  drivers_full %>%
    arrange(comparison, desc(delta_r)) %>%
    dplyr::select(
      comparison, label1, label2, r_zone1, r_zone2, delta_r,
      ci_lo, ci_hi, ci_crosses_zero, p, p_adj
    ),
  file.path(log_dir, "correlation_structure_drivers.csv")
)

p_drivers <- ggplot(drivers_full, aes(x = delta_r, y = pair_key, color = sign_col)) +
  geom_vline(xintercept = 0, linewidth = 0.5, color = "grey40") +
  geom_errorbarh(
    aes(xmin = ci_lo, xmax = ci_hi),
    height = 0.25, linewidth = 0.4, alpha = 0.7
  ) +
  geom_point(size = 2.0) +
  facet_wrap(~comparison, ncol = 3, scales = "free_y") +
  scale_x_continuous(limits = c(-1.05, 1.05), breaks = seq(-1, 1, 0.5),
                     oob = scales::squish) +
  scale_y_discrete(labels = function(x) sub("^.*?___", "", x)) +
  scale_color_manual(
    values = c(positive = "#2166AC", negative = "#B2182B"),
    labels = c(positive = "delta r > 0", negative = "delta r < 0"),
    name = NULL
  ) +
  labs(
    title = "All trait-pair correlation differences between reef zones",
    subtitle = paste(
      "X = delta r (zone1 - zone2); error bars = 95% bootstrap CI.",
      "Ranked biggest to smallest (most positive at top). CI crossing 0 = uncertain difference."
    ),
    x = "delta r (zone1 - zone2)",
    y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.5),
    strip.text = element_text(face = "bold", size = 9),
    axis.text.y = element_text(size = 6.5),
    legend.position = "bottom",
    panel.grid.major.y = element_blank()
  )

save_fig(p_drivers, "14_correlation_drivers", width = 14, height = 11)

n_clear <- sum(!drivers_full$ci_crosses_zero, na.rm = TRUE)
message(sprintf(
  "Bootstrap CIs: %d / %d differences have 95%% CI excluding 0.",
  n_clear, nrow(drivers_full)
))

## --- D. Two-pass taxonomy figure ----------------------------------------------
## Pass 1: keep pairs with |r| >= 0.4 in ANY zone.
## Pass 2: classify by n zones clearing that threshold (3 / 2 / 1).
## Figure: trajectories for all retained pairs, columns = taxonomy class.

r_thresh <- 0.4

pair_class <- pairwise_r %>%
  mutate(
    F_clear = abs(r_Fringe) >= r_thresh,
    M_clear = abs(r_Mid) >= r_thresh,
    C_clear = abs(r_Crest) >= r_thresh,
    n_clear = F_clear + M_clear + C_clear,
    zones_clear = paste0(
      ifelse(F_clear, "F", ""),
      ifelse(M_clear, "M", ""),
      ifelse(C_clear, "C", "")
    ),
    class = dplyr::case_when(
      n_clear == 0 ~ "never_clear",
      n_clear == 3 ~ "universal",
      n_clear == 2 ~ "clear_in_2",
      n_clear == 1 ~ "clear_in_1"
    ),
    class_lab = dplyr::case_when(
      class == "universal"  ~ "A  Universal (clear in all 3 zones)",
      class == "clear_in_2" ~ "B  Clear in 2 zones",
      class == "clear_in_1" ~ "C  Clear in 1 zone",
      TRUE ~ NA_character_
    ),
    pair_short = paste(label1, label2, sep = " / "),
    # order within clear_in_1 by which zone, then |r| in that zone
    sort_key = dplyr::case_when(
      class == "universal"  ~ abs(r_Fringe) + abs(r_Mid) + abs(r_Crest),
      class == "clear_in_2" ~ abs(r_Fringe) + abs(r_Crest),
      zones_clear == "F"    ~ abs(r_Fringe),
      zones_clear == "M"    ~ abs(r_Mid),
      zones_clear == "C"    ~ abs(r_Crest),
      TRUE ~ 0
    )
  )

write_csv(
  pair_class %>%
    arrange(factor(class, c("universal", "clear_in_2", "clear_in_1", "never_clear")),
            zones_clear, desc(sort_key)) %>%
    dplyr::select(
      class, n_clear, zones_clear, label1, label2,
      r_Fringe, r_Mid, r_Crest, F_clear, M_clear, C_clear
    ),
  file.path(log_dir, "correlation_structure_pair_classes.csv")
)

cat(sprintf(
  "Pass 1: %d / %d pairs clear |r|>=%.1f in any zone (%d never clear).\n",
  sum(pair_class$n_clear >= 1), nrow(pair_class), r_thresh,
  sum(pair_class$n_clear == 0)
))
print(pair_class %>% filter(n_clear >= 1) %>% count(class, zones_clear))

# Trajectory data for retained pairs only
traj_hit <- pair_class %>%
  filter(n_clear >= 1) %>%
  mutate(
    class = factor(class, levels = c("universal", "clear_in_2", "clear_in_1")),
    class_lab = factor(
      class_lab,
      levels = c(
        "A  Universal (clear in all 3 zones)",
        "B  Clear in 2 zones",
        "C  Clear in 1 zone"
      )
    ),
    # within clear_in_1, subgroup for strip labels
    subgroup = dplyr::case_when(
      class != "clear_in_1" ~ as.character(class_lab),
      zones_clear == "F" ~ "C1  Fringe only",
      zones_clear == "M" ~ "C2  Mid only",
      zones_clear == "C" ~ "C3  Crest only"
    )
  ) %>%
  arrange(class, zones_clear, desc(sort_key)) %>%
  mutate(pair_short = factor(pair_short, levels = unique(pair_short)))

traj_long <- traj_hit %>%
  pivot_longer(
    cols = c(r_Fringe, r_Mid, r_Crest),
    names_to = "zone",
    values_to = "r",
    names_prefix = "r_"
  ) %>%
  mutate(zone = factor(zone, levels = c("Fringe", "Mid", "Crest")))

write_csv(
  traj_long %>% dplyr::select(class, class_lab, subgroup, pair_short, zones_clear, zone, r),
  file.path(log_dir, "correlation_structure_trajectories.csv")
)

zone_cols_traj <- c("Fringe" = "#009E73", "Mid" = "#56B4E9", "Crest" = "#E69F00")

make_traj_mini <- function(df_one, show_y = FALSE, show_x = FALSE, title_size = 7.5) {
  ggplot(df_one, aes(x = zone, y = r, group = 1)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -r_thresh, ymax = r_thresh,
             fill = "grey92", color = NA) +
    geom_hline(yintercept = 0, linewidth = 0.4, color = "grey35") +
    geom_line(linewidth = 0.8, color = "grey20") +
    geom_point(aes(fill = zone), shape = 21, size = 2.3, color = "grey15",
               stroke = 0.3) +
    scale_fill_manual(values = zone_cols_traj, guide = "none") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
    scale_x_discrete(expand = expansion(mult = 0.12)) +
    labs(title = unique(as.character(df_one$pair_short)), x = NULL, y = NULL) +
    theme_classic(base_size = 8) +
    theme(
      plot.title = element_text(size = title_size, face = "plain", hjust = 0,
                                margin = margin(b = 1), color = "grey10",
                                lineheight = 0.95),
      axis.line = element_line(linewidth = 0.3, color = "grey40"),
      axis.ticks = element_line(linewidth = 0.25, color = "grey40"),
      axis.text.y = if (show_y) element_text(size = 6.5, color = "grey30") else element_blank(),
      axis.ticks.y = if (show_y) element_line() else element_blank(),
      axis.text.x = if (show_x) element_text(size = 6.5, color = "grey30",
                                             angle = 45, hjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line() else element_blank(),
      plot.margin = margin(1, 3, 1, 3)
    )
}

make_section_title <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0.5, label = label, hjust = 0, vjust = 0.5,
             fontface = "bold", size = 3.2, color = "grey10") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = margin(4, 2, 1, 4))
}

# --- Column A: universal (3) ---
univ_pairs <- traj_hit %>% filter(class == "universal") %>% pull(pair_short) %>% as.character()
univ_minis <- lapply(seq_along(univ_pairs), function(i) {
  make_traj_mini(
    traj_long %>% filter(pair_short == univ_pairs[i]),
    show_y = TRUE, show_x = (i == length(univ_pairs)), title_size = 7.2
  )
})
col_A <- wrap_plots(
  c(list(make_section_title("A  Universal (clear in all 3)")), univ_minis),
  ncol = 1, heights = c(0.18, rep(1, length(univ_minis)))
)

# --- Column B: clear in 2 (3) ---
two_pairs <- traj_hit %>% filter(class == "clear_in_2") %>% pull(pair_short) %>% as.character()
two_minis <- lapply(seq_along(two_pairs), function(i) {
  make_traj_mini(
    traj_long %>% filter(pair_short == two_pairs[i]),
    show_y = FALSE, show_x = (i == length(two_pairs)), title_size = 7.2
  )
})
col_B <- wrap_plots(
  c(list(make_section_title("B  Clear in 2 zones (all F+C)")), two_minis),
  ncol = 1, heights = c(0.18, rep(1, length(two_minis)))
)

# --- Column C: clear in 1, grouped Fringe / Mid / Crest ---
build_one_zone_block <- function(zcode, title) {
  pairs_z <- traj_hit %>%
    filter(class == "clear_in_1", zones_clear == zcode) %>%
    pull(pair_short) %>% as.character()
  if (length(pairs_z) == 0) return(NULL)
  minis <- lapply(seq_along(pairs_z), function(i) {
    make_traj_mini(
      traj_long %>% filter(pair_short == pairs_z[i]),
      show_y = FALSE,
      show_x = (i == length(pairs_z)),
      title_size = 6.6
    )
  })
  wrap_plots(
    c(list(make_section_title(title)), minis),
    ncol = 1,
    heights = c(0.14, rep(1, length(minis)))
  )
}

block_F <- build_one_zone_block("F", "C1  Fringe only")
block_M <- build_one_zone_block("M", "C2  Mid only")
block_C <- build_one_zone_block("C", "C3  Crest only")

# Pack clear-in-1 as three subcolumns under a shared header
col_C_header <- make_section_title(
  sprintf("C  Clear in 1 zone (n = %d)", sum(traj_hit$class == "clear_in_1"))
)
col_C_body <- wrap_plots(block_F, block_M, block_C, ncol = 3)
col_C <- wrap_plots(col_C_header, col_C_body, ncol = 1, heights = c(0.06, 1))

y_lab <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "Correlation (r)",
           angle = 90, size = 3.4, color = "grey20") +
  theme_void()

leg_df <- tibble(
  zone = factor(c("Fringe", "Mid", "Crest"), levels = c("Fringe", "Mid", "Crest")),
  x = 1:3, y = 1
)
p_leg <- ggplot(leg_df, aes(x, y, fill = zone)) +
  geom_point(shape = 21, size = 3, color = "grey15", stroke = 0.35) +
  geom_text(aes(label = zone), vjust = -1.35, size = 3, color = "grey20") +
  scale_fill_manual(values = zone_cols_traj, guide = "none") +
  scale_x_continuous(limits = c(0.5, 3.5)) +
  scale_y_continuous(limits = c(0.7, 1.5)) +
  theme_void() +
  theme(plot.margin = margin(2, 0, 0, 0))

band_key <- ggplot() +
  annotate("rect", xmin = 0.15, xmax = 0.4, ymin = 0.35, ymax = 0.65,
           fill = "grey92", color = "grey70", linewidth = 0.2) +
  annotate("text", x = 0.45, y = 0.5,
           label = sprintf("|r| < %.1f excluded as weak", r_thresh),
           hjust = 0, size = 2.8, color = "grey30") +
  scale_x_continuous(limits = c(0, 1.8)) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_void()

# Top row: A + B (same height language); bottom or side: C wider
top_row <- wrap_plots(y_lab, col_A, col_B, ncol = 3, widths = c(0.05, 1, 1))
p_traj_full <- wrap_plots(
  top_row,
  col_C,
  wrap_plots(p_leg, band_key, ncol = 2, widths = c(1, 1.3)),
  ncol = 1,
  heights = c(0.85, 1.35, 0.08)
) +
  plot_annotation(
    title = "Which trait relationships clear |r| = 0.4, and in how many zones?",
    subtitle = paste(
      sprintf("Pass 1: %d / %d pairs clear the threshold in any zone (%d never clear).",
              sum(pair_class$n_clear >= 1), nrow(pair_class), sum(pair_class$n_clear == 0)),
      "Pass 2: among those, universal (3 zones), clear in 2, or clear in 1.",
      "Points colored by reef zone; grey band = weak."
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.5, hjust = 0),
      plot.subtitle = element_text(size = 8.5, color = "grey25", hjust = 0)
    )
  )

save_fig(p_traj_full, "14_correlation_trajectories", width = 13, height = 11)

## --- E. Persistence heatmap (n zones clearing |r| >= 0.4) ---------------------
## Cell fill = n_clear (0 / 1 / 2 / 3). Annotation = sign + zone codes when clear.
## Lower triangle only; traits ordered so high-persistence links sit in the corner.

# Clear-zone mean r for annotation polarity
persist_base <- pair_class %>%
  mutate(
    r_clear_mean = purrr::pmap_dbl(
      list(F_clear, M_clear, C_clear, r_Fringe, r_Mid, r_Crest),
      function(fc, mc, cc, rf, rm, rc) {
        rs <- c()
        if (isTRUE(fc)) rs <- c(rs, rf)
        if (isTRUE(mc)) rs <- c(rs, rm)
        if (isTRUE(cc)) rs <- c(rs, rc)
        if (length(rs) == 0) return(NA_real_)
        mean(rs)
      }
    ),
    sign_lab = dplyr::case_when(
      n_clear == 0 ~ "",
      r_clear_mean > 0 ~ "+",
      r_clear_mean < 0 ~ "\u2212",
      TRUE ~ ""
    ),
    cell_lab = dplyr::case_when(
      n_clear == 0 ~ "",
      TRUE ~ paste0(sign_lab, "\n", zones_clear)
    ),
    n_clear_f = factor(n_clear, levels = 0:3)
  )

# Order: isolate (never-clear) first; high-n_clear pairs last -> lower-triangle corner
lab_default <- unname(trait_labels[trait_names])
nc_mat <- matrix(0, length(lab_default), length(lab_default),
                 dimnames = list(lab_default, lab_default))
for (k in seq_len(nrow(persist_base))) {
  a <- persist_base$label1[k]
  b <- persist_base$label2[k]
  nc_mat[a, b] <- persist_base$n_clear[k]
  nc_mat[b, a] <- persist_base$n_clear[k]
}

# Reward high n_clear among late indices (bottom-right of lower triangle)
score_corner <- function(o, m) {
  s <- 0
  n <- length(o)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      corner_w <- (i + j) / (2 * n)
      s <- s + m[o[i], o[j]] * corner_w / (j - i)
    }
  }
  s
}

iso <- names(which(rowSums(nc_mat) == 0))
hc <- hclust(as.dist(3 - nc_mat), method = "average")
start <- setdiff(rownames(nc_mat)[hc$order], iso)
best <- start
best_s <- score_corner(best, nc_mat)
set.seed(1)
cur <- best
for (iter in seq_len(8000L)) {
  ij <- sample.int(length(cur), 2L)
  trial <- cur
  trial[ij] <- trial[rev(ij)]
  s <- score_corner(trial, nc_mat)
  if (s > best_s) {
    best_s <- s
    best <- trial
    cur <- trial
  } else if (runif(1) < 0.03) {
    cur <- trial
  }
}
lab_ord <- c(iso, best)

ord_idx <- setNames(seq_along(lab_ord), lab_ord)

# Lower triangle only (symmetric); keep all 10 axis labels
persist_plot_df <- persist_base %>%
  transmute(
    row = label1, col = label2,
    n_clear, n_clear_f, cell_lab, zones_clear, class
  ) %>%
  bind_rows(
    persist_base %>%
      transmute(
        row = label2, col = label1,
        n_clear, n_clear_f, cell_lab, zones_clear, class
      )
  ) %>%
  mutate(
    i = ord_idx[as.character(row)],
    j = ord_idx[as.character(col)],
    row = factor(row, levels = lab_ord),
    col = factor(col, levels = lab_ord)
  ) %>%
  filter(j < i)

persist_cols <- c(
  "0" = "#F0F0F0",
  "1" = "#9ECAE1",
  "2" = "#4292C6",
  "3" = "#084594"
)

p_persist <- ggplot(persist_plot_df, aes(x = col, y = row, fill = n_clear_f)) +
  geom_tile(color = "white", linewidth = 0.55) +
  geom_text(aes(label = cell_lab), size = 2.7, lineheight = 0.9,
            color = "grey10", fontface = "bold") +
  scale_fill_manual(
    values = persist_cols,
    name = "Zones clearing\n|r| ≥ 0.4",
    labels = c("0 never", "1 zone", "2 zones", "3 universal"),
    drop = FALSE
  ) +
  scale_x_discrete(limits = lab_ord, drop = FALSE, expand = c(0, 0)) +
  scale_y_discrete(limits = rev(lab_ord), drop = FALSE, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "How many zones keep each trait link clear?",
    subtitle = paste(
      sprintf("Fill = number of zones with |r| ≥ %.1f (0–3).", r_thresh),
      "Cell text: sign of mean r among clear zones + zone codes (F/M/C).",
      "Lower triangle only (matrix is symmetric).",
      "Traits ordered so high-persistence links sit in the corner."
    ),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 8, color = "grey30")
  )

save_fig(p_persist, "14_correlation_persistence", width = 8.5, height = 7.5)

## --- F. Compact pair x zone r heatmap ---------------------------------------
## Rows = 36 pairs; columns = Fringe, Mid, Crest; fill = signed Pearson r.
## Descriptive categories only: not tests of whether zones differ.
##
## Pattern (Version A / synthesis table). |r| >= 0.3 marks a zone as "on"
## (descriptive; no p-value). No "variable strength" class:
##   Consistently positive = all three r > 0, and |r| >= 0.3 in at least one zone
##   Consistently negative = all three r < 0, and |r| >= 0.3 in at least one zone
##   Sign reversal         = mixed signs, and |r| >= 0.3 in at least one zone
##   Consistently weak     = |r| < 0.3 in all three zones
## Mixed signs with a tiny opposite pole still count as reversal if any zone
## is on. Same-sign pairs with uneven magnitude still count as consistent.
## Those cases are flagged for review; they are not tests of zone differences.
##
## Function (Version B / original Figure 4):
##   Shared     = both traits belong to at least one of the same functions
##   Trade-off  = resource acquisition vs a resistance function (growth-defense
##                or growth-mechanical). Not assigned merely because functions
##                differ. Resource vs DW:WW is a trade-off (tissue density vs
##                growth); DW:WW is dual and does not share Resource.
##   Distinct   = different roles, no allocation trade-off claimed
##                (Toughness vs exclusive disturbance traits)
## Original Figure 4 is preserved. A and B are comparison alternatives.

r_flex <- 0.3
group_rank <- c(Resource = 1L, Herbivory = 2L, Disturbance = 3L)
trait_rank <- setNames(seq_along(trait_names), trait_names)

pair_func <- purrr::map2_dfr(pairwise_r$trait1, pairwise_r$trait2, function(t1, t2) {
  f1 <- trait_functions[[t1]]
  f2 <- trait_functions[[t2]]
  shared <- intersect(f1, f2)
  has_res  <- "Resource" %in% f1 || "Resource" %in% f2
  has_herb <- "Herbivory" %in% f1 || "Herbivory" %in% f2
  has_dist <- "Disturbance" %in% f1 || "Disturbance" %in% f2
  func_role <- if (length(shared) > 0L) {
    "Shared"
  } else if (has_res && (has_herb || has_dist)) {
    "Trade-off"
  } else if (has_herb && has_dist) {
    "Different"
  } else {
    "Unclear"
  }
  if (length(shared) > 0L) {
    g <- shared[which.min(group_rank[shared])]
    tibble(g1 = g, g2 = g, same_function = TRUE, func_role = func_role)
  } else {
    ord <- names(sort(group_rank[c(f1[[1]], f2[[1]])]))
    tibble(g1 = ord[[1]], g2 = ord[[2]], same_function = FALSE, func_role = func_role)
  }
})

pair_zone_base <- pairwise_r %>%
  bind_cols(pair_func) %>%
  mutate(
    pair = paste(unname(trait_labels_short[trait1]),
                 unname(trait_labels_short[trait2]), sep = " / "),
    absF = abs(r_Fringe),
    absM = abs(r_Mid),
    absC = abs(r_Crest),
    max_abs = pmax(absF, absM, absC),
    mean_r = (r_Fringe + r_Mid + r_Crest) / 3,
    F_on = absF >= r_flex,
    M_on = absM >= r_flex,
    C_on = absC >= r_flex,
    n_present = F_on + M_on + C_on,
    has_pos = (F_on & r_Fringe > 0) | (M_on & r_Mid > 0) | (C_on & r_Crest > 0),
    has_neg = (F_on & r_Fringe < 0) | (M_on & r_Mid < 0) | (C_on & r_Crest < 0),
    reversal_strict = has_pos & has_neg,
    same_sign = (r_Fringe > 0 & r_Mid > 0 & r_Crest > 0) |
      (r_Fringe < 0 & r_Mid < 0 & r_Crest < 0),
    mixed_raw = (r_Fringe > 0 | r_Mid > 0 | r_Crest > 0) &
      (r_Fringe < 0 | r_Mid < 0 | r_Crest < 0),
    g_lo = unname(group_rank[g1]),
    g_hi = unname(group_rank[g2]),
    func_cat = paste(g1, g2, sep = "-"),
    zones_on = paste0(ifelse(F_on, "F", ""), ifelse(M_on, "M", ""), ifelse(C_on, "C", "")),
    band = factor(
      dplyr::case_when(
        n_present == 0 ~ "Weak",
        mixed_raw ~ "Rev",
        r_Fringe > 0 ~ "Pos",
        TRUE ~ "Neg"
      ),
      levels = c("Pos", "Neg", "Rev", "Weak")
    ),
    band_A = factor(
      dplyr::case_when(
        as.character(band) == "Pos" ~ "Consistently positive",
        as.character(band) == "Neg" ~ "Consistently negative",
        as.character(band) == "Rev" ~ "Sign reversal",
        TRUE ~ "Consistently weak"
      ),
      levels = c(
        "Consistently positive",
        "Consistently negative",
        "Sign reversal",
        "Consistently weak"
      )
    ),
    reversal = as.character(band) == "Rev",
    func_B = factor(
      dplyr::recode(as.character(func_role), Different = "Distinct"),
      levels = c("Shared", "Trade-off", "Distinct", "Unclear")
    ),
    pattern_flag = dplyr::case_when(
      mixed_raw & n_present == 0 ~
        "weak_mixed_sign: all |r| < 0.3 so Weak, signs not uniform",
      mixed_raw & n_present > 0 & !reversal_strict ~
        "reversal_by_sign: mixed signs, but opposite pole |r| < 0.3",
      same_sign & n_present > 0 & n_present < 3 ~
        "consistent_uneven: same sign, but not all |r| >= 0.3",
      TRUE ~ NA_character_
    ),
    func_flag = dplyr::case_when(
      func_role == "Different" ~
        "Toughness vs disturbance: distinct roles; no allocation trade-off claimed",
      func_role == "Trade-off" & g1 == "Resource" & g2 == "Herbivory" &
        (trait1 == "DW_WW" | trait2 == "DW_WW") ~
        "Resource vs DW:WW: trade-off (tissue density vs growth); DW:WW is also disturbance",
      TRUE ~ NA_character_
    )
  )

stopifnot(nrow(pair_zone_base) == 36L, dplyr::n_distinct(pair_zone_base$pair) == 36L)

theme_pair_hm <- function() {
  theme_minimal(base_size = 6) +
    theme(
      panel.grid = element_blank(),
      panel.spacing.y = unit(4, "pt"),
      strip.text.y = element_text(size = 6, face = "bold", angle = 270),
      strip.background = element_rect(fill = "grey92", color = NA),
      axis.text.x = element_text(size = 6, color = "black", angle = 45,
                                 hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 5, color = "grey15"),
      axis.ticks = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = 6),
      legend.text = element_text(size = 5.5),
      legend.key.height = unit(5, "pt"),
      legend.key.width = unit(22, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(-4, 0, 0, 0),
      plot.margin = margin(2, 4, 2, 2)
    )
}

plot_pair_heatmap <- function(pz, facet_var, strip_labels = NULL) {
  pz <- pz %>%
    mutate(pair = factor(pair, levels = rev(unique(as.character(pair)))))
  stopifnot(nlevels(pz$pair) == 36L)
  long <- pz %>%
    pivot_longer(
      cols = c(r_Fringe, r_Mid, r_Crest),
      names_to = "zone",
      values_to = "r",
      names_prefix = "r_"
    ) %>%
    mutate(zone = factor(zone, levels = c("Fringe", "Mid", "Crest")))
  p <- ggplot(long, aes(x = zone, y = pair, fill = r)) +
    geom_tile(color = "white", linewidth = 0.15) +
    scale_fill_gradient2(
      low = "#B2182B", mid = "white", high = "#2166AC",
      midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
      name = "r"
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0))
  facet_form <- stats::reformulate(".", facet_var)
  if (is.null(strip_labels)) {
    p <- p + facet_grid(facet_form, scales = "free_y", space = "free_y")
  } else {
    p <- p + facet_grid(facet_form, scales = "free_y", space = "free_y",
                        labeller = as_labeller(strip_labels))
  }
  p +
    labs(x = NULL, y = NULL) +
    theme_pair_hm() +
    guides(fill = guide_colorbar(title.position = "left", title.vjust = 0.8,
                                 barheight = unit(5, "pt"), barwidth = unit(60, "pt")))
}

## Original Figure 4 (function-first, existing labels). Do not overwrite with A/B.
pair_zone <- pair_zone_base %>%
  mutate(
    func_role = factor(
      func_role,
      levels = c("Shared", "Trade-off", "Different", "Unclear")
    )
  ) %>%
  droplevels() %>%
  arrange(func_role, band, trait_rank[trait1], trait_rank[trait2])

p_pair_zone <- plot_pair_heatmap(pair_zone, "func_role")
save_fig(p_pair_zone, "14_correlation_pair_zones", width = 3, height = 4.6)

## Version A: observed correlation pattern.
pair_zone_A <- pair_zone_base %>%
  arrange(
    band_A,
    dplyr::desc(abs(r_Fringe) + abs(r_Mid) + abs(r_Crest)),
    trait_rank[trait1], trait_rank[trait2]
  )
p_pair_zone_A <- plot_pair_heatmap(
  pair_zone_A, "band_A",
  strip_labels = c(
    "Consistently positive" = "Pos.",
    "Consistently negative" = "Neg.",
    "Sign reversal" = "Rev",
    "Consistently weak" = "Weak"
  )
)
save_fig(p_pair_zone_A, "14_correlation_pair_zones_A", width = 3, height = 4.6)

## Version B: functional relationship, then Version A pattern within group.
pair_zone_B <- pair_zone_base %>%
  mutate(func_B = droplevels(func_B)) %>%
  arrange(
    func_B,
    band_A,
    dplyr::desc(same_sign),
    dplyr::desc(mean_r),
    trait_rank[trait1], trait_rank[trait2]
  )
p_pair_zone_B <- plot_pair_heatmap(pair_zone_B, "func_B")
save_fig(p_pair_zone_B, "14_correlation_pair_zones_B", width = 3, height = 4.6)

write_csv(
  pair_zone_base %>%
    dplyr::select(pair, trait1, trait2, func_role, func_B, func_cat, same_function,
                  band, band_A, same_sign, reversal, mixed_raw, n_present, zones_on,
                  r_Fringe, r_Mid, r_Crest, pattern_flag, func_flag),
  file.path(log_dir, "correlation_structure_pair_zone_heatmap.csv")
)

cat("\n----- Figure 4 alternatives: pattern counts -----\n")
print(pair_zone_A %>% count(band_A))
cat("\n----- Figure 4 alternatives: function x pattern -----\n")
print(pair_zone_B %>% count(func_B, band_A))
cat("\n----- Ambiguous / flagged classifications -----\n")
flags <- pair_zone_base %>%
  dplyr::filter(!is.na(pattern_flag) | !is.na(func_flag)) %>%
  dplyr::select(pair, band_A, func_B, r_Fringe, r_Mid, r_Crest,
                pattern_flag, func_flag)
print(flags, n = Inf, width = Inf)
stopifnot(
  nrow(pair_zone_A) == 36L, dplyr::n_distinct(pair_zone_A$pair) == 36L,
  nrow(pair_zone_B) == 36L, dplyr::n_distinct(pair_zone_B$pair) == 36L
)
cat(sprintf("Pair x zone heatmaps: %d pairs each (original + A + B).\n",
            nrow(pair_zone_base)))

## --- F2. Tally: correlation pattern by functional overlap ---------------------
## Two overlap groups (not trade-off status):
##   Shared function    = traits share at least one assigned function (n = 13)
##   No shared function = no function in common (n = 23)
## Pattern uses the same descriptive |r| >= 0.3 rules as Version A (not tests).

overlap_levels <- c("Shared function", "No shared function")
pattern_levels <- c(
  "Consistently positive",
  "Consistently negative",
  "Sign reversal",
  "Consistently weak"
)
pattern_labels <- setNames(pattern_levels, pattern_levels)
pattern_cols <- c(
  "Consistently positive" = "#2166AC",
  "Consistently negative" = "#B2182B",
  "Sign reversal" = "#D55E00",
  "Consistently weak" = "#999999"
)

overlap_pairs <- pair_zone_base %>%
  mutate(
    overlap = factor(
      ifelse(same_function, "Shared function", "No shared function"),
      levels = overlap_levels
    ),
    pattern = factor(as.character(band_A), levels = pattern_levels)
  )
stopifnot(
  nrow(overlap_pairs) == 36L,
  dplyr::n_distinct(overlap_pairs$pair) == 36L,
  sum(overlap_pairs$overlap == "Shared function") == 13L,
  sum(overlap_pairs$overlap == "No shared function") == 23L
)

tally_full <- tidyr::expand_grid(
  overlap = factor(overlap_levels, levels = overlap_levels),
  pattern = factor(pattern_levels, levels = pattern_levels)
) %>%
  dplyr::left_join(
    overlap_pairs %>% count(overlap, pattern, name = "n"),
    by = c("overlap", "pattern")
  ) %>%
  mutate(n = dplyr::coalesce(n, 0L)) %>%
  group_by(overlap) %>%
  mutate(
    n_group = sum(n),
    pct = ifelse(n_group > 0, 100 * n / n_group, 0)
  ) %>%
  ungroup()

tally_wide <- tally_full %>%
  dplyr::select(overlap, pattern, n) %>%
  tidyr::pivot_wider(names_from = pattern, values_from = n) %>%
  mutate(Total = rowSums(dplyr::across(dplyr::all_of(pattern_levels))))
col_tot <- tally_wide %>%
  dplyr::summarise(
    overlap = "Total",
    dplyr::across(dplyr::all_of(c(pattern_levels, "Total")), sum)
  )
tally_table <- bind_rows(tally_wide, col_tot)
stopifnot(
  all(tally_wide$Total == c(13L, 23L)),
  tally_table$Total[tally_table$overlap == "Total"] == 36L
)

write_csv(tally_table, file.path(log_dir, "correlation_structure_overlap_tally.csv"))
write_csv(
  overlap_pairs %>%
    dplyr::select(overlap, pattern, pair, trait1, trait2,
                  r_Fringe, r_Mid, r_Crest, same_function, pattern_flag) %>%
    arrange(overlap, pattern, pair),
  file.path(log_dir, "correlation_structure_overlap_pairs.csv")
)

cat("\n----- Overlap x pattern tally -----\n")
print(tally_table)
cat("\n----- Pairs in each cell -----\n")
overlap_pairs %>%
  arrange(overlap, pattern, pair) %>%
  group_by(overlap, pattern) %>%
  summarise(pairs = paste(pair, collapse = "; "), .groups = "drop") %>%
  print(n = Inf, width = Inf)

bar_df <- tally_full %>%
  mutate(
    overlap_lab = factor(
      paste0(as.character(overlap), "\n(n = ", n_group, ")"),
      levels = paste0(overlap_levels, "\n(n = ", c(13L, 23L), ")")
    ),
    pattern_stack = factor(pattern, levels = rev(pattern_levels)),
    seg_lab = ifelse(n == 0L, "", sprintf("%d (%.0f%%)", n, pct))
  )

p_overlap_bar <- ggplot(bar_df, aes(x = overlap_lab, y = n, fill = pattern_stack)) +
  geom_col(position = "fill", width = 0.62, color = "white", linewidth = 0.4) +
  geom_text(
    aes(label = seg_lab),
    position = position_fill(vjust = 0.5),
    size = 3.1, color = "grey10", lineheight = 0.9
  ) +
  scale_fill_manual(
    values = pattern_cols,
    breaks = pattern_levels,
    labels = unname(pattern_labels[pattern_levels]),
    name = NULL,
    drop = FALSE
  ) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"),
                     expand = c(0, 0), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(
    title = "Correlation-pattern mix by functional overlap",
    subtitle = paste(
      "Same sign = consistent if any |r| >= 0.3; mixed signs = reversal if any |r| >= 0.3.\n",
      "Shared function = at least one assigned function in common."
    ),
    x = NULL, y = "Percent of pairs in group"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 8.5, color = "grey30", lineheight = 1.05),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    axis.text = element_text(color = "black"),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank()
  )

tbl_long <- tally_table %>%
  mutate(row = factor(overlap, levels = rev(c(overlap_levels, "Total")))) %>%
  tidyr::pivot_longer(
    cols = c(all_of(pattern_levels), "Total"),
    names_to = "col", values_to = "n"
  ) %>%
  mutate(
    col = factor(col, levels = c(pattern_levels, "Total"),
                 labels = c(unname(pattern_labels), "Total")),
    fontface = ifelse(row == "Total" | col == "Total", "bold", "plain")
  )

p_overlap_tbl <- ggplot(tbl_long, aes(x = col, y = row, label = n)) +
  geom_tile(fill = "white", color = "grey80", linewidth = 0.4) +
  geom_text(aes(fontface = fontface), size = 3.4, color = "grey10") +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Counts") +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    panel.grid = element_blank(),
    axis.text.x = element_text(color = "black", size = 8.5, face = "bold"),
    axis.text.y = element_text(color = "black", size = 9),
    axis.ticks = element_blank()
  )

p_overlap <- p_overlap_bar / p_overlap_tbl +
  plot_layout(heights = c(1.55, 1))

save_fig(p_overlap, "14_correlation_overlap_tally", width = 7.2, height = 5.4)

## --- F3. 36-pair synthesis table ---------------------------------------------
## One row per unique pair. r values come from pairwise_r (not re-rounded
## source data). Pattern and overlap reuse overlap_pairs / pair_zone_base.
## Biological interpretations are hypothesized categories, not demonstrated
## mechanisms. Only the five category labels are shown.
## Sign reversal is always Environmental context (the relationship changes
## among zones). Consistently weak is always Weak or indirect coupling.

synth_cats <- c(
  "Allometry",
  "Allocation trade-offs",
  "Shared structural or functional demands",
  "Environmental context",
  "Weak or indirect coupling"
)
synth_interp <- tibble::tribble(
  ~pair, ~Interpretation,
  "P.blades / DW:H", "Allometry",
  "SA:DW / Tensile", "Shared structural or functional demands",
  "Height / DW:WW", "Allometry",
  "P.blades / P.holdfast", "Allocation trade-offs",
  "SA:DW / DW:H", "Allometry",
  "SA:DW / DW:WW", "Allometry",
  "Height / P.holdfast", "Environmental context",
  "DW:WW / Tensile", "Shared structural or functional demands",
  "SA:DW / Tooth dens.", "Shared structural or functional demands",
  "Height / Tensile", "Environmental context",
  "Tooth dens. / DW:WW", "Weak or indirect coupling",
  "Height / SA:DW", "Allometry",
  "DW:WW / P.holdfast", "Environmental context",
  "Height / Tooth dens.", "Environmental context",
  "P.holdfast / Tensile", "Environmental context",
  "Tooth dens. / DW:H", "Environmental context",
  "Tooth dens. / Tensile", "Environmental context",
  "DW:WW / DW:H", "Environmental context",
  "DW:H / P.holdfast", "Environmental context",
  "Tooth dens. / P.holdfast", "Environmental context",
  "P.blades / DW:WW", "Environmental context",
  "Height / P.blades", "Environmental context",
  "SA:DW / P.blades", "Weak or indirect coupling",
  "Toughness / DW:WW", "Weak or indirect coupling",
  "Toughness / DW:H", "Weak or indirect coupling",
  "DW:H / Tensile", "Weak or indirect coupling",
  "SA:DW / Toughness", "Weak or indirect coupling",
  "Toughness / Tensile", "Weak or indirect coupling",
  "Toughness / P.holdfast", "Weak or indirect coupling",
  "SA:DW / P.holdfast", "Weak or indirect coupling",
  "Tooth dens. / Toughness", "Weak or indirect coupling",
  "P.blades / Tensile", "Weak or indirect coupling",
  "Height / Toughness", "Weak or indirect coupling",
  "Height / DW:H", "Weak or indirect coupling",
  "P.blades / Toughness", "Weak or indirect coupling",
  "P.blades / Tooth dens.", "Weak or indirect coupling"
)
stopifnot(
  nrow(synth_interp) == 36L,
  dplyr::n_distinct(synth_interp$pair) == 36L,
  all(synth_interp$Interpretation %in% synth_cats)
)

synth <- overlap_pairs %>%
  transmute(
    pair,
    trait1, trait2,
    shared = ifelse(same_function, "Yes", "No"),
    r_Fringe, r_Mid, r_Crest,
    pattern = factor(as.character(pattern), levels = pattern_levels),
    pattern_lab = factor(as.character(pattern), levels = pattern_levels),
    pattern_detail = as.character(pattern),
    pattern_flag
  ) %>%
  arrange(pattern_lab, desc(abs(r_Fringe) + abs(r_Mid) + abs(r_Crest)), pair) %>%
  dplyr::left_join(synth_interp, by = "pair") %>%
  mutate(
    Interpretation = dplyr::case_when(
      as.character(pattern_lab) == "Sign reversal" ~ "Environmental context",
      as.character(pattern_lab) == "Consistently weak" ~ "Weak or indirect coupling",
      !is.na(Interpretation) ~ Interpretation,
      TRUE ~ "Shared structural or functional demands"
    )
  )
stopifnot(nrow(synth) == 36L, all(!is.na(synth$Interpretation)))

src_check <- pairwise_r %>%
  mutate(pair = paste(unname(trait_labels_short[trait1]),
                      unname(trait_labels_short[trait2]), sep = " / ")) %>%
  dplyr::select(pair, src_F = r_Fringe, src_M = r_Mid, src_C = r_Crest)
r_join <- synth %>%
  dplyr::left_join(src_check, by = "pair")
r_ok <- isTRUE(all.equal(r_join$r_Fringe, r_join$src_F)) &&
  isTRUE(all.equal(r_join$r_Mid, r_join$src_M)) &&
  isTRUE(all.equal(r_join$r_Crest, r_join$src_C))
if (!r_ok) {
  warning("Synthesis table r values do not match pairwise_r.")
}

synth_tally <- synth %>%
  count(pattern_lab, shared, name = "n") %>%
  tidyr::complete(pattern_lab, shared = c("Yes", "No"), fill = list(n = 0L))
cat("\n----- Synthesis table tally (pattern x shared function) -----\n")
print(synth_tally %>% tidyr::pivot_wider(names_from = shared, values_from = n) %>%
        mutate(Total = Yes + No))

overlap_tally_from_synth <- synth %>%
  mutate(overlap = ifelse(shared == "Yes", "Shared function", "No shared function")) %>%
  count(overlap, pattern, name = "n") %>%
  tidyr::complete(overlap, pattern, fill = list(n = 0L))
tally_compare <- tally_full %>%
  dplyr::select(overlap, pattern, n_tally = n) %>%
  dplyr::left_join(overlap_tally_from_synth, by = c("overlap", "pattern"))
if (any(tally_compare$n_tally != tally_compare$n)) {
  warning("Synthesis table tally disagrees with overlap tally.")
  print(tally_compare)
} else {
  cat("Synthesis table agrees with overlap tally (36 pairs; no discrepancies).\n")
}

stopifnot(
  nrow(synth) == 36L,
  dplyr::n_distinct(synth$pair) == 36L,
  all(synth$shared %in% c("Yes", "No")),
  all(!is.na(synth$pattern)),
  sum(synth$shared == "Yes") == 13L,
  sum(synth$shared == "No") == 23L
)

write_csv(
  synth %>%
    dplyr::select(
      `Trait pair` = pair,
      `Shared function` = shared,
      `Fringe r` = r_Fringe,
      `Mid r` = r_Mid,
      `Crest r` = r_Crest,
      `Descriptive relationship pattern` = pattern_detail,
      `Biological interpretation` = Interpretation
    ),
  file.path(log_dir, "correlation_structure_pair_synthesis.csv")
)

synth <- synth %>%
  mutate(y = factor(pair, levels = rev(as.character(pair))))

col_levels <- c(
  "Trait pair",
  "Shared\nfunction?",
  "Fringe r",
  "Mid r",
  "Crest r",
  "Relationship\npattern",
  "Biological\ninterpretation"
)
col_df <- tibble(
  x = col_levels,
  w = c(2.08, 0.68, 0.58, 0.52, 0.58, 1.18, 1.80)
) %>%
  mutate(
    xmax = cumsum(w),
    xmin = xmax - w,
    xmid = (xmin + xmax) / 2
  )

pattern_disp <- c(
  "Consistently positive" = "Consistently\npositive",
  "Consistently negative" = "Consistently\nnegative",
  "Sign reversal" = "Sign reversal",
  "Consistently weak" = "Consistently\nweak"
)
interp_disp <- c(
  "Allometry" = "Allometry",
  "Allocation trade-offs" = "Allocation\ntrade-offs",
  "Shared structural or functional demands" = "Shared structural or\nfunctional demands",
  "Environmental context" = "Environmental\ncontext",
  "Weak or indirect coupling" = "Weak or indirect\ncoupling"
)

text_cells <- bind_rows(
  tibble(x = "Trait pair", y = synth$y, lab = synth$pair,
         pattern_lab = synth$pattern_lab),
  tibble(x = "Shared\nfunction?", y = synth$y, lab = synth$shared,
         pattern_lab = synth$pattern_lab),
  tibble(x = "Relationship\npattern", y = synth$y,
         lab = unname(pattern_disp[synth$pattern_detail]),
         pattern_lab = synth$pattern_lab),
  tibble(x = "Biological\ninterpretation", y = synth$y,
         lab = unname(interp_disp[synth$Interpretation]),
         pattern_lab = synth$pattern_lab)
) %>%
  dplyr::left_join(col_df, by = "x")

r_cells <- synth %>%
  tidyr::pivot_longer(
    cols = c(r_Fringe, r_Mid, r_Crest),
    names_to = "r_col", values_to = "r"
  ) %>%
  mutate(
    x = dplyr::recode(r_col, r_Fringe = "Fringe r", r_Mid = "Mid r", r_Crest = "Crest r"),
    lab = sprintf("%.2f", r),
    txt = ifelse(abs(r) >= 0.55, "white", "grey10")
  ) %>%
  dplyr::left_join(col_df, by = "x")

bg_cells <- tidyr::expand_grid(x = col_levels, y = synth$y) %>%
  dplyr::left_join(
    tibble(y = synth$y, pattern_lab = synth$pattern_lab, shared = synth$shared),
    by = "y"
  ) %>%
  dplyr::left_join(col_df, by = "x")

p_synth <- ggplot() +
  geom_tile(
    data = bg_cells,
    aes(x = xmid, y = y, width = w, height = 1),
    fill = "white", color = "grey88", linewidth = 0.25
  ) +
  geom_tile(
    data = dplyr::filter(bg_cells, x == "Shared\nfunction?", shared == "Yes"),
    aes(x = xmid, y = y, width = w, height = 1),
    fill = "grey94", color = "grey88", linewidth = 0.25
  ) +
  geom_tile(
    data = r_cells,
    aes(x = xmid, y = y, width = w, height = 1, fill = r),
    color = "white", linewidth = 0.25
  ) +
  geom_text(
    data = dplyr::filter(text_cells, x != "Biological\ninterpretation"),
    aes(x = xmid, y = y, label = lab),
    size = 2.45, color = "grey10", lineheight = 0.92
  ) +
  geom_text(
    data = dplyr::filter(text_cells, x == "Biological\ninterpretation"),
    aes(x = xmid, y = y, label = lab),
    size = 2.15, color = "grey10", lineheight = 0.92, hjust = 0.5
  ) +
  geom_text(data = r_cells, aes(x = xmid, y = y, label = lab, color = txt),
            size = 2.5, fontface = "bold", show.legend = FALSE) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "white", high = "#2166AC",
    midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
    name = "r"
  ) +
  scale_color_identity() +
  scale_x_continuous(
    breaks = col_df$xmid, labels = col_df$x,
    expand = c(0, 0), position = "top"
  ) +
  scale_y_discrete(expand = c(0, 0), drop = TRUE) +
  coord_cartesian(xlim = c(min(col_df$xmin), max(col_df$xmax)), clip = "off") +
  facet_grid(pattern_lab ~ ., scales = "free_y", space = "free_y") +
  labs(
    x = NULL, y = NULL,
    title = "Trait-pair correlations across reef zones",
    caption = paste0(
      "Consistently positive / negative: same sign in all three zones, with |r| >= 0.3 in at least one zone. ",
      "Sign reversal: mixed signs, with |r| >= 0.3 in at least one zone.\n",
      "Consistently weak: |r| < 0.3 in all three zones. ",
      "Shared function = Yes if traits share at least one assigned role. ",
      "Categories are descriptive; they are not tests of whether zones differ. ",
      "Sign reversal is treated as environmental context; consistently weak as weak or indirect coupling. ",
      "Biological interpretations are hypothesized categories, not demonstrated mechanisms."
    )
  ) +
  theme_minimal(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = NA, color = NA),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.15),
    panel.spacing.y = unit(6, "pt"),
    strip.text = element_blank(),
    strip.background = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 7.5, face = "bold", color = "black",
                               lineheight = 0.95),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7.5),
    legend.key.height = unit(7, "pt"),
    legend.key.width = unit(22, "pt"),
    plot.title = element_text(face = "bold", size = 12),
    plot.caption = element_text(size = 7, color = "grey30", hjust = 0,
                                lineheight = 1.15),
    plot.margin = margin(6, 8, 10, 6)
  ) +
  guides(fill = guide_colorbar(title.position = "left", title.vjust = 0.8,
                               barheight = unit(7, "pt"), barwidth = unit(70, "pt")))

save_fig(p_synth, "14_correlation_pair_synthesis", width = 8.6, height = 11.2)

## --- G. Trait networks by zone (He et al. 2020 force-directed style) ----------
## Edge if |r| >= 0.3 in that zone (same cutoff as the pair table). Layout is
## Fruchterman-Reingold weighted by |r|: stronger associations sit closer,
## whether the correlation is positive or negative (He / MultiTraits PTN
## convention). Sign is shown only by edge colour. Node size = degree.

r_ptn <- 0.3
n_trait <- length(trait_names)
n_possible <- n_trait * (n_trait - 1L) / 2L

ptn_edges <- pairwise_r %>%
  tidyr::pivot_longer(
    cols = c(r_Fringe, r_Mid, r_Crest),
    names_to = "zone",
    values_to = "r",
    names_prefix = "r_"
  ) %>%
  mutate(
    keep = abs(r) >= r_ptn,
    zone = factor(zone, levels = zones),
    from = trait1,
    to = trait2
  )

ptn_nodes_base <- tibble(
  name  = trait_names,
  short = unname(trait_abbrev[trait_names]),
  group = vapply(
    trait_names,
    function(nm) paste(trait_functions[[nm]], collapse = "+"),
    character(1)
  )
)

ptn_node_metrics <- purrr::map_dfr(zones, function(z) {
  ed <- ptn_edges %>% dplyr::filter(zone == z, keep)
  deg <- setNames(integer(n_trait), trait_names)
  if (nrow(ed) > 0) {
    tab <- table(c(ed$from, ed$to))
    deg[names(tab)] <- as.integer(tab)
  }
  tibble(
    zone = z,
    trait = trait_names,
    short = unname(trait_abbrev[trait_names]),
    group = vapply(
      trait_names,
      function(nm) paste(trait_functions[[nm]], collapse = "+"),
      character(1)
    ),
    degree = unname(deg)
  )
})

ptn_graph_metrics <- ptn_node_metrics %>%
  group_by(zone) %>%
  summarise(
    n_nodes = n(),
    n_edges = sum(degree) / 2,
    edge_density = n_edges / n_possible,
    mean_degree = mean(degree),
    hub = paste(short[degree == max(degree) & degree > 0], collapse = ", "),
    .groups = "drop"
  ) %>%
  mutate(zone = factor(zone, levels = zones))

write_csv(ptn_node_metrics, file.path(log_dir, "correlation_structure_ptn_node_degree.csv"))
write_csv(ptn_graph_metrics, file.path(log_dir, "correlation_structure_ptn_metrics.csv"))
print(ptn_graph_metrics)
print(ptn_edges %>% filter(keep) %>% count(zone))

group_cols <- c(
  Resource    = "#009E73",
  Herbivory   = "#E69F00",
  Disturbance = "#56B4E9"
)
edge_cols <- c(negative = "#B2182B", positive = "#2166AC")

# Node radius in layout units after coords are scaled to ~[-1, 1].
ptn_radius <- function(degree) 0.055 + 0.012 * degree

ptn_wedges <- function(nd) {
  if (nrow(nd) == 0L) {
    return(tibble(x = numeric(), y = numeric(), r = numeric(),
                  fill_g = factor(levels = names(group_cols)),
                  start = numeric(), end = numeric()))
  }
  purrr::map_dfr(seq_len(nrow(nd)), function(i) {
    funs <- trait_functions[[nd$name[i]]]
    funs <- funs[order(unname(group_rank[funs]))]
    n <- length(funs)
    tibble(
      x = nd$x[i], y = nd$y[i], r = nd$r[i],
      fill_g = factor(funs, levels = names(group_cols)),
      start = (seq_len(n) - 1L) / n * 2 * pi,
      end = seq_len(n) / n * 2 * pi
    )
  })
}

# Force-directed layout: weights = |r| so strong + and - both attract.
# Isolates are parked just outside the scaled connected component.
ptn_layout_zone <- function(zone_name, seed = 1L) {
  ed <- ptn_edges %>%
    dplyr::filter(zone == zone_name, keep) %>%
    transmute(
      from, to, r,
      weight = abs(r),
      abs_r = abs(r),
      sign = ifelse(r > 0, "positive", "negative")
    )
  nd <- ptn_nodes_base %>%
    left_join(
      ptn_node_metrics %>%
        dplyr::filter(zone == zone_name) %>%
        dplyr::select(name = trait, degree),
      by = "name"
    )
  g <- igraph::graph_from_data_frame(
    d = ed[, c("from", "to", "weight", "abs_r", "sign", "r")],
    vertices = nd,
    directed = FALSE
  )
  set.seed(seed)
  if (igraph::ecount(g) > 0) {
    lay <- igraph::layout_with_fr(g, weights = igraph::E(g)$weight, niter = 2000)
  } else {
    lay <- cbind(
      cos(2 * pi * seq_len(n_trait) / n_trait),
      sin(2 * pi * seq_len(n_trait) / n_trait)
    )
  }
  connected <- igraph::degree(g) > 0
  if (any(connected)) {
    cx <- mean(lay[connected, 1])
    cy <- mean(lay[connected, 2])
    lay[, 1] <- lay[, 1] - cx
    lay[, 2] <- lay[, 2] - cy
    sc <- max(abs(lay[connected, ]), 1e-6)
    lay <- lay / sc
  }
  if (any(!connected)) {
    n_iso <- sum(!connected)
    ang <- seq(0, 2 * pi, length.out = n_iso + 1L)[seq_len(n_iso)]
    lay[!connected, 1] <- 1.35 * cos(ang)
    lay[!connected, 2] <- 1.35 * sin(ang)
  }
  nd$x <- lay[, 1]
  nd$y <- lay[, 2]
  nd$r <- ptn_radius(nd$degree)
  nd$n_fun <- lengths(trait_functions[nd$name])
  nd$fill_g <- factor(
    vapply(nd$name, function(nm) trait_functions[[nm]][[1]], character(1)),
    levels = names(group_cols)
  )
  list(nd = nd, ed = ed, g = g)
}

make_ptn_panel <- function(zone_name, seed = 1L) {
  lay <- ptn_layout_zone(zone_name, seed = seed)
  nd <- lay$nd
  ed <- lay$ed
  nd_single <- dplyr::filter(nd, n_fun == 1L)
  nd_dual   <- dplyr::filter(nd, n_fun > 1L)
  wedges    <- ptn_wedges(nd_dual)
  ttl <- sprintf("%s   %d pairs |r| >= 0.3", zone_name, nrow(ed))
  tg <- tidygraph::tbl_graph(nodes = nd, edges = ed, directed = FALSE)

  p <- ggraph(tg, layout = "manual", x = nd$x, y = nd$y)
  if (nrow(ed) > 0) {
    p <- p + geom_edge_link(
      aes(width = abs_r, colour = sign),
      alpha = 0.8, lineend = "round"
    )
  }
  if (nrow(wedges) > 0) {
    p <- p + geom_arc_bar(
      data = wedges,
      aes(x0 = x, y0 = y, r0 = 0, r = r, start = start, end = end, fill = fill_g),
      colour = NA, inherit.aes = FALSE
    )
  }
  p +
    scale_edge_colour_manual(values = edge_cols, guide = "none") +
    scale_edge_width(range = c(0.45, 2.2), limits = c(0.3, 1), guide = "none") +
    geom_circle(
      data = nd_single,
      aes(x0 = x, y0 = y, r = r, fill = fill_g),
      colour = "grey20", linewidth = 0.35, inherit.aes = FALSE
    ) +
    geom_circle(
      data = nd_dual,
      aes(x0 = x, y0 = y, r = r),
      fill = NA, colour = "grey20", linewidth = 0.35, inherit.aes = FALSE
    ) +
    ggrepel::geom_text_repel(
      data = nd, aes(x = x, y = y, label = short),
      size = 2.3, color = "grey15",
      box.padding = 0.22, point.padding = 0.28,
      min.segment.length = 0.15, segment.color = "grey70",
      segment.size = 0.25, max.overlaps = Inf, seed = seed
    ) +
    scale_fill_manual(values = group_cols, guide = "none", drop = FALSE) +
    coord_equal(xlim = c(-1.7, 1.7), ylim = c(-1.7, 1.7), expand = FALSE) +
    labs(title = ttl) +
    theme_void(base_size = 8) +
    theme(
      plot.title = element_text(face = "bold", size = 8, hjust = 0.5,
                                margin = margin(b = 2)),
      legend.position = "none",
      plot.margin = margin(4, 6, 2, 6)
    )
}

# Different seeds per zone so each panel settles independently.
ptn_seeds <- c(Fringe = 11L, Mid = 22L, Crest = 33L)
ptn_panels <- lapply(zones, function(z) make_ptn_panel(z, seed = ptn_seeds[[z]]))

key_df <- tibble(
  lab = c("Resource", "Herbivory", "Disturbance",
          "r < 0", "r > 0"),
  x = 1:5,
  fill = c(unname(group_cols), NA, NA),
  col = c(rep("grey20", 3), unname(edge_cols[c("negative", "positive")])),
  kind = c(rep("node", 3), rep("edge", 2))
)
p_key <- ggplot(key_df, aes(x, y = 1)) +
  geom_point(data = ~ dplyr::filter(.x, kind == "node"),
             aes(fill = fill), shape = 21, size = 3, color = "grey20") +
  geom_segment(data = ~ dplyr::filter(.x, kind == "edge"),
               aes(x = x - 0.18, xend = x + 0.18, y = 1, yend = 1, colour = col),
               linewidth = 1.15) +
  geom_text(aes(label = lab), vjust = -1.15, size = 2.4, color = "grey20") +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0.4, 5.6)) +
  scale_y_continuous(limits = c(0.7, 1.55)) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 2, 0))

p_ptn <- wrap_plots(ptn_panels, ncol = 3) / p_key +
  plot_layout(heights = c(1, 0.16)) +
  plot_annotation(
    title = "Trait networks by reef zone",
    subtitle = paste(
      "Edge if |r| >= 0.3. Force-directed layout weighted by |r|",
      "(stronger associations sit closer; sign does not repel).",
      "Colour = sign of r. Line width = |r|. Node size = number of links."
    )
  )

save_fig(p_ptn, "14_correlation_ptn_zones", width = 9.6, height = 4.5)

message("Done. CSVs in logs/ ; figures in figures/14_correlation_*")
message("Taxonomy figure: 14_correlation_trajectories (universal / clear in 2 / clear in 1)")
message("Persistence heatmap: 14_correlation_persistence (lower triangle, corner-clustered)")
message("Compact pair x zone heatmap: 14_correlation_pair_zones (original); _A pattern; _B function")
message("Overlap tally: 14_correlation_overlap_tally (pattern mix by shared vs no shared function)")
message("Pair synthesis table: 14_correlation_pair_synthesis (36 rows; interpretation blank)")
message("Trait networks: 14_correlation_ptn_zones (force-directed |r| layout by zone)")
