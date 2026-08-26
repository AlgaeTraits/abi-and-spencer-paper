## =============================================================================
## TRAIT CORRELATION STRUCTURE ACROSS REEF ZONES
## =============================================================================
## Question: are pairwise trait relationships (correlations / trade-offs)
## maintained across reef zones?
##
## Approach A:
##   - Z-score traits globally (all individuals), then correlate within zone
##   - All 45 trait pairs x 3 zone-pair comparisons (Fringe-Mid, Fringe-Crest,
##     Mid-Crest) with Fisher z tests; FDR across 135 tests
##   - Mantel tests comparing whole correlation structures between zones
##
## Uses the same sample filter and 10-trait set as cat.R (Top bommies only).
## Outputs: figures/14_correlation_* ; logs/correlation_structure*
##   - 14_correlation_structure: absolute r heatmaps (global + 3 zones)
##   - 14_correlation_mantel_pairs: genetics-style Mantel pairs scatter
##   - 14_correlation_delta_r: Delta-r heatmaps (which pairs differ)
##   - 14_correlation_drivers: ranked signed delta-r with bootstrap CIs
##   - 14_correlation_trajectories: Pass1 any-zone clear; Pass2 n=3/2/1 taxonomy
##   - 14_correlation_persistence: clustered pair heatmap of n zones clearing |r|>=0.4
## =============================================================================

library(tidyverse)
library(vegan)
library(corrplot)
library(patchwork)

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
    SA_WW = SA_cm2 / Wet_weight_g,
    WW_H  = Wet_weight_g / Height_cm
  )

trait_names <- c(
  "Height_cm", "SA_WW", "Prop_blades",
  "Toughness_g", "DW_WW",
  "WW_H", "Prop_holdfast", "Tensile_kg",
  "Teeth_avg", "Tooth_cm_blade"
)

trait_labels <- c(
  Height_cm      = "Height (cm)",
  SA_WW          = "SA:WW",
  Prop_blades    = "Prop. blades",
  Toughness_g    = "Toughness (g)",
  DW_WW          = "DW:WW",
  WW_H           = "WW:H",
  Prop_holdfast  = "Prop. holdfast",
  Tensile_kg     = "Tensile strength (kg)",
  Teeth_avg      = "Mean teeth",
  Tooth_cm_blade = "Teeth cm^-1 blade"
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
      "Pearson r within each group; Fisher z tests compare zone pairs for all 45 trait pairs.",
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
      sprintf("Pass 1: %d / 45 pairs clear the threshold in any zone (%d never clear).",
              sum(pair_class$n_clear >= 1), sum(pair_class$n_clear == 0)),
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

message("Done. CSVs in logs/ ; figures in figures/14_correlation_*")
message("Taxonomy figure: 14_correlation_trajectories (universal / clear in 2 / clear in 1)")
message("Persistence heatmap: 14_correlation_persistence (lower triangle, corner-clustered)")
