library(tidyverse)
library(vegan)
library(FactoMineR)
library(ggrepel)
library(patchwork)
library(multcompView)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE))
} else if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  dirname(normalizePath(rstudioapi::getActiveDocumentContext()$path, mustWork = TRUE))
} else {
  getwd()
}

repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
input_csv <- file.path(repo_dir, "Turb_traits.csv")
output_dir <- file.path(repo_dir, "9_traits_analysis", "outputs")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

theme_set(theme_classic(base_size = 11))

reef_zone_palette <- c("Fringe" = "#1b9e77", "Mid" = "#56B4E9", "Crest" = "#E69F00")
bommie_palette <- c("Top" = "#E69F00", "Bottom" = "#56B4E9")

theme_manuscript <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.35),
      axis.ticks = element_line(color = "black", linewidth = 0.35),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

clean_name <- function(x) trimws(x)

safe_skew <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3 || sd(x) == 0) return(NA_real_)
  mean((x - mean(x))^3) / sd(x)^3
}

standard_error <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

panel_letters <- function(y, groups) {
  groups <- factor(groups)
  group_means <- tapply(y, groups, mean, na.rm = TRUE)
  ordered_groups <- names(sort(group_means))

  assign_ordered_letters <- function(sig_mat) {
    letters_out <- setNames(rep("", length(ordered_groups)), ordered_groups)
    letter_sets <- list()
    alphabet <- letters
    for (g in ordered_groups) {
      placed <- FALSE
      for (i in seq_along(letter_sets)) {
        existing <- letter_sets[[i]]
        can_share <- all(!sig_mat[g, existing])
        if (can_share) {
          letter_sets[[i]] <- c(existing, g)
          letters_out[g] <- paste0(letters_out[g], alphabet[i])
          placed <- TRUE
          break
        }
      }
      if (!placed) {
        letter_sets[[length(letter_sets) + 1]] <- g
        letters_out[g] <- alphabet[length(letter_sets)]
      }
    }
    tibble(group = names(letters_out), letters = unname(letters_out))
  }

  if (nlevels(groups) == 2) {
    p <- t.test(y ~ groups)$p.value
    sig_mat <- matrix(FALSE, nrow = 2, ncol = 2, dimnames = list(levels(groups), levels(groups)))
    if (is.finite(p) && p < 0.05) {
      sig_mat[1, 2] <- TRUE
      sig_mat[2, 1] <- TRUE
    }
    return(assign_ordered_letters(sig_mat))
  }

  tuk <- TukeyHSD(aov(y ~ groups))$groups[, "p adj"]
  sig_mat <- matrix(FALSE, nrow = nlevels(groups), ncol = nlevels(groups), dimnames = list(levels(groups), levels(groups)))
  for (comparison in names(tuk)) {
    pair <- strsplit(comparison, "-", fixed = TRUE)[[1]]
    if (length(pair) == 2 && is.finite(tuk[[comparison]]) && tuk[[comparison]] < 0.05) {
      sig_mat[pair[1], pair[2]] <- TRUE
      sig_mat[pair[2], pair[1]] <- TRUE
    }
  }
  assign_ordered_letters(sig_mat)
}

make_trait_data <- function(raw) {
  names(raw) <- clean_name(names(raw))
  if (!"DW_WW" %in% names(raw)) {
    dw_ww_col <- grep("^DW_WW", names(raw), value = TRUE)[1]
    raw$DW_WW <- raw[[dw_ww_col]]
  }
  if (!"Tooth_cm_blade" %in% names(raw) && "Tooth_Blade" %in% names(raw)) {
    raw$Tooth_cm_blade <- raw$Tooth_Blade
  }

  raw %>%
    mutate(
      Reef_area = str_trim(Reef_area),
      Bommie = str_trim(Bommie),
      Replicate = str_trim(Replicate),
      WW_H = Wet_weight_g / Height_cm,
      Prop_blade = DW_Blades / DW_total,
      Prop_holdfast = DW_Holdfast / DW_total,
      Mean_tooth_abundance_per_blade = rowMeans(
        across(c(Bottom_total_teeth, Middle_total_teeth, Top_total_teeth)),
        na.rm = TRUE
      )
    )
}

candidate_traits <- c(
  "Height_cm",
  "SA_DW",
  "SA_V",
  "Prop_blade",
  "Toughness_g",
  "DW_WW",
  "WW_H",
  "Prop_holdfast",
  "Tensile_kg",
  "Mean_tooth_abundance_per_blade",
  "Tooth_cm_blade"
)

primary_traits <- c(
  "Height_cm",
  "SA_DW",
  "Prop_blade",
  "Toughness_g",
  "DW_WW",
  "WW_H",
  "Prop_holdfast",
  "Tensile_kg",
  "Tooth_cm_blade"
)

results2_traits <- c(
  "Height_cm",
  "SA_DW",
  "Prop_blade",
  "Toughness_g",
  "DW_WW",
  "WW_H",
  "Prop_holdfast",
  "Tensile_kg",
  "Mean_tooth_abundance_per_blade"
)

trait_labels <- tibble::tribble(
  ~Trait, ~Label, ~Short_Label, ~Typology,
  "Height_cm", "Height", "Height", "Resource acquisition",
  "SA_DW", "SA:DW", "SA:DW", "Resource acquisition",
  "SA_V", "SA:V", "SA:V", "Resource acquisition",
  "Prop_blade", "Proportional blade biomass", "Blade biomass", "Resource acquisition",
  "Toughness_g", "Toughness", "Toughness", "Resistance to herbivory",
  "DW_WW", "DW:WW", "DW:WW", "Resistance to herbivory",
  "WW_H", "WW:H", "WW:H", "Resistance to physical disturbance",
  "Prop_holdfast", "Proportional holdfast biomass", "Holdfast biomass", "Resistance to physical disturbance",
  "Tensile_kg", "Tensile strength", "Tensile strength", "Resistance to physical disturbance",
  "Mean_tooth_abundance_per_blade", "Mean tooth abundance per blade", "Mean teeth/blade", "Dentition",
  "Tooth_cm_blade", "Tooth density per cm blade", "Teeth/cm blade", "Dentition"
)

raw <- read_csv(input_csv, show_col_types = FALSE)
dat <- make_trait_data(raw)

write_csv(dat, file.path(output_dir, "cleaned_trait_dataset.csv"))

candidate_matrix <- dat %>% select(all_of(candidate_traits))
candidate_summary <- candidate_matrix %>%
  pivot_longer(everything(), names_to = "Trait", values_to = "Value") %>%
  group_by(Trait) %>%
  summarize(
    n = sum(!is.na(Value)),
    missing = sum(is.na(Value)),
    min = min(Value, na.rm = TRUE),
    mean = mean(Value, na.rm = TRUE),
    sd = sd(Value, na.rm = TRUE),
    median = median(Value, na.rm = TRUE),
    max = max(Value, na.rm = TRUE),
    skewness = safe_skew(Value),
    .groups = "drop"
  ) %>%
  left_join(trait_labels, by = "Trait") %>%
  select(Trait, Label, Short_Label, Typology, everything())

write_csv(candidate_summary, file.path(output_dir, "candidate_trait_summary.csv"))

candidate_cor <- cor(candidate_matrix, use = "pairwise.complete.obs")
write_csv(
  as.data.frame(candidate_cor) %>% rownames_to_column("Trait"),
  file.path(output_dir, "candidate_trait_correlations.csv")
)

high_correlations <- as.data.frame(as.table(candidate_cor)) %>%
  filter(as.character(Var1) < as.character(Var2)) %>%
  mutate(abs_r = abs(Freq)) %>%
  filter(abs_r >= 0.70) %>%
  arrange(desc(abs_r)) %>%
  rename(Trait_1 = Var1, Trait_2 = Var2, r = Freq)

write_csv(high_correlations, file.path(output_dir, "high_trait_correlations_ge_0.70.csv"))

cor_long <- as.data.frame(as.table(candidate_cor)) %>%
  rename(Trait_1 = Var1, Trait_2 = Var2, r = Freq) %>%
  left_join(trait_labels %>% select(Trait, Short_Label), by = c("Trait_1" = "Trait")) %>%
  rename(Label_1 = Short_Label) %>%
  left_join(trait_labels %>% select(Trait, Short_Label), by = c("Trait_2" = "Trait")) %>%
  rename(Label_2 = Short_Label) %>%
  mutate(
    Label_1 = factor(Label_1, levels = trait_labels$Short_Label[match(candidate_traits, trait_labels$Trait)]),
    Label_2 = factor(Label_2, levels = rev(trait_labels$Short_Label[match(candidate_traits, trait_labels$Trait)]))
  )

p_cor <- ggplot(cor_long, aes(Label_1, Label_2, fill = r)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) +
  scale_fill_gradient2(limits = c(-1, 1), low = "#33658A", mid = "white", high = "#D95D39") +
  coord_equal() +
  labs(x = NULL, y = NULL, fill = "r") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(output_dir, "candidate_trait_correlation_matrix.png"), p_cor, width = 8, height = 7, dpi = 300)

prepare_matrix <- function(df, traits, group_cols) {
  trait_values <- df %>% select(all_of(traits))
  transform_table <- tibble(
    Trait = traits,
    skewness_raw = map_dbl(traits, ~ safe_skew(trait_values[[.x]])),
    transform = if_else(skewness_raw > 1 & map_lgl(traits, ~ all(trait_values[[.x]] > 0, na.rm = TRUE)), "log", "none")
  )

  transformed <- trait_values
  for (i in seq_len(nrow(transform_table))) {
    tr <- transform_table$Trait[i]
    if (transform_table$transform[i] == "log") {
      transformed[[tr]] <- log(transformed[[tr]])
    }
  }

  complete_idx <- complete.cases(transformed)
  list(
    metadata = df[complete_idx, group_cols, drop = FALSE],
    raw_traits = trait_values[complete_idx, , drop = FALSE],
    transformed_traits = transformed[complete_idx, , drop = FALSE],
    scaled_matrix = scale(transformed[complete_idx, , drop = FALSE]) %>% as.data.frame(),
    transform_table = transform_table,
    excluded = df[!complete_idx, c(group_cols, traits), drop = FALSE]
  )
}

run_pca <- function(prepped, label) {
  pca <- prcomp(prepped$scaled_matrix, center = FALSE, scale. = FALSE)
  eig <- pca$sdev^2
  eig_tbl <- tibble(
    PC = paste0("PC", seq_along(eig)),
    eigenvalue = eig,
    variance_percent = eig / sum(eig) * 100,
    cumulative_percent = cumsum(eig / sum(eig) * 100),
    retain_kaiser = eigenvalue > 1
  )

  loadings <- as.data.frame(pca$rotation) %>%
    rownames_to_column("Trait") %>%
    pivot_longer(starts_with("PC"), names_to = "PC", values_to = "loading") %>%
    left_join(trait_labels, by = "Trait") %>%
    group_by(PC) %>%
    mutate(contribution_percent = loading^2 / sum(loading^2) * 100) %>%
    ungroup()

  scores <- as.data.frame(pca$x) %>%
    bind_cols(prepped$metadata)

  write_csv(eig_tbl, file.path(output_dir, paste0(label, "_pca_eigenvalues.csv")))
  write_csv(loadings, file.path(output_dir, paste0(label, "_pca_loadings_contributions.csv")))
  write_csv(scores, file.path(output_dir, paste0(label, "_pca_scores.csv")))

  list(pca = pca, eigenvalues = eig_tbl, loadings = loadings, scores = scores)
}

plot_pca <- function(pca_res, color_col, label, shape_col = NULL) {
  pc1 <- pca_res$eigenvalues$variance_percent[1]
  pc2 <- pca_res$eigenvalues$variance_percent[2]
  n_traits <- length(unique(pca_res$loadings$Trait))
  null_contribution <- 100 / n_traits
  palette <- if (color_col == "Bommie") bommie_palette else reef_zone_palette
  group_levels <- names(palette)[names(palette) %in% unique(as.character(pca_res$scores[[color_col]]))]

  arrows <- pca_res$loadings %>%
    filter(PC %in% c("PC1", "PC2")) %>%
    select(Trait, Label, Short_Label, Typology, PC, loading, contribution_percent) %>%
    pivot_wider(names_from = PC, values_from = c(loading, contribution_percent)) %>%
    mutate(across(starts_with("loading_"), as.numeric))

  arrow_scale <- min(
    diff(range(pca_res$scores$PC1)) / (2.5 * max(abs(arrows$loading_PC1))),
    diff(range(pca_res$scores$PC2)) / (2.5 * max(abs(arrows$loading_PC2)))
  )
  arrows <- arrows %>%
    mutate(
      arrow_x = loading_PC1 * arrow_scale,
      arrow_y = loading_PC2 * arrow_scale,
      label_x = arrow_x * 1.12,
      label_y = arrow_y * 1.12
    )

  hulls <- pca_res$scores %>%
    mutate(group_value = .data[[color_col]]) %>%
    group_by(group_value) %>%
    slice(chull(PC1, PC2)) %>%
    ungroup()

  base <- ggplot(pca_res$scores, aes(x = PC1, y = PC2, color = .data[[color_col]])) +
    geom_hline(yintercept = 0, color = "gray72", linewidth = 0.35) +
    geom_vline(xintercept = 0, color = "gray72", linewidth = 0.35) +
    geom_polygon(
      data = hulls,
      aes(x = PC1, y = PC2, fill = group_value, group = group_value),
      color = "gray25",
      linewidth = 0.45,
      alpha = 0.16,
      inherit.aes = FALSE
    ) +
    geom_point(aes(fill = .data[[color_col]]), shape = 21, size = 2.5, alpha = 0.9, stroke = 0.25) +
    geom_segment(
      data = arrows,
      aes(x = 0, y = 0, xend = arrow_x, yend = arrow_y),
      arrow = arrow(length = unit(0.15, "cm")),
      inherit.aes = FALSE,
      color = "gray25",
      linewidth = 0.45
    ) +
    geom_text_repel(
      data = arrows,
      aes(x = label_x, y = label_y, label = Short_Label),
      inherit.aes = FALSE,
      color = "gray10",
      size = 2.8,
      show.legend = FALSE,
      min.segment.length = 0,
      box.padding = 0.3,
      point.padding = 0.2,
      max.overlaps = Inf
    ) +
    labs(
      x = sprintf("PC1 (%.1f%%)", pc1),
      y = sprintf("PC2 (%.1f%%)", pc2),
      color = NULL,
      fill = if (color_col == "Bommie") "Bommie position" else "Reef zone"
    ) +
    scale_color_manual(values = palette, breaks = group_levels, guide = "none") +
    scale_fill_manual(values = palette, breaks = group_levels) +
    guides(fill = guide_legend(override.aes = list(shape = 22, size = 5, alpha = 0.18))) +
    theme_manuscript(base_size = 12)

  ggsave(file.path(output_dir, paste0(label, "_pca_biplot.png")), base, width = 7, height = 5.5, dpi = 300)
  ggsave(file.path(output_dir, paste0(label, "_pca_biplot_manuscript.png")), base, width = 7, height = 5.5, dpi = 300)

  contrib <- pca_res$loadings %>%
    filter(PC %in% c("PC1", "PC2", "PC3")) %>%
    left_join(pca_res$eigenvalues %>% select(PC, variance_percent), by = "PC") %>%
    mutate(
      PC_label = sprintf("%s (%.1f%%)", PC, variance_percent),
      Short_Label = reorder(Short_Label, contribution_percent)
    )

  p_contrib <- ggplot(contrib, aes(Short_Label, contribution_percent)) +
    geom_col(width = 0.72, fill = "gray35") +
    geom_hline(yintercept = null_contribution, linetype = "dashed", color = "#b2182b", linewidth = 0.45) +
    facet_wrap(~ PC_label, nrow = 1, scales = "free_x") +
    labs(
      title = "Trait contributions to PCA axes",
      subtitle = sprintf("Dashed line = null expectation (100/%d = %.1f%%)", n_traits, null_contribution),
      x = NULL,
      y = "Contribution (%)"
    ) +
    theme_manuscript(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.position = "none",
      strip.text = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(color = "gray25")
    )

  ggsave(file.path(output_dir, paste0(label, "_pca_contributions_pc1_pc3.png")), p_contrib, width = 8, height = 4.8, dpi = 300)
  ggsave(file.path(output_dir, paste0(label, "_pca_contributions_pc1_pc3_manuscript.png")), p_contrib, width = 9, height = 4.6, dpi = 300)

  combined <- base / p_contrib + plot_layout(heights = c(3, 2))
  ggsave(file.path(output_dir, paste0(label, "_pca_biplot_with_contributions.png")), combined, width = 8.5, height = 9.5, dpi = 300)
  ggsave(file.path(output_dir, paste0(label, "_pca_biplot_with_contributions_manuscript.png")), combined, width = 8.5, height = 9.5, dpi = 300)
}

pairwise_permanova <- function(matrix, groups, label) {
  groups <- factor(groups)
  pairs <- combn(levels(groups), 2, simplify = FALSE)
  map_dfr(pairs, function(pair) {
    idx <- groups %in% pair
    ad <- adonis2(as.matrix(matrix[idx, ]) ~ droplevels(groups[idx]), permutations = 999, method = "euclidean")
    tibble(
      comparison = paste(pair, collapse = " vs "),
      df = ad$Df[1],
      F = ad$F[1],
      R2 = ad$R2[1],
      p = ad$`Pr(>F)`[1]
    )
  }) %>%
    mutate(p_BH = p.adjust(p, method = "BH")) %>%
    write_csv(file.path(output_dir, paste0(label, "_pairwise_permanova.csv")))
}

run_permanova_disp <- function(prepped, group_col, label) {
  groups <- factor(prepped$metadata[[group_col]])
  dist_mat <- dist(prepped$scaled_matrix, method = "euclidean")

  overall <- adonis2(dist_mat ~ groups, permutations = 999)
  overall_tbl <- tibble(
    term = rownames(overall),
    df = overall$Df,
    sumsq = overall$SumOfSqs,
    R2 = overall$R2,
    F = overall$F,
    p = overall$`Pr(>F)`
  )
  write_csv(overall_tbl, file.path(output_dir, paste0(label, "_overall_permanova.csv")))
  pairwise_permanova(prepped$scaled_matrix, groups, label)

  bd <- betadisper(dist_mat, groups)
  disp_overall <- anova(bd)
  disp_perm <- permutest(bd, permutations = 999)
  disp_tbl <- tibble(
    test = c("anova", "permutation"),
    F = c(disp_overall$`F value`[1], disp_perm$tab$F[1]),
    p = c(disp_overall$`Pr(>F)`[1], disp_perm$tab$`Pr(>F)`[1])
  )
  write_csv(disp_tbl, file.path(output_dir, paste0(label, "_overall_permdisp.csv")))

  pair_disp <- combn(levels(groups), 2, simplify = FALSE) %>%
    map_dfr(function(pair) {
      idx <- groups %in% pair
      bd_pair <- betadisper(dist(prepped$scaled_matrix[idx, ], method = "euclidean"), droplevels(groups[idx]))
      pt <- permutest(bd_pair, permutations = 999)
      tibble(
        comparison = paste(pair, collapse = " vs "),
        F = pt$tab$F[1],
        p = pt$tab$`Pr(>F)`[1]
      )
    }) %>%
    mutate(p_BH = p.adjust(p, method = "BH"))
  write_csv(pair_disp, file.path(output_dir, paste0(label, "_pairwise_permdisp.csv")))

  centroids <- prepped$scaled_matrix %>%
    mutate(group = groups) %>%
    group_by(group) %>%
    summarize(across(everything(), mean), .groups = "drop")
  centroid_dist <- as.matrix(dist(centroids %>% select(-group)))
  colnames(centroid_dist) <- centroids$group
  rownames(centroid_dist) <- centroids$group
  write_csv(as.data.frame(centroid_dist) %>% rownames_to_column("group"), file.path(output_dir, paste0(label, "_centroid_distances.csv")))
}

brown_forsythe_p <- function(y, g) {
  z <- abs(y - ave(y, g, FUN = median))
  anova(lm(z ~ g))$`Pr(>F)`[1]
}

run_univariate <- function(prepped, group_col, label) {
  groups <- factor(prepped$metadata[[group_col]])

  means <- prepped$raw_traits %>%
    mutate(group = groups) %>%
    pivot_longer(-group, names_to = "Trait", values_to = "Value") %>%
    group_by(Trait, group) %>%
    summarize(n = n(), mean = mean(Value), sd = sd(Value), se = standard_error(Value), .groups = "drop")
  write_csv(means, file.path(output_dir, paste0(label, "_univariate_means_se.csv")))

  omnibus <- map_dfr(names(prepped$transformed_traits), function(tr) {
    y <- prepped$transformed_traits[[tr]]
    fit <- lm(y ~ groups)
    a <- anova(fit)
    tibble(
      Trait = tr,
      df_group = a$Df[1],
      df_residual = a$Df[2],
      F = a$`F value`[1],
      p = a$`Pr(>F)`[1],
      eta2 = a$`Sum Sq`[1] / sum(a$`Sum Sq`),
      shapiro_residual_p = shapiro.test(residuals(fit))$p.value,
      brown_forsythe_p = brown_forsythe_p(y, groups)
    )
  }) %>%
    mutate(p_BH = p.adjust(p, method = "BH")) %>%
    left_join(prepped$transform_table, by = "Trait") %>%
    left_join(trait_labels, by = "Trait") %>%
    arrange(p_BH)
  write_csv(omnibus, file.path(output_dir, paste0(label, "_univariate_omnibus.csv")))

  pairwise <- map_dfr(names(prepped$transformed_traits), function(tr) {
    fit <- lm(prepped$transformed_traits[[tr]] ~ groups)
    th <- TukeyHSD(aov(fit))$groups
    as.data.frame(th) %>%
      rownames_to_column("comparison") %>%
      as_tibble() %>%
      transmute(
        Trait = tr,
        comparison,
        estimate_diff = diff,
        conf_low = lwr,
        conf_high = upr,
        p_Tukey = `p adj`
      )
  }) %>%
    group_by(Trait) %>%
    mutate(p_BH_within_trait = p.adjust(p_Tukey, method = "BH")) %>%
    ungroup()
  write_csv(pairwise, file.path(output_dir, paste0(label, "_univariate_pairwise.csv")))

  palette <- if (group_col == "Bommie") bommie_palette else reef_zone_palette
  group_levels <- names(palette)[names(palette) %in% unique(as.character(groups))]
  plot_traits <- names(prepped$raw_traits)
  panel_titles <- trait_labels %>%
    filter(Trait %in% plot_traits) %>%
    mutate(panel_title = paste0(letters[match(Trait, plot_traits)], ".) ", Label))

  plot_values <- prepped$raw_traits %>%
    mutate(group = factor(groups, levels = group_levels)) %>%
    pivot_longer(-group, names_to = "Trait", values_to = "Value") %>%
    left_join(panel_titles %>% select(Trait, panel_title), by = "Trait") %>%
    mutate(panel_title = factor(panel_title, levels = panel_titles$panel_title))

  plot_means <- means %>%
    mutate(group = factor(group, levels = group_levels)) %>%
    left_join(panel_titles %>% select(Trait, panel_title), by = "Trait") %>%
    mutate(panel_title = factor(panel_title, levels = panel_titles$panel_title))

  letter_df <- map_dfr(plot_traits, function(tr) {
    panel_letters(prepped$transformed_traits[[tr]], groups) %>%
      mutate(Trait = tr)
  }) %>%
    left_join(
      plot_values %>%
        group_by(Trait) %>%
        summarize(y = max(Value, na.rm = TRUE) + diff(range(Value, na.rm = TRUE)) * 0.10, .groups = "drop"),
      by = "Trait"
    ) %>%
    left_join(panel_titles %>% select(Trait, panel_title), by = "Trait") %>%
    mutate(
      group = factor(group, levels = group_levels),
      panel_title = factor(panel_title, levels = panel_titles$panel_title)
    )

  p_uni <- plot_values %>%
    ggplot(aes(group, Value, color = group)) +
    geom_jitter(width = 0.10, height = 0, size = 1.45, alpha = 0.65, show.legend = FALSE) +
    geom_errorbar(
      data = plot_means,
      aes(x = group, y = mean, ymin = mean - se, ymax = mean + se),
      inherit.aes = FALSE,
      width = 0.16,
      color = "black",
      linewidth = 0.35
    ) +
    geom_point(
      data = plot_means,
      aes(x = group, y = mean),
      inherit.aes = FALSE,
      shape = 21,
      fill = "white",
      color = "black",
      size = 1.9,
      stroke = 0.55
    ) +
    geom_text(
      data = letter_df,
      aes(x = group, y = y, label = letters),
      inherit.aes = FALSE,
      color = "black",
      fontface = "bold",
      size = 3.2
    ) +
    facet_wrap(~ panel_title, scales = "free_y", ncol = 3) +
    scale_color_manual(values = palette, breaks = group_levels) +
    scale_x_discrete(limits = group_levels) +
    labs(x = NULL, y = NULL) +
    theme_manuscript(base_size = 10) +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
      axis.line = element_blank(),
      strip.text = element_text(hjust = 0, face = "bold", size = 9),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      panel.spacing = unit(0.55, "lines")
    )

  ggsave(file.path(output_dir, paste0(label, "_univariate_means_se_manuscript.png")), p_uni, width = 9, height = 7, dpi = 300)

  p_uni_summary <- means %>%
    left_join(trait_labels, by = "Trait") %>%
    mutate(Label = factor(Label, levels = trait_labels$Label[match(primary_traits, trait_labels$Trait)])) %>%
    ggplot(aes(group, mean, color = group)) +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.15, linewidth = 0.45) +
    facet_wrap(~ Label, scales = "free_y", ncol = 3) +
    labs(x = NULL, y = "Mean +/- SE", color = NULL) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  ggsave(file.path(output_dir, paste0(label, "_univariate_means_se.png")), p_uni_summary, width = 8.5, height = 7, dpi = 300)
}

run_tradeoff_tests <- function(prepped, group_col, label) {
  groups <- factor(prepped$metadata[[group_col]])
  d <- prepped$transformed_traits %>%
    mutate(group = groups) %>%
    mutate(across(where(is.numeric), ~ as.numeric(scale(.x))))

  tooth_trait <- if ("Tooth_cm_blade" %in% names(d)) "Tooth_cm_blade" else "Mean_tooth_abundance_per_blade"
  tests <- list(
    tensile_strength_vs_height = Tensile_kg ~ Height_cm + group,
    holdfast_allocation_vs_blade_allocation = Prop_holdfast ~ Prop_blade + group
  )
  tests[[paste0(tooth_trait, "_vs_SA_DW")]] <- as.formula(paste(tooth_trait, "~ SA_DW + group"))

  res <- imap_dfr(tests, function(form, nm) {
    fit <- lm(form, data = d)
    coef_tbl <- summary(fit)$coefficients %>% as.data.frame() %>% rownames_to_column("term")
    coef_tbl %>%
      filter(term != "(Intercept)") %>%
      transmute(
        test = nm,
        term,
        estimate = Estimate,
        std_error = `Std. Error`,
        t = `t value`,
        p = `Pr(>|t|)`,
        model_r2 = summary(fit)$r.squared
      )
  }) %>%
    group_by(test) %>%
    mutate(p_BH_within_model = p.adjust(p, method = "BH")) %>%
    ungroup()

  write_csv(res, file.path(output_dir, paste0(label, "_tradeoff_tests.csv")))
}

run_workflow <- function(df, traits, group_col, label, plot_color_col = group_col, shape_col = NULL) {
  prepped <- prepare_matrix(df, traits, c("Site", "Reef_area", "Replicate", "Bommie"))
  write_csv(prepped$transform_table, file.path(output_dir, paste0(label, "_trait_transformations.csv")))
  write_csv(prepped$excluded, file.path(output_dir, paste0(label, "_excluded_incomplete_cases.csv")))

  pca_res <- run_pca(prepped, label)
  plot_pca(pca_res, plot_color_col, label, shape_col)
  run_permanova_disp(prepped, group_col, label)
  run_univariate(prepped, group_col, label)
  run_tradeoff_tests(prepped, group_col, label)

  pca_res
}

reef_zone_dat <- dat %>%
  filter(Bommie == "Top", Reef_area %in% c("Crest", "Mid", "Fringe")) %>%
  mutate(Reef_area = factor(Reef_area, levels = c("Crest", "Mid", "Fringe")))

mid_bommie_dat <- dat %>%
  filter(Reef_area == "Mid", Bommie %in% c("Top", "Bottom")) %>%
  mutate(Bommie = factor(Bommie, levels = c("Top", "Bottom")))

reef_results2_pca <- run_workflow(reef_zone_dat, results2_traits, "Reef_area", "reef_zone_results2", "Reef_area")
mid_results2_pca <- run_workflow(mid_bommie_dat, results2_traits, "Bommie", "mid_bommie_results2", "Bommie")

analysis_readme <- c(
  "Turbinaria 9 traits analysis outputs",
  "",
  "Retained traits:",
  paste(results2_traits, collapse = ", "),
  "",
  "Redundancy rule:",
  "Candidate-trait pairs with |r| >= 0.70 were flagged before PCA.",
  "SA:DW was retained over SA:V for the 9-trait PCA.",
  "Mean tooth abundance per blade was retained over tooth density per centimetre of blade for the 9-trait PCA.",
  "",
  "Comparisons:",
  "reef_zone_results2: Crest vs Mid vs Fringe using bommie-top samples only.",
  "mid_bommie_results2: Mid-reef Top vs Bottom.",
  "",
  "This folder is an added 9-trait analysis and does not replace the repository's existing scripts, figures, or logs."
)
writeLines(analysis_readme, file.path(output_dir, "README.txt"))

message("Analysis complete. Outputs written to: ", normalizePath(output_dir))
