## =============================================================================
## TURBINARIA MANUSCRIPT RESET ANALYSIS
## =============================================================================
## Purpose:
##   Rebuild the manuscript-ready Turbinaria trait analyses from Abi's original
##   Turb_traits.csv, using one clean, repeatable workflow.
##
## Inputs:
##   Turb_traits.csv in the same folder as this script.
##
## Outputs:
##   A small set of CSV result files in outputs/.
##
## Assumptions:
##   - Each row is one Turbinaria individual.
##   - Reef-zone analyses use bommie-top samples only.
##   - The known Mid02_t thickness outlier is removed before analysis.
##   - The final manuscript trait matrix has nine traits:
##       Height_cm, SA_DW, Prop_blade, Toughness_g, DW_WW, DW_H,
##       Prop_holdfast, Tensile_kg, Mean_tooth_abundance_per_blade.
##   - DW_H means total dry weight divided by thallus height.
##   - Multivariate analyses use transformed, z-scored traits and Euclidean
##     distances so the PCA/PERMANOVA/PERMDISP/SIMPER-style results agree.
## =============================================================================

## Settings ----

set.seed(1)

permutations_permanova <- 999
permutations_permdisp <- 999
permutations_simper <- 999
permutations_mantel <- 9999

reef_zone_order <- c("Crest", "Mid", "Fringe")
reef_zone_plot_order <- c("Fringe", "Mid", "Crest")
reef_zone_colors <- c("Crest" = "#E69F00", "Mid" = "#56B4E9", "Fringe" = "#009E73")
outlier_replicate <- "Mid02_t"
remove_outlier_replicate <- TRUE

required_packages <- c("tidyverse", "vegan", "MASS", "patchwork", "ggrepel")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install these packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(MASS)
  library(patchwork)
  library(ggrepel)
})

## File paths ----

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)

script_dir <- if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  if (file.exists(script_path)) {
    dirname(normalizePath(script_path, mustWork = TRUE))
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
} else if (
  requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable() &&
    nzchar(rstudioapi::getActiveDocumentContext()$path)
) {
  dirname(normalizePath(rstudioapi::getActiveDocumentContext()$path, mustWork = TRUE))
} else {
  normalizePath(getwd(), mustWork = TRUE)
}

input_csv <- file.path(script_dir, "Turb_traits.csv")
output_dir <- file.path(script_dir, "outputs")
figure_dir <- file.path(output_dir, "figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(input_csv)) {
  stop("Could not find Turb_traits.csv next to this script: ", input_csv, call. = FALSE)
}

## Helper functions ----

clean_column_names <- function(x) {
  x |>
    trimws() |>
    make.unique(sep = "_duplicate_")
}

safe_skew <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3 || stats::sd(x) == 0) {
    return(NA_real_)
  }
  mean((x - mean(x))^3) / stats::sd(x)^3
}

standard_error <- function(x) {
  stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
}

write_result <- function(x, filename) {
  readr::write_csv(x, file.path(output_dir, filename))
  invisible(x)
}

check_required_columns <- function(dat, cols) {
  missing_cols <- setdiff(cols, names(dat))
  if (length(missing_cols) > 0) {
    stop(
      "Required columns are missing from the source CSV: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

make_trait_data <- function(raw) {
  names(raw) <- clean_column_names(names(raw))

  # The original CSV has a trailing space in "DW_Blades " and a duplicated
  # DW_WW column name. clean_column_names() makes those stable.
  if (!"DW_Blades" %in% names(raw)) {
    stop("Expected a DW_Blades column after trimming column names.", call. = FALSE)
  }

  if (!"DW_WW" %in% names(raw)) {
    dw_ww_col <- grep("^DW_WW", names(raw), value = TRUE)[1]
    raw$DW_WW <- raw[[dw_ww_col]]
  }

  needed <- c(
    "Site", "Reef_area", "Replicate", "Bommie", "Height_cm",
    "Toughness_g", "Tensile_kg", "SA_DW", "DW_WW", "DW_total",
    "DW_Holdfast", "DW_Blades", "Bottom_total_teeth",
    "Middle_total_teeth", "Top_total_teeth"
  )
  check_required_columns(raw, needed)

  raw |>
    mutate(
      Reef_area = stringr::str_trim(Reef_area),
      Bommie = stringr::str_trim(Bommie),
      Replicate = stringr::str_trim(Replicate),
      DW_H = DW_total / Height_cm,
      Prop_blade = DW_Blades / DW_total,
      Prop_holdfast = DW_Holdfast / DW_total,
      Mean_tooth_abundance_per_blade = rowMeans(
        dplyr::across(c(Bottom_total_teeth, Middle_total_teeth, Top_total_teeth)),
        na.rm = TRUE
      )
    )
}

prepare_matrix <- function(dat, traits, group_cols) {
  trait_values <- dat |> dplyr::select(all_of(traits))

  transform_table <- tibble(
    Trait = traits,
    skewness_raw = purrr::map_dbl(traits, \(trait) safe_skew(trait_values[[trait]])),
    transform = dplyr::if_else(
      skewness_raw > 1 &
        purrr::map_lgl(traits, \(trait) all(trait_values[[trait]] > 0, na.rm = TRUE)),
      "log",
      "none"
    )
  )

  transformed <- trait_values
  for (i in seq_len(nrow(transform_table))) {
    trait <- transform_table$Trait[i]
    if (transform_table$transform[i] == "log") {
      transformed[[trait]] <- log(transformed[[trait]])
    }
  }

  complete_idx <- complete.cases(transformed) &
    apply(transformed, 1, \(x) all(is.finite(x)))

  list(
    metadata = dat[complete_idx, group_cols, drop = FALSE],
    raw_traits = trait_values[complete_idx, , drop = FALSE],
    transformed_traits = transformed[complete_idx, , drop = FALSE],
    scaled_matrix = as.data.frame(scale(transformed[complete_idx, , drop = FALSE])),
    transform_table = transform_table,
    excluded = dat[!complete_idx, c(group_cols, traits), drop = FALSE]
  )
}

run_pca <- function(prepped, label) {
  pca <- vegan::rda(prepped$transformed_traits, scale = TRUE)
  eig <- pca$CA$eig

  eigenvalues <- tibble(
    analysis = label,
    PC = paste0("PC", seq_along(eig)),
    eigenvalue = eig,
    variance_percent = eig / sum(eig) * 100,
    cumulative_percent = cumsum(eig / sum(eig) * 100),
    retain_kaiser = eigenvalue > 1
  )

  loadings <- vegan::scores(
    pca,
    display = "species",
    choices = seq_along(eig),
    scaling = 0
  ) |>
    as.data.frame() |>
    tibble::rownames_to_column("Trait") |>
    tidyr::pivot_longer(
      cols = starts_with("PC"),
      names_to = "PC",
      values_to = "loading"
    ) |>
    group_by(PC) |>
    mutate(contribution_percent = loading^2 / sum(loading^2) * 100) |>
    ungroup() |>
    mutate(analysis = label, .before = 1)

  scores <- vegan::scores(
    pca,
    display = "sites",
    choices = seq_along(eig),
    scaling = 0
  ) |>
    as.data.frame() |>
    bind_cols(prepped$metadata) |>
    mutate(analysis = label, .before = 1)

  list(
    pca = pca,
    eigenvalues = eigenvalues,
    loadings = loadings,
    scores = scores
  )
}

run_permanova <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])
  dist_mat <- dist(prepped$scaled_matrix, method = "euclidean")

  set.seed(1)
  res <- vegan::adonis2(dist_mat ~ groups, permutations = permutations_permanova)

  tibble(
    term = rownames(res),
    df = res$Df,
    sumsq = res$SumOfSqs,
    R2 = res$R2,
    F = res$F,
    p = res$`Pr(>F)`
  )
}

run_pairwise_permanova <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])
  pair_list <- combn(levels(groups), 2, simplify = FALSE)

  purrr::map_dfr(seq_along(pair_list), function(i) {
    pair <- pair_list[[i]]
    keep <- groups %in% pair

    set.seed(1 + i)
    res <- vegan::adonis2(
      as.matrix(prepped$scaled_matrix[keep, , drop = FALSE]) ~ droplevels(groups[keep]),
      permutations = permutations_permanova,
      method = "euclidean"
    )

    tibble(
      comparison = paste(pair, collapse = " vs "),
      df = res$Df[1],
      F = res$F[1],
      R2 = res$R2[1],
      p = res$`Pr(>F)`[1]
    )
  }) |>
    mutate(p_BH = p.adjust(p, method = "BH"))
}

run_permdisp <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])
  dist_mat <- dist(prepped$scaled_matrix, method = "euclidean")
  bd <- vegan::betadisper(dist_mat, groups)

  parametric <- anova(bd)
  set.seed(1)
  permutation <- vegan::permutest(bd, permutations = permutations_permdisp)

  overall <- tibble(
    test = c("parametric_anova", "permutation"),
    F = c(parametric$`F value`[1], permutation$tab$F[1]),
    p = c(parametric$`Pr(>F)`[1], permutation$tab$`Pr(>F)`[1])
  )

  pairwise <- combn(levels(groups), 2, simplify = FALSE) |>
    purrr::imap_dfr(function(pair, i) {
      keep <- groups %in% pair
      bd_pair <- vegan::betadisper(
        dist(prepped$scaled_matrix[keep, , drop = FALSE], method = "euclidean"),
        droplevels(groups[keep])
      )

      set.seed(1 + i)
      pt <- vegan::permutest(bd_pair, permutations = permutations_permdisp)

      tibble(
        comparison = paste(pair, collapse = " vs "),
        F = pt$tab$F[1],
        p = pt$tab$`Pr(>F)`[1]
      )
    }) |>
    mutate(p_BH = p.adjust(p, method = "BH"))

  list(overall = overall, pairwise = pairwise)
}

brown_forsythe_p <- function(y, g) {
  z <- abs(y - ave(y, g, FUN = median))
  anova(lm(z ~ g))$`Pr(>F)`[1]
}

run_univariate_anova <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])

  means <- prepped$raw_traits |>
    mutate(group = groups) |>
    pivot_longer(-group, names_to = "Trait", values_to = "Value") |>
    group_by(Trait, group) |>
    summarize(
      n = n(),
      mean = mean(Value),
      sd = sd(Value),
      se = standard_error(Value),
      .groups = "drop"
    )

  omnibus <- purrr::map_dfr(names(prepped$transformed_traits), function(trait) {
    y <- prepped$transformed_traits[[trait]]
    fit <- lm(y ~ groups)
    a <- anova(fit)

    tibble(
      Trait = trait,
      df_group = a$Df[1],
      df_residual = a$Df[2],
      F = a$`F value`[1],
      p = a$`Pr(>F)`[1],
      eta2 = a$`Sum Sq`[1] / sum(a$`Sum Sq`),
      shapiro_residual_p = shapiro.test(residuals(fit))$p.value,
      brown_forsythe_p = brown_forsythe_p(y, groups)
    )
  }) |>
    mutate(p_BH = p.adjust(p, method = "BH")) |>
    left_join(prepped$transform_table, by = "Trait") |>
    arrange(p_BH)

  pairwise <- purrr::map_dfr(names(prepped$transformed_traits), function(trait) {
    fit <- aov(prepped$transformed_traits[[trait]] ~ groups)
    TukeyHSD(fit)$groups |>
      as.data.frame() |>
      tibble::rownames_to_column("comparison") |>
      as_tibble() |>
      transmute(
        Trait = trait,
        comparison,
        estimate_diff = diff,
        conf_low = lwr,
        conf_high = upr,
        p_Tukey = `p adj`
      )
  }) |>
    group_by(Trait) |>
    mutate(p_BH_within_trait = p.adjust(p_Tukey, method = "BH")) |>
    ungroup()

  list(means = means, omnibus = omnibus, pairwise = pairwise)
}

run_euclidean_simper <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])
  trait_matrix <- as.matrix(prepped$scaled_matrix)
  pair_list <- combn(levels(groups), 2, simplify = FALSE)

  purrr::map_dfr(pair_list, function(pair) {
    pair_idx <- which(groups %in% pair)
    pair_groups <- droplevels(groups[pair_idx])
    pair_matrix <- trait_matrix[pair_idx, , drop = FALSE]

    contribution_for_groups <- function(current_groups) {
      idx_a <- which(current_groups == pair[1])
      idx_b <- which(current_groups == pair[2])
      pair_grid <- tidyr::expand_grid(a = idx_a, b = idx_b)
      colMeans((pair_matrix[pair_grid$a, , drop = FALSE] -
                  pair_matrix[pair_grid$b, , drop = FALSE])^2)
    }

    observed <- contribution_for_groups(pair_groups)

    set.seed(1)
    permuted <- replicate(
      permutations_simper,
      contribution_for_groups(sample(pair_groups)),
      simplify = "matrix"
    )

    p_values <- (colSums(t(permuted) >= rep(observed, each = permutations_simper)) + 1) /
      (permutations_simper + 1)

    total_observed <- sum(observed)

    tibble(
      comparison = paste(pair, collapse = " vs "),
      Trait = names(observed),
      average_squared_euclidean_component = as.numeric(observed),
      contribution_percent = average_squared_euclidean_component / total_observed * 100,
      p_permutation = as.numeric(p_values),
      mean_scaled_group_1 = colMeans(pair_matrix[pair_groups == pair[1], , drop = FALSE]),
      mean_scaled_group_2 = colMeans(pair_matrix[pair_groups == pair[2], , drop = FALSE])
    ) |>
      arrange(desc(contribution_percent)) |>
      group_by(comparison) |>
      mutate(
        rank = row_number(),
        cumulative_percent = cumsum(contribution_percent)
      ) |>
      ungroup() |>
      dplyr::select(
        comparison,
        rank,
        Trait,
        average_squared_euclidean_component,
        contribution_percent,
        cumulative_percent,
        p_permutation,
        mean_scaled_group_1,
        mean_scaled_group_2
      )
  })
}

run_lda <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])
  lda_dat <- prepped$scaled_matrix |>
    mutate(group = groups)

  fit <- MASS::lda(group ~ ., data = lda_dat)
  pred <- predict(fit)
  cv_pred <- MASS::lda(group ~ ., data = lda_dat, CV = TRUE)

  predictions <- tibble(
    Replicate = prepped$metadata$Replicate,
    observed_group = groups,
    predicted_group = pred$class
  ) |>
    bind_cols(as_tibble(pred$posterior, .name_repair = "unique")) |>
    mutate(correct = observed_group == predicted_group)

  cv_predictions <- tibble(
    Replicate = prepped$metadata$Replicate,
    observed_group = groups,
    predicted_group = cv_pred$class
  ) |>
    bind_cols(as_tibble(cv_pred$posterior, .name_repair = "unique")) |>
    mutate(correct = observed_group == predicted_group)

  confusion <- table(
    observed = predictions$observed_group,
    predicted = predictions$predicted_group
  ) |>
    as.data.frame() |>
    as_tibble()

  cv_confusion <- table(
    observed = cv_predictions$observed_group,
    predicted = cv_predictions$predicted_group
  ) |>
    as.data.frame() |>
    as_tibble()

  accuracy <- tibble(
    method = "resubstitution",
    n = nrow(predictions),
    correct = sum(predictions$correct),
    accuracy = mean(predictions$correct)
  )

  cv_accuracy <- tibble(
    method = "leave_one_out_cross_validation",
    n = nrow(cv_predictions),
    correct = sum(cv_predictions$correct),
    accuracy = mean(cv_predictions$correct)
  )

  scaling <- as.data.frame(fit$scaling) |>
    tibble::rownames_to_column("Trait")

  scores <- as.data.frame(pred$x) |>
    bind_cols(prepped$metadata)

  list(
    fit = fit,
    predictions = predictions,
    cv_predictions = cv_predictions,
    confusion = confusion,
    cv_confusion = cv_confusion,
    accuracy = accuracy,
    cv_accuracy = cv_accuracy,
    scaling = scaling,
    scores = scores
  )
}

run_mantel_tests <- function(prepped, group_col) {
  groups <- factor(prepped$metadata[[group_col]])
  traits <- colnames(prepped$transformed_traits)
  group_levels <- levels(groups)

  cor_mats <- purrr::map(
    group_levels,
    \(group_name) cor(
      prepped$transformed_traits[groups == group_name, traits, drop = FALSE],
      method = "pearson"
    )
  )
  names(cor_mats) <- group_levels

  trait_pairs <- combn(traits, 2, simplify = FALSE)

  within_zone_correlations <- purrr::map_dfr(group_levels, function(group_name) {
    cor_mat <- cor_mats[[group_name]]
    purrr::map_dfr(trait_pairs, function(pair) {
      tibble(
        reef_zone = group_name,
        Trait_1 = pair[1],
        Trait_2 = pair[2],
        r = cor_mat[pair[1], pair[2]]
      )
    })
  })

  mantel <- combn(group_levels, 2, simplify = FALSE) |>
    purrr::imap_dfr(function(pair, i) {
      set.seed(1 + i)
      res <- vegan::mantel(
        as.dist(1 - cor_mats[[pair[1]]]),
        as.dist(1 - cor_mats[[pair[2]]]),
        method = "pearson",
        permutations = permutations_mantel
      )

      tibble(
        comparison = paste(pair, collapse = " vs "),
        method = "Pearson Mantel on 1 - trait correlation matrices",
        permutations = permutations_mantel,
        mantel_r = as.numeric(res$statistic),
        p = res$signif
      )
    })

  list(
    within_zone_correlations = within_zone_correlations,
    mantel = mantel
  )
}

save_figure <- function(plot, filename, width, height) {
  png_path <- file.path(figure_dir, paste0(filename, ".png"))
  pdf_path <- file.path(figure_dir, paste0(filename, ".pdf"))

  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = 300, bg = "white")
  ggplot2::ggsave(pdf_path, plot, width = width, height = height, bg = "white")

  invisible(plot)
}

theme_manuscript <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black", face = "bold"),
      axis.line = element_line(color = "black", linewidth = 0.35),
      axis.ticks = element_line(color = "black", linewidth = 0.3),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.key = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

add_trait_labels <- function(dat) {
  dat |>
    left_join(trait_labels, by = "Trait") |>
    mutate(
      Label = if_else(is.na(Label), Trait, Label),
      Short_Label = if_else(is.na(Short_Label), Label, Short_Label),
      Figure_Label = if_else(is.na(Figure_Label), Label, Figure_Label),
      Units = if_else(is.na(Units), "", Units)
    )
}

plot_pca_figure <- function(
    pca_res,
    filename,
    title,
    color_col = "Reef_area",
    show_hulls = FALSE,
    save_plot = TRUE) {
  metadata <- pca_res$scores |>
    dplyr::select(-analysis, -matches("^PC[0-9]+$"))

  site_scores <- vegan::scores(
    pca_res$pca,
    display = "sites",
    choices = c(1, 2),
    scaling = 2
  ) |>
    as.data.frame() |>
    bind_cols(metadata)

  arrows <- vegan::scores(
    pca_res$pca,
    display = "species",
    choices = c(1, 2),
    scaling = 2
  ) |>
    as.data.frame() |>
    tibble::rownames_to_column("Trait") |>
    add_trait_labels()

  arrow_scale <- 0.75 * min(
    diff(range(site_scores$PC1)) / diff(range(arrows$PC1)),
    diff(range(site_scores$PC2)) / diff(range(arrows$PC2))
  )

  arrows <- arrows |>
    mutate(
      arrow_x = PC1 * arrow_scale,
      arrow_y = PC2 * arrow_scale,
      label_x = arrow_x * 1.10,
      label_y = arrow_y * 1.10
    )

  pc1 <- pca_res$eigenvalues$variance_percent[1]
  pc2 <- pca_res$eigenvalues$variance_percent[2]

  p <- ggplot(site_scores, aes(PC1, PC2))

  if (show_hulls && length(unique(site_scores[[color_col]])) > 1) {
    hulls <- site_scores |>
      mutate(group_value = .data[[color_col]]) |>
      group_by(group_value) |>
      slice(chull(PC1, PC2)) |>
      ungroup()

    p <- p +
      geom_polygon(
        data = hulls,
        aes(fill = group_value, group = group_value),
        alpha = 0.12,
        color = "grey35",
        linewidth = 0.35
      )
  }

  p <- p +
    geom_hline(yintercept = 0, color = "grey72", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey72", linewidth = 0.3) +
    geom_point(aes(color = .data[[color_col]]), size = 1.8, alpha = 0.82) +
    geom_segment(
      data = arrows,
      aes(x = 0, y = 0, xend = arrow_x, yend = arrow_y),
      inherit.aes = FALSE,
      arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
      color = "grey20",
      linewidth = 0.35
    ) +
    ggrepel::geom_text_repel(
      data = arrows,
      aes(x = label_x, y = label_y, label = Figure_Label),
      inherit.aes = FALSE,
      size = 2.35,
      fontface = "bold",
      color = "grey10",
      segment.color = NA,
      max.overlaps = Inf,
      seed = 1,
      box.padding = 0.12,
      point.padding = 0.05
    ) +
    scale_color_manual(values = reef_zone_colors, breaks = reef_zone_plot_order, drop = FALSE) +
    scale_fill_manual(values = reef_zone_colors, drop = FALSE, guide = "none") +
    coord_equal(clip = "off") +
    labs(
      title = title,
      x = sprintf("PC1 (%.1f%%)", pc1),
      y = sprintf("PC2 (%.1f%%)", pc2),
      color = "Reef zone"
    ) +
    theme_manuscript(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.margin = margin(8, 42, 8, 42)
    )

  if (save_plot) {
    save_figure(p, filename, width = 7, height = 5.6)
  }

  p
}

plot_pca_contributions <- function(pca_res, filename, title, save_plot = TRUE) {
  n_traits <- length(unique(pca_res$loadings$Trait))

  plot_dat <- pca_res$loadings |>
    filter(PC %in% c("PC1", "PC2", "PC3")) |>
    left_join(pca_res$eigenvalues |> dplyr::select(PC, variance_percent), by = "PC") |>
    add_trait_labels() |>
    mutate(
      PC_label = sprintf("%s (%.1f%%)", PC, variance_percent),
      Label_axis = paste(Figure_Label, PC_label, sep = "___")
    ) |>
    group_by(PC_label) |>
    mutate(Label_axis = forcats::fct_reorder(Label_axis, contribution_percent, .desc = TRUE)) |>
    ungroup()

  p <- ggplot(plot_dat, aes(Label_axis, contribution_percent)) +
    geom_col(fill = "grey40", width = 0.72) +
    geom_hline(
      yintercept = 100 / n_traits,
      linetype = "dashed",
      color = "#B2182B",
      linewidth = 0.35
    ) +
    facet_wrap(~ PC_label, nrow = 1, scales = "free_x") +
    scale_x_discrete(labels = \(x) sub("___.*$", "", x)) +
    labs(
      title = title,
      subtitle = sprintf("Dashed line = null expectation (100/%d = %.1f%%)", n_traits, 100 / n_traits),
      x = NULL,
      y = "Contribution (%)"
    ) +
    theme_manuscript(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
      plot.subtitle = element_text(color = "grey30", size = 8.5),
      plot.margin = margin(7, 7, 26, 7)
    )

  if (save_plot) {
    save_figure(p, filename, width = 9, height = 4.5)
  }

  p
}

plot_global_pca_combo <- function(pca_res, filename) {
  pca_plot <- plot_pca_figure(
    pca_res,
    filename = paste0(filename, "_ordination_only"),
    title = "",
    show_hulls = FALSE,
    save_plot = FALSE
  ) +
    theme(plot.title = element_blank())

  contrib_plot <- plot_pca_contributions(
    pca_res,
    filename = paste0(filename, "_contributions_only"),
    title = "Trait contributions to PCA axes",
    save_plot = FALSE
  )

  combined <- pca_plot / contrib_plot +
    patchwork::plot_layout(heights = c(1.45, 1))

  save_figure(combined, filename, width = 9.4, height = 10.2)

  combined
}

plot_within_zone_pca_combo <- function(within_zone_pca, filename) {
  within_zone_pca <- within_zone_pca[
    match(reef_zone_plot_order, purrr::map_chr(within_zone_pca, "zone"))
  ]

  make_contrib <- function(pca_res, zone_name) {
    plot_dat <- pca_res$loadings |>
      filter(PC %in% c("PC1", "PC2", "PC3")) |>
      left_join(pca_res$eigenvalues |> dplyr::select(PC, variance_percent), by = "PC") |>
      add_trait_labels() |>
      mutate(
        PC_label = sprintf("%s (%.1f%%)", PC, variance_percent),
        Label_axis = paste(Figure_Label, PC_label, sep = "___")
      ) |>
      group_by(PC_label) |>
      mutate(Label_axis = forcats::fct_reorder(Label_axis, contribution_percent, .desc = TRUE)) |>
      ungroup()

    ggplot(plot_dat, aes(Label_axis, contribution_percent)) +
      geom_col(fill = reef_zone_colors[[zone_name]], width = 0.72, alpha = 0.78) +
      geom_hline(
        yintercept = 100 / length(unique(plot_dat$Trait)),
        linetype = "dashed",
        color = "#B2182B",
        linewidth = 0.3,
        alpha = 0.7
      ) +
      facet_wrap(~ PC_label, nrow = 1, scales = "free_x") +
      scale_x_discrete(labels = \(x) sub("___.*$", "", x)) +
      labs(x = NULL, y = "Contribution (%)") +
      theme_manuscript(base_size = 8.5) +
      theme(
        axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 6.2),
        strip.text = element_text(size = 8),
        legend.position = "none",
        plot.margin = margin(2, 4, 2, 4)
      )
  }

  rows <- purrr::map(within_zone_pca, function(x) {
    pca_plot <- plot_pca_figure(
      x$pca,
      filename = paste0("unused_", tolower(x$zone)),
      title = x$zone,
      show_hulls = FALSE,
      save_plot = FALSE
    ) +
      theme(
        legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0),
        plot.margin = margin(2, 10, 2, 4)
      )

    pca_plot + make_contrib(x$pca, x$zone) +
      patchwork::plot_layout(widths = c(1, 1.25))
  })

  combined <- rows[[1]] / rows[[2]] / rows[[3]] +
    patchwork::plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold"))

  save_figure(combined, filename, width = 10.2, height = 10.8)

  combined
}

plot_within_zone_stacked_contributions <- function(within_zone_loadings, within_zone_eigenvalues, filename) {
  trait_colors <- c(
    "Height_cm" = "#5F5F5A",
    "SA_DW" = "#9E3B20",
    "Prop_blade" = "#2F6DAA",
    "Toughness_g" = "#5C50B5",
    "DW_WW" = "#9C2F62",
    "DW_H" = "#3D741E",
    "Prop_holdfast" = "#28795E",
    "Tensile_kg" = "#A82434",
    "Mean_tooth_abundance_per_blade" = "#915812"
  )

  plot_dat <- within_zone_loadings |>
    filter(PC %in% c("PC1", "PC2", "PC3")) |>
    left_join(
      within_zone_eigenvalues |> dplyr::select(analysis, PC, variance_percent),
      by = c("analysis", "PC")
    ) |>
    add_trait_labels() |>
    mutate(
      Reef_area = str_to_title(str_remove_all(analysis, "within_zone_|_pca")),
      Reef_area = factor(Reef_area, levels = reef_zone_plot_order),
      PC = factor(PC, levels = c("PC1", "PC2", "PC3")),
      axis_label = paste0(Reef_area, "\n", PC, " ", sprintf("%.1f%%", variance_percent)),
      axis_label = factor(axis_label, levels = unique(axis_label[order(Reef_area, PC)]))
    )

  p <- ggplot(plot_dat, aes(axis_label, contribution_percent, fill = Trait)) +
    geom_col(width = 0.72) +
    scale_fill_manual(
      values = trait_colors,
      breaks = traits_final,
      labels = trait_labels$Figure_Label[match(traits_final, trait_labels$Trait)]
    ) +
    labs(x = NULL, y = "Contribution (%)", fill = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "top",
      legend.justification = "left",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 40, hjust = 1, color = "grey35"),
      axis.title.y = element_text(color = "grey35"),
      plot.margin = margin(12, 12, 12, 12)
    )

  save_figure(p, filename, width = 8.8, height = 5.6)
}

panel_letters <- function(y, groups) {
  groups <- factor(groups)
  group_means <- tapply(y, groups, mean, na.rm = TRUE)
  ordered_groups <- names(sort(group_means))

  assign_letters <- function(sig_mat) {
    letters_out <- setNames(rep("", length(ordered_groups)), ordered_groups)
    letter_sets <- list()

    for (group_name in ordered_groups) {
      placed <- FALSE
      for (i in seq_along(letter_sets)) {
        can_share <- all(!sig_mat[group_name, letter_sets[[i]]])
        if (can_share) {
          letter_sets[[i]] <- c(letter_sets[[i]], group_name)
          letters_out[group_name] <- paste0(letters_out[group_name], letters[i])
          placed <- TRUE
          break
        }
      }
      if (!placed) {
        letter_sets[[length(letter_sets) + 1]] <- group_name
        letters_out[group_name] <- letters[length(letter_sets)]
      }
    }

    tibble(group = names(letters_out), letters = unname(letters_out))
  }

  tukey_p <- TukeyHSD(aov(y ~ groups))$groups[, "p adj"]
  sig_mat <- matrix(
    FALSE,
    nrow = nlevels(groups),
    ncol = nlevels(groups),
    dimnames = list(levels(groups), levels(groups))
  )

  for (comparison in names(tukey_p)) {
    pair <- strsplit(comparison, "-", fixed = TRUE)[[1]]
    if (length(pair) == 2 && is.finite(tukey_p[[comparison]]) && tukey_p[[comparison]] < 0.05) {
      sig_mat[pair[1], pair[2]] <- TRUE
      sig_mat[pair[2], pair[1]] <- TRUE
    }
  }

  assign_letters(sig_mat)
}

plot_univariate_figure <- function(prepped, univariate_res, filename) {
  groups <- factor(prepped$metadata$Reef_area, levels = reef_zone_plot_order)

  panel_titles <- trait_labels |>
    filter(Trait %in% names(prepped$raw_traits)) |>
    mutate(panel_title = paste0(letters[match(Trait, names(prepped$raw_traits))], ".) ", Label))

  raw_long <- prepped$raw_traits |>
    mutate(group = groups) |>
    pivot_longer(-group, names_to = "Trait", values_to = "Value") |>
    left_join(panel_titles |> dplyr::select(Trait, panel_title), by = "Trait") |>
    mutate(panel_title = factor(panel_title, levels = panel_titles$panel_title))

  means <- univariate_res$means |>
    mutate(group = factor(group, levels = reef_zone_plot_order)) |>
    left_join(panel_titles |> dplyr::select(Trait, panel_title), by = "Trait") |>
    mutate(panel_title = factor(panel_title, levels = panel_titles$panel_title))

  letters_dat <- purrr::map_dfr(names(prepped$transformed_traits), function(trait) {
    panel_letters(prepped$transformed_traits[[trait]], groups) |>
      mutate(Trait = trait)
  }) |>
    left_join(
      raw_long |>
        group_by(Trait) |>
        summarize(
          y = max(Value, na.rm = TRUE) + 0.10 * diff(range(Value, na.rm = TRUE)),
          .groups = "drop"
        ),
      by = "Trait"
    ) |>
    left_join(panel_titles |> dplyr::select(Trait, panel_title), by = "Trait") |>
    mutate(
      group = factor(group, levels = reef_zone_plot_order),
      panel_title = factor(panel_title, levels = panel_titles$panel_title)
    )

  p <- ggplot(raw_long, aes(group, Value, color = group)) +
    geom_jitter(width = 0.10, height = 0, size = 1.35, alpha = 0.62, show.legend = FALSE) +
    geom_errorbar(
      data = means,
      aes(y = mean, ymin = mean - se, ymax = mean + se),
      width = 0.14,
      color = "grey15",
      linewidth = 0.32
    ) +
    geom_point(
      data = means,
      aes(y = mean),
      shape = 21,
      fill = "white",
      color = "grey15",
      size = 1.8,
      stroke = 0.5
    ) +
    geom_text(
      data = letters_dat,
      aes(y = y, label = letters),
      color = "black",
      fontface = "bold",
      size = 3,
      show.legend = FALSE
    ) +
    facet_wrap(~ panel_title, scales = "free_y", ncol = 3) +
    scale_color_manual(values = reef_zone_colors, breaks = reef_zone_plot_order, drop = FALSE) +
    scale_x_discrete(limits = reef_zone_plot_order) +
    labs(title = "Univariate Analyses for Global Zone Coverage", x = NULL, y = NULL) +
    theme_manuscript(base_size = 10) +
    theme(
      legend.position = "none",
      panel.border = element_rect(color = "grey45", fill = NA, linewidth = 0.32),
      axis.line = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 8),
      strip.text = element_text(hjust = 0, size = 8.6),
      panel.spacing = unit(0.75, "lines"),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
      plot.margin = margin(24, 14, 14, 14)
    )

  save_figure(p, filename, width = 9, height = 7)
}

plot_permdisp_figure <- function(prepped, filename) {
  groups <- factor(prepped$metadata$Reef_area, levels = reef_zone_order)
  bd <- vegan::betadisper(dist(prepped$scaled_matrix, method = "euclidean"), groups)

  plot_dat <- tibble(
    Reef_area = groups,
    distance_to_centroid = bd$distances
  )

  p <- ggplot(plot_dat, aes(Reef_area, distance_to_centroid, color = Reef_area)) +
    geom_boxplot(width = 0.52, outlier.shape = NA, linewidth = 0.35) +
    geom_jitter(width = 0.10, size = 1.7, alpha = 0.70, show.legend = FALSE) +
    scale_color_manual(values = reef_zone_colors, drop = FALSE) +
    labs(
      title = "PERMDISP distances to reef-zone centroids",
      x = NULL,
      y = "Distance to centroid"
    ) +
    theme_manuscript(base_size = 10) +
    theme(legend.position = "none")

  save_figure(p, filename, width = 5.2, height = 4.2)
}

plot_simper_figure <- function(simper_res, filename) {
  plot_dat <- simper_res |>
    add_trait_labels() |>
    mutate(
      comparison_label = recode(comparison, "Mid vs Fringe" = "Fringe vs Mid"),
      significant = p_permutation < 0.05
    ) |>
    arrange(comparison_label, rank) |>
    mutate(
      trait_rank_label = factor(
        paste(Figure_Label, comparison_label, sep = "___"),
        levels = paste(Figure_Label, comparison_label, sep = "___")
      )
    )

  p <- ggplot(plot_dat, aes(trait_rank_label, contribution_percent, fill = significant)) +
    geom_col(width = 0.74) +
    geom_hline(
      yintercept = 100 / length(unique(plot_dat$Trait)),
      linetype = "dashed",
      color = "grey25",
      linewidth = 0.35
    ) +
    facet_grid(. ~ comparison_label, scales = "free_x", space = "free_x") +
    scale_x_discrete(labels = \(x) sub("___.*$", "", x)) +
    scale_fill_manual(
      values = c("FALSE" = "grey60", "TRUE" = "#B22222"),
      labels = c("FALSE" = "n.s.", "TRUE" = "p < 0.05")
    ) +
    labs(
      title = "SIMPER: trait contributions to between-zone dissimilarity",
      subtitle = sprintf(
        "Dashed line = null expectation (100/%d traits = %.1f%%). Permutation test per trait, %d perms.",
        length(unique(plot_dat$Trait)),
        100 / length(unique(plot_dat$Trait)),
        permutations_simper
      ),
      x = NULL,
      y = "Contribution to dissimilarity (%)",
      fill = NULL
    ) +
    theme_manuscript(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
      legend.position = "bottom",
      plot.subtitle = element_text(color = "grey25", size = 9),
      plot.margin = margin(12, 12, 12, 12)
    )

  save_figure(p, filename, width = 9.4, height = 7.4)
}

plot_lda_figure <- function(lda_res, filename) {
  lda_var <- lda_res$fit$svd^2 / sum(lda_res$fit$svd^2) * 100
  plot_dat <- lda_res$scores |>
    mutate(Reef_area = factor(Reef_area, levels = reef_zone_plot_order))

  p <- ggplot(plot_dat, aes(LD1, LD2, color = Reef_area)) +
    geom_hline(yintercept = 0, color = "grey72", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey72", linewidth = 0.3) +
    stat_ellipse(level = 0.68, linewidth = 0.45, show.legend = FALSE) +
    geom_point(size = 2.2, alpha = 0.78) +
    scale_color_manual(values = reef_zone_colors, breaks = reef_zone_plot_order, drop = FALSE) +
    labs(
      title = "LDA: trait combinations that best separate reef zones",
      x = sprintf("LD1 (%.1f%% of between-group variance)", lda_var[1]),
      y = sprintf("LD2 (%.1f%% of between-group variance)", lda_var[2])
    ) +
    theme_manuscript(base_size = 10) +
    theme(
      plot.title = element_text(face = "plain", hjust = 0, size = 13),
      axis.title = element_text(face = "plain", size = 10.5),
      axis.text = element_text(size = 9),
      legend.text = element_text(size = 10)
    )

  save_figure(p, filename, width = 7.0, height = 5.8)
}

plot_mantel_figures <- function(mantel_res) {
  mantel_plot <- mantel_res$mantel |>
    mutate(comparison = factor(comparison, levels = comparison[order(mantel_r)])) |>
    ggplot(aes(mantel_r, comparison)) +
    geom_col(fill = "grey40", width = 0.62) +
    geom_text(
      aes(label = paste0("r = ", sprintf("%.3f", mantel_r), ", P = ", sprintf("%.3f", p))),
      hjust = -0.05,
      size = 3
    ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
    coord_cartesian(clip = "off") +
    labs(
      title = "Mantel tests of trait-correlation structure",
      x = "Mantel r",
      y = NULL
    ) +
    theme_manuscript(base_size = 10) +
    theme(plot.margin = margin(7, 24, 7, 7))

  save_figure(mantel_plot, "09_mantel_trait_correlation_tests", width = 6.8, height = 3.6)

  cor_plot <- mantel_res$within_zone_correlations |>
    left_join(
      trait_labels |> transmute(Trait_1 = Trait, Label_1 = Label),
      by = "Trait_1"
    ) |>
    left_join(
      trait_labels |> transmute(Trait_2 = Trait, Label_2 = Label),
      by = "Trait_2"
    ) |>
    mutate(
      Label_1 = factor(Label_1, levels = trait_labels$Label),
      Label_2 = factor(Label_2, levels = rev(trait_labels$Label)),
      reef_zone = factor(reef_zone, levels = reef_zone_order)
    ) |>
    ggplot(aes(Label_1, Label_2, fill = r)) +
    geom_tile(color = "white", linewidth = 0.25) +
    facet_wrap(~ reef_zone, nrow = 1) +
    scale_fill_gradient2(
      limits = c(-1, 1),
      low = "#33658A",
      mid = "white",
      high = "#D95D39"
    ) +
    coord_equal() +
    labs(
      title = "Within-zone trait correlations",
      x = NULL,
      y = NULL,
      fill = "r"
    ) +
    theme_manuscript(base_size = 9) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      axis.text.y = element_text(size = 7),
      legend.position = "bottom"
    )

  save_figure(cor_plot, "09_within_zone_trait_correlations", width = 10, height = 4.5)
}

## Import and clean data ----

raw <- readr::read_csv(input_csv, show_col_types = FALSE, name_repair = "minimal")
names(raw) <- clean_column_names(names(raw))

dat_all <- make_trait_data(raw)

dat_no_outlier <- if (remove_outlier_replicate) {
  dat_all |>
    filter(Replicate != outlier_replicate)
} else {
  dat_all
}

reef_dat <- dat_no_outlier |>
  filter(Bommie == "Top", Reef_area %in% reef_zone_order) |>
  mutate(Reef_area = factor(Reef_area, levels = reef_zone_order))

traits_final <- c(
  "Height_cm",
  "SA_DW",
  "Prop_blade",
  "Toughness_g",
  "DW_WW",
  "DW_H",
  "Prop_holdfast",
  "Tensile_kg",
  "Mean_tooth_abundance_per_blade"
)

trait_labels <- tibble::tribble(
  ~Trait, ~Label, ~Short_Label, ~Figure_Label, ~Units,
  "Height_cm", "Height", "Height", "Height (cm)", "cm",
  "SA_DW", "SA:DW", "SA:DW", "SA:DW (cm2/g)", "cm2/g",
  "Prop_blade", "Proportional blade biomass", "Prop. blades", "Blade biomass (proportion)", "proportion",
  "Toughness_g", "Toughness", "Toughness", "Toughness (g)", "g",
  "DW_WW", "DW:WW", "DW:WW", "DW:WW (g/g)", "g/g",
  "DW_H", "DW:H", "DW:H", "DW:H (g/cm)", "g/cm",
  "Prop_holdfast", "Proportional holdfast biomass", "Prop. holdfast", "Holdfast biomass (proportion)", "proportion",
  "Tensile_kg", "Tensile strength", "Tensile strength", "Tensile strength (kg)", "kg",
  "Mean_tooth_abundance_per_blade", "Mean tooth abundance per blade", "Mean teeth/blade", "Mean teeth/blade", "teeth/blade"
)

check_required_columns(reef_dat, traits_final)

prepped <- prepare_matrix(
  reef_dat,
  traits_final,
  c("Site", "Reef_area", "Replicate", "Bommie")
)

## Bookkeeping outputs ----

sample_counts <- bind_rows(
  tibble(stage = "Original CSV rows", n = nrow(dat_all)),
  tibble(
    stage = if (remove_outlier_replicate) {
      paste0("After removing ", outlier_replicate)
    } else {
      paste0("Outlier retained; ", outlier_replicate, " not removed")
    },
    n = nrow(dat_no_outlier)
  ),
  tibble(stage = "Bommie-top reef-zone rows", n = nrow(reef_dat)),
  tibble(stage = "Complete-case rows in final nine-trait matrix", n = nrow(prepped$scaled_matrix))
)

zone_counts <- prepped$metadata |>
  count(Reef_area, name = "n_complete")

write_result(sample_counts, "00_sample_counts.csv")
write_result(zone_counts, "00_zone_counts_complete_cases.csv")
write_result(trait_labels, "00_trait_labels.csv")
write_result(
  tibble(
    setting = c(
      "source_csv",
      "remove_outlier_replicate",
      "outlier_replicate",
      "permanova_permutations",
      "permdisp_permutations",
      "simper_permutations",
      "mantel_permutations"
    ),
    value = c(
      input_csv,
      as.character(remove_outlier_replicate),
      outlier_replicate,
      as.character(permutations_permanova),
      as.character(permutations_permdisp),
      as.character(permutations_simper),
      as.character(permutations_mantel)
    )
  ),
  "00_method_settings.csv"
)
write_result(prepped$transform_table, "00_trait_transformations.csv")
write_result(prepped$excluded, "00_excluded_incomplete_cases.csv")
write_result(
  bind_cols(prepped$metadata, prepped$raw_traits),
  "00_cleaned_final_trait_dataset.csv"
)

## 1. Global PCA ----

global_pca <- run_pca(prepped, "global_reef_zone_pca")

write_result(global_pca$eigenvalues, "01_global_pca_eigenvalues.csv")
write_result(global_pca$loadings, "01_global_pca_loadings_contributions.csv")
write_result(global_pca$scores, "01_global_pca_scores.csv")

plot_global_pca_combo(global_pca, "01_global_pca_biplot_with_contributions")

## 2. PERMANOVA ----

permanova <- run_permanova(prepped, "Reef_area")
write_result(permanova, "02_permanova.csv")

## 3. PERMDISP ----

permdisp <- run_permdisp(prepped, "Reef_area")
write_result(permdisp$overall, "03_permdisp.csv")
write_result(permdisp$pairwise, "03_pairwise_permdisp.csv")

plot_permdisp_figure(prepped, "03_permdisp_distances_to_centroid")

## 4. Pairwise PERMANOVA ----

pairwise_permanova <- run_pairwise_permanova(prepped, "Reef_area")
write_result(pairwise_permanova, "04_pairwise_permanova.csv")

## 5. Individual PCA per zone ----

within_zone_pca <- purrr::map(reef_zone_order, function(zone_name) {
  zone_dat <- dat_no_outlier |>
    filter(Bommie == "Top", Reef_area == zone_name) |>
    mutate(Reef_area = factor(Reef_area, levels = zone_name))

  zone_prepped <- prepare_matrix(
    zone_dat,
    traits_final,
    c("Site", "Reef_area", "Replicate", "Bommie")
  )

  zone_pca <- run_pca(zone_prepped, paste0("within_zone_", tolower(zone_name), "_pca"))

  list(
    zone = zone_name,
    prepped = zone_prepped,
    pca = zone_pca
  )
})

within_zone_summary <- purrr::map_dfr(within_zone_pca, function(x) {
  eig <- x$pca$eigenvalues
  tibble(
    Reef_area = x$zone,
    n = nrow(x$prepped$scaled_matrix),
    PC1_percent = eig$variance_percent[1],
    PC2_percent = eig$variance_percent[2],
    PC3_percent = eig$variance_percent[3],
    retained_kaiser = paste(eig$PC[eig$retain_kaiser], collapse = "; ")
  )
})

within_zone_eigenvalues <- purrr::map_dfr(within_zone_pca, \(x) x$pca$eigenvalues)
within_zone_loadings <- purrr::map_dfr(within_zone_pca, \(x) x$pca$loadings)
within_zone_scores <- purrr::map_dfr(within_zone_pca, \(x) x$pca$scores)

write_result(within_zone_summary, "05_within_zone_pca_summary.csv")
write_result(within_zone_eigenvalues, "05_within_zone_pca_eigenvalues.csv")
write_result(within_zone_loadings, "05_within_zone_pca_loadings_contributions.csv")
write_result(within_zone_scores, "05_within_zone_pca_scores.csv")

plot_within_zone_pca_combo(within_zone_pca, "05_within_zone_pca_biplots_with_contributions")
plot_within_zone_stacked_contributions(
  within_zone_loadings,
  within_zone_eigenvalues,
  "05_within_zone_pca_stacked_trait_contributions"
)

## 6. Univariate ANOVA ----

univariate <- run_univariate_anova(prepped, "Reef_area")

write_result(univariate$means, "06_univariate_trait_means_se.csv")
write_result(univariate$omnibus, "06_univariate_anova.csv")
write_result(univariate$pairwise, "06_univariate_tukey_pairwise.csv")

plot_univariate_figure(prepped, univariate, "06_univariate_trait_means_se")

## 7. SIMPER-style Euclidean decomposition ----

simper <- run_euclidean_simper(prepped, "Reef_area")
write_result(simper, "07_euclidean_simper_style.csv")

plot_simper_figure(simper, "07_euclidean_simper_style_top_traits")

## 8. LDA ----

lda_res <- run_lda(prepped, "Reef_area")

write_result(lda_res$accuracy, "08_lda_accuracy.csv")
write_result(lda_res$confusion, "08_lda_confusion_matrix.csv")
write_result(lda_res$cv_accuracy, "08_lda_leave_one_out_cv_accuracy.csv")
write_result(lda_res$cv_confusion, "08_lda_leave_one_out_cv_confusion_matrix.csv")
write_result(lda_res$scaling, "08_lda_scaling.csv")
write_result(lda_res$scores, "08_lda_scores.csv")
write_result(lda_res$predictions, "08_lda_predictions_resubstitution.csv")
write_result(lda_res$cv_predictions, "08_lda_predictions_leave_one_out_cv.csv")

plot_lda_figure(lda_res, "08_lda_scores")

## 9. Mantel tests ----

mantel_res <- run_mantel_tests(prepped, "Reef_area")

write_result(mantel_res$within_zone_correlations, "09_within_zone_trait_correlations.csv")
write_result(mantel_res$mantel, "09_mantel_trait_correlation_tests.csv")

plot_mantel_figures(mantel_res)

## Final console summary ----

sink(file.path(output_dir, "00_run_summary.txt"))

cat("TURBINARIA MANUSCRIPT RESET ANALYSIS\n")
cat("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "Pacific/Tahiti"), "\n\n")

cat("Input CSV:\n", input_csv, "\n\n", sep = "")

cat("Package versions:\n")
for (pkg in required_packages) {
  cat("  ", pkg, ": ", as.character(utils::packageVersion(pkg)), "\n", sep = "")
}
cat("\n")

cat("Sample counts:\n")
print(sample_counts)
cat("\nMethod settings:\n")
cat("  remove_outlier_replicate: ", remove_outlier_replicate, "\n", sep = "")
cat("  outlier_replicate: ", outlier_replicate, "\n", sep = "")
cat("\nComplete-case zone counts:\n")
print(zone_counts)
cat("\nTrait transformations:\n")
print(prepped$transform_table)

cat("\nGlobal PCA eigenvalues:\n")
print(global_pca$eigenvalues)

cat("\nPERMANOVA:\n")
print(permanova)

cat("\nPERMDISP:\n")
print(permdisp$overall)

cat("\nPairwise PERMANOVA:\n")
print(pairwise_permanova)

cat("\nWithin-zone PCA summary:\n")
print(within_zone_summary)

cat("\nUnivariate ANOVA:\n")
print(univariate$omnibus)

cat("\nTop SIMPER-style contributors by pair:\n")
print(simper |> group_by(comparison) |> slice_head(n = 3) |> ungroup())

cat("\nLDA resubstitution accuracy:\n")
print(lda_res$accuracy)
cat("\nLDA confusion matrix:\n")
print(lda_res$confusion)
cat("\nLDA leave-one-out cross-validated accuracy:\n")
print(lda_res$cv_accuracy)
cat("\nLDA leave-one-out cross-validated confusion matrix:\n")
print(lda_res$cv_confusion)

cat("\nMantel tests on trait-correlation matrices:\n")
print(mantel_res$mantel)

sink()

message("Analysis complete. Outputs written to: ", output_dir)
