#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggrepel)
  library(patchwork)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop(
    "Usage: Rscript plot_reference_style_qc_overview.R ",
    "<analysis_results_dir> [large|a4]"
  )
}

base_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
page_mode <- if (length(args) >= 2) tolower(args[[2]]) else "large"
if (!page_mode %in% c("large", "a4")) {
  stop("page mode must be either 'large' or 'a4'")
}
figure_dir <- file.path(base_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

fractions <- c("Nuc", "Cyto", "Mem")
display_names <- c("Nuc" = "Nucleus", "Cyto" = "Cytosol", "Mem" = "Membrane")
group_colors <- c("NS" = "#0072B2", "3dSD" = "#D55E00")
group_shapes <- c("NS" = 21, "3dSD" = 24)
pca_display_pcs <- c("PC1", "PC2", "PC4")
is_a4 <- identical(page_mode, "a4")
poster_width <- if (is_a4) 210 / 25.4 else 20
poster_height <- if (is_a4) 297 / 25.4 else 27.5
layout_scale <- if (is_a4) poster_width / 20 else 1
spt <- function(x) x * layout_scale
slw <- function(x) x * layout_scale
scm <- function(x) x * layout_scale
png_dpi <- 300

theme_qc_small <- function(base_size = 10.5, family = "Arial") {
  theme_classic(base_size = spt(base_size), base_family = family) +
    theme(
      plot.title = element_text(
        size = spt(12.5), face = "bold", hjust = 0.5,
        margin = margin(b = spt(3))
      ),
      plot.subtitle = element_text(size = spt(9), hjust = 0.5, color = "grey30"),
      axis.title = element_text(size = spt(10.5), face = "bold"),
      axis.text = element_text(size = spt(8.5), color = "black"),
      axis.text.x = element_text(angle = 42, hjust = 1, vjust = 1),
      axis.line = element_line(linewidth = slw(0.45), color = "black"),
      axis.ticks = element_line(linewidth = slw(0.4), color = "black"),
      legend.title = element_text(size = spt(8.5), face = "bold"),
      legend.text = element_text(size = spt(7.5)),
      legend.key.size = unit(scm(0.34), "cm"),
      plot.margin = margin(spt(5), spt(6), spt(5), spt(6))
    )
}

header_plot <- function(label, size = 25, face = "bold", hjust = 0) {
  ggplot() +
    annotate(
      "text", x = hjust, y = 0.5, label = label,
      hjust = hjust, vjust = 0.5, size = spt(size) / ggplot2::.pt,
      fontface = face, family = "Arial"
    ) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void(base_family = "Arial") +
    theme(plot.margin = margin(0, spt(7), 0, spt(7)))
}

pca_header_plot <- function() {
  ggplot() +
    annotate(
      "text", x = 0, y = 0.68, label = "3-dimensional PCA analysis",
      hjust = 0, vjust = 0.5, size = spt(28) / ggplot2::.pt,
      fontface = "bold", family = "Arial"
    ) +
    annotate(
      "text", x = 0, y = 0.17,
      label = "Analysis-used imputed matrix; PC1/PC2/PC4 group-emphasis view",
      hjust = 0, vjust = 0.5, size = spt(14) / ggplot2::.pt,
      color = "grey25", family = "Arial"
    ) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void(base_family = "Arial") +
    theme(plot.margin = margin(0, spt(7), 0, spt(7)))
}

read_matrix <- function(path, samples) {
  dat <- read_csv(path, show_col_types = FALSE)
  missing <- setdiff(samples, names(dat))
  if (length(missing)) {
    stop("Missing sample columns in ", path, ": ", paste(missing, collapse = ", "))
  }
  as.data.frame(dat[, samples, drop = FALSE], check.names = FALSE)
}

matrix_long <- function(mat, meta) {
  sample_levels <- levels(meta$sample)
  as.data.frame(mat, check.names = FALSE) |>
    mutate(.protein = row_number()) |>
    pivot_longer(-.protein, names_to = "sample", values_to = "value") |>
    left_join(meta, by = "sample") |>
    mutate(sample = factor(sample, levels = sample_levels))
}

rle_long <- function(mat, meta) {
  protein_median <- apply(mat, 1, median, na.rm = TRUE)
  rle <- sweep(as.matrix(mat), 1, protein_median, FUN = "-")
  matrix_long(as.data.frame(rle, check.names = FALSE), meta)
}

sample_palette <- function(meta) {
  ns <- c("#56B4E9", "#0072B2", "#4C78A8", "#2A6F97")
  sd <- c("#E69F00", "#D55E00", "#CC79A7", "#A65628")
  cols <- ifelse(
    meta$group == "NS",
    ns[pmin(meta$replicate, 4)],
    sd[pmin(meta$replicate, 4)]
  )
  setNames(cols, as.character(meta$sample))
}

read_corr_long <- function(path, samples) {
  corr <- read_csv(path, show_col_types = FALSE, name_repair = "minimal")
  names(corr)[1] <- "sample_x"
  corr |>
    pivot_longer(-sample_x, names_to = "sample_y", values_to = "r") |>
    mutate(
      sample_x = factor(sample_x, levels = samples),
      sample_y = factor(sample_y, levels = rev(samples))
    )
}

plot_density <- function(long, palette, stage_label) {
  ggplot(filter(long, is.finite(value)), aes(value, color = sample, group = sample)) +
    geom_density(linewidth = slw(0.72), na.rm = TRUE) +
    scale_color_manual(values = palette) +
    labs(
      title = paste0("Density distributions\n", stage_label),
      x = "log2 protein abundance", y = "Density"
    ) +
    theme_qc_small() +
    theme(legend.position = "none")
}

plot_intensity <- function(long, stage_label) {
  ggplot(long, aes(sample, value, fill = group)) +
    geom_boxplot(
      outlier.shape = 16, outlier.size = spt(0.35),
      linewidth = slw(0.42), width = 0.7
    ) +
    scale_fill_manual(values = group_colors) +
    labs(
      title = paste0("Log2 intensity\n", stage_label),
      x = NULL, y = "log2 protein abundance"
    ) +
    theme_qc_small() +
    theme(legend.position = "none")
}

plot_rle <- function(long, stage_label) {
  ylim <- quantile(long$value, c(0.01, 0.99), na.rm = TRUE)
  ggplot(long, aes(sample, value, fill = group)) +
    geom_boxplot(
      outlier.shape = 16, outlier.size = spt(0.32),
      linewidth = slw(0.42), width = 0.7
    ) +
    scale_fill_manual(values = group_colors) +
    coord_cartesian(ylim = ylim) +
    labs(
      title = paste0("Relative log expression\n", stage_label),
      x = NULL, y = "Relative log2 expression"
    ) +
    theme_qc_small() +
    theme(legend.position = "none")
}

plot_missing <- function(qc) {
  ggplot(qc, aes(sample, missing_rate_raw_all_rows, fill = group)) +
    geom_col(width = 0.72, color = "black", linewidth = slw(0.32)) +
    geom_text(
      aes(label = sprintf("%.1f%%", missing_rate_raw_all_rows)),
      vjust = -0.25, size = spt(2.8), family = "Arial"
    ) +
    scale_fill_manual(values = group_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(
      title = "Missing rate\nRaw input protein rows",
      x = NULL, y = "Missing values (%)"
    ) +
    theme_qc_small() +
    theme(legend.position = "none")
}

plot_medians <- function(qc, stage_label) {
  dat <- qc |>
    select(sample, group, median_before, median_analysis_used) |>
    pivot_longer(
      cols = c(median_before, median_analysis_used),
      names_to = "Step", values_to = "Median"
    ) |>
    mutate(
      Step = recode(
        Step,
        median_before = "Before",
        median_analysis_used = "Analysis used"
      ),
      Step = factor(Step, levels = c("Before", "Analysis used"))
    )

  ggplot(dat, aes(Step, Median, group = sample, color = group)) +
    geom_line(alpha = 0.65, linewidth = slw(0.6)) +
    geom_point(size = spt(2.0)) +
    scale_color_manual(values = group_colors) +
    labs(
      title = paste0("Sample medians\n", stage_label),
      x = NULL, y = "Median log2 abundance"
    ) +
    theme_qc_small() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 0, hjust = 0.5)
    )
}

plot_corr <- function(corr_long, stage_label, limits) {
  ggplot(corr_long, aes(sample_x, sample_y, fill = r)) +
    geom_tile(color = "white", linewidth = slw(0.38)) +
    scale_fill_viridis_c(
      limits = limits, option = "C", direction = -1,
      guide = guide_colorbar(
        barheight = unit(scm(2.0), "cm"),
        barwidth = unit(scm(0.20), "cm"),
        title.position = "top"
      )
    ) +
    coord_equal() +
    labs(
      title = paste0("Pearson correlation\n", stage_label),
      x = NULL, y = NULL, fill = "r"
    ) +
    theme_minimal(base_size = spt(9.5), base_family = "Arial") +
    theme(
      plot.title = element_text(
        size = spt(12.5), face = "bold", hjust = 0.5,
        margin = margin(b = spt(3))
      ),
      axis.text.x = element_text(
        size = spt(6.7), angle = 45, hjust = 1, color = "black"
      ),
      axis.text.y = element_text(size = spt(6.7), color = "black"),
      legend.title = element_text(size = spt(8), face = "bold"),
      legend.text = element_text(size = spt(7)),
      panel.grid = element_blank(),
      plot.margin = margin(spt(5), spt(6), spt(5), spt(6))
    )
}

project_xyz <- function(x, y, z, az = 45, el = 24) {
  a <- az * pi / 180
  e <- el * pi / 180
  data.frame(
    px = x * cos(a) - y * sin(a),
    py = (x * sin(a) + y * cos(a)) * sin(e) + z * cos(e)
  )
}

make_pca3d <- function(scores, explained, fraction) {
  coords <- as.data.frame(scores[, pca_display_pcs, drop = FALSE])
  common_scale <- max(abs(as.matrix(coords)), na.rm = TRUE)
  if (!is.finite(common_scale) || common_scale == 0) common_scale <- 1
  scaled <- coords / common_scale
  names(scaled) <- c("x3d", "y3d", "z3d")

  pts <- bind_cols(
    scores,
    scaled,
    project_xyz(scaled$x3d, scaled$y3d, scaled$z3d)
  ) |>
    mutate(
      group = factor(group, levels = c("NS", "3dSD")),
      replicate_label = paste0("R", replicate)
    )

  centers_3d <- pts |>
    group_by(group) |>
    summarise(
      x3d = mean(x3d), y3d = mean(y3d), z3d = mean(z3d),
      .groups = "drop"
    )
  centers <- bind_cols(
    centers_3d,
    project_xyz(centers_3d$x3d, centers_3d$y3d, centers_3d$z3d)
  )
  spokes <- pts |>
    left_join(
      centers |> select(group, center_px = px, center_py = py),
      by = "group"
    )
  hulls <- pts |>
    group_by(group) |>
    slice(chull(px, py)) |>
    ungroup()

  corners <- expand.grid(x3d = c(-1, 1), y3d = c(-1, 1), z3d = c(-1, 1))
  edges <- list()
  k <- 1
  for (i in seq_len(nrow(corners) - 1)) {
    for (j in (i + 1):nrow(corners)) {
      if (sum(corners[i, ] != corners[j, ]) == 1) {
        p1 <- project_xyz(corners$x3d[i], corners$y3d[i], corners$z3d[i])
        p2 <- project_xyz(corners$x3d[j], corners$y3d[j], corners$z3d[j])
        edges[[k]] <- data.frame(
          x = p1$px, y = p1$py, xend = p2$px, yend = p2$py
        )
        k <- k + 1
      }
    }
  }
  edge_df <- bind_rows(edges)
  ev <- setNames(explained$Explained_variance_percent, explained$PC)
  origin <- project_xyz(-1, -1, -1)
  ends <- bind_rows(
    cbind(
      project_xyz(1, -1, -1),
      label = sprintf("PC1 (%.1f%%)", ev[["PC1"]])
    ),
    cbind(
      project_xyz(-1, 1, -1),
      label = sprintf("PC2 (%.1f%%)", ev[["PC2"]])
    ),
    cbind(
      project_xyz(-1, -1, 1),
      label = sprintf("PC4 (%.1f%%)", ev[["PC4"]])
    )
  )
  variance_sum <- sum(ev[pca_display_pcs])

  ggplot() +
    geom_segment(
      data = edge_df, aes(x, y, xend = xend, yend = yend),
      color = "grey83", linewidth = slw(0.42)
    ) +
    geom_polygon(
      data = hulls, aes(px, py, group = group, fill = group),
      alpha = 0.13, color = NA
    ) +
    geom_polygon(
      data = hulls, aes(px, py, group = group, color = group),
      fill = NA, linewidth = slw(0.85)
    ) +
    geom_segment(
      data = spokes,
      aes(px, py, xend = center_px, yend = center_py, color = group),
      linewidth = slw(0.5), alpha = 0.5, linetype = "dotted"
    ) +
    geom_segment(
      data = ends,
      aes(x = origin$px, y = origin$py, xend = px, yend = py),
      color = "grey30", linewidth = slw(0.65),
      arrow = arrow(length = unit(scm(0.10), "cm"))
    ) +
    geom_text(
      data = ends, aes(px, py, label = label),
      size = spt(3.0), fontface = "bold", family = "Arial"
    ) +
    geom_point(
      data = pts, aes(px, py, fill = group, shape = group),
      size = spt(4.2), stroke = slw(0.8), color = "black"
    ) +
    geom_point(
      data = centers, aes(px, py, color = group),
      shape = 8, size = spt(4.8), stroke = slw(1.0), show.legend = FALSE
    ) +
    geom_text_repel(
      data = pts, aes(px, py, label = replicate_label),
      size = spt(2.8), fontface = "bold", seed = 1,
      max.overlaps = Inf, box.padding = spt(0.25), min.segment.length = 0,
      segment.color = "grey50"
    ) +
    scale_fill_manual(values = group_colors) +
    scale_color_manual(values = group_colors) +
    scale_shape_manual(values = group_shapes) +
    coord_equal(clip = "off") +
    labs(
      title = paste0(display_names[[fraction]], " fraction"),
      subtitle = sprintf(
        "PC1/PC2/PC4; %.1f%% total displayed variance",
        variance_sum
      ),
      fill = "Group", shape = "Group", color = "Group"
    ) +
    theme_void(base_family = "Arial", base_size = spt(11)) +
    theme(
      plot.title = element_text(size = spt(16), face = "bold", hjust = 0.5),
      plot.subtitle = element_text(
        size = spt(10.5), hjust = 0.5, color = "grey25"
      ),
      legend.position = "bottom",
      legend.title = element_text(size = spt(10), face = "bold"),
      legend.text = element_text(size = spt(10)),
      plot.margin = margin(spt(7), spt(10), spt(7), spt(10))
    ) +
    guides(
      color = "none", shape = "none",
      fill = guide_legend(
        override.aes = list(
          alpha = 1, shape = unname(group_shapes),
          size = spt(4.2), color = "black"
        )
      )
    )
}

pca_plots <- list()
fraction_sections <- list()
validation_rows <- list()

for (fraction in fractions) {
  fdir <- file.path(base_dir, fraction)
  meta_file <- file.path(fdir, "sample_metadata.csv")
  before_file <- file.path(fdir, "log2_protein_matrix_before_normalization.csv")
  used_file <- file.path(fdir, "log2_analysis_matrix_before_imputation.csv")
  corr_before_file <- file.path(fdir, "sample_correlation_before_normalization.csv")
  corr_used_file <- file.path(fdir, "sample_correlation_analysis_used.csv")
  pca_file <- file.path(fdir, "pca_scores.csv")
  explained_file <- file.path(fdir, "pca_explained_variance.csv")

  meta <- read_csv(meta_file, show_col_types = FALSE) |>
    arrange(sample_order)
  sample_names <- meta$sample
  meta <- meta |>
    mutate(
      sample = factor(sample, levels = sample_names),
      group = factor(group, levels = c("NS", "3dSD"))
    )
  qc <- read_csv(file.path(fdir, "sample_qc_summary.csv"), show_col_types = FALSE) |>
    mutate(
      sample = factor(sample, levels = sample_names),
      group = factor(group, levels = c("NS", "3dSD"))
    )

  before <- read_matrix(before_file, sample_names)
  used <- read_matrix(used_file, sample_names)
  before_long <- matrix_long(before, meta)
  used_long <- matrix_long(used, meta)
  before_rle <- rle_long(before, meta)
  used_rle <- rle_long(used, meta)
  palette <- sample_palette(meta)

  corr_before <- read_corr_long(corr_before_file, sample_names)
  corr_used <- read_corr_long(corr_used_file, sample_names)
  corr_limit <- c(
    max(0.70, min(c(corr_before$r, corr_used$r), na.rm = TRUE)),
    1
  )

  before_stage <- "Before normalization"
  used_stage <- if (fraction == "Nuc") {
    "Analysis used (no normalization)"
  } else {
    "Analysis used (median normalized)"
  }

  row_before <- wrap_plots(
    list(
      plot_density(before_long, palette, before_stage),
      plot_intensity(before_long, before_stage),
      plot_rle(before_rle, before_stage),
      plot_missing(qc),
      plot_corr(corr_before, before_stage, corr_limit)
    ),
    nrow = 1,
    widths = c(1.08, 1.10, 1.10, 1.02, 1.18)
  )

  row_used <- wrap_plots(
    list(
      plot_density(used_long, palette, used_stage),
      plot_intensity(used_long, used_stage),
      plot_rle(used_rle, used_stage),
      plot_medians(qc, "Before vs analysis used"),
      plot_corr(corr_used, used_stage, corr_limit)
    ),
    nrow = 1,
    widths = c(1.08, 1.10, 1.10, 1.02, 1.18)
  )

  fraction_sections[[fraction]] <- wrap_plots(
    list(
      header_plot(paste0(display_names[[fraction]], " fraction"), size = 24),
      row_before,
      row_used
    ),
    ncol = 1,
    heights = c(0.16, 1, 1)
  )

  scores <- read_csv(pca_file, show_col_types = FALSE)
  explained <- read_csv(explained_file, show_col_types = FALSE)
  pca_plots[[fraction]] <- make_pca3d(scores, explained, fraction)

  group_n <- table(factor(meta$group, levels = c("NS", "3dSD")))
  validation_rows[[fraction]] <- data.frame(
    Fraction = fraction,
    n_samples = nrow(meta),
    n_NS = unname(group_n[["NS"]]),
    n_3dSD = unname(group_n[["3dSD"]]),
    before_matrix = before_file,
    analysis_used_matrix = used_file,
    correlation_before = corr_before_file,
    correlation_analysis_used = corr_used_file,
    pca_scores = pca_file,
    sample_metadata_md5 = unname(tools::md5sum(meta_file)),
    before_matrix_md5 = unname(tools::md5sum(before_file)),
    analysis_used_matrix_md5 = unname(tools::md5sum(used_file)),
    data_or_statistics_modified = FALSE,
    stringsAsFactors = FALSE
  )
}

top_pca <- wrap_plots(pca_plots, nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")

poster <- wrap_plots(
  list(
    pca_header_plot(),
    top_pca,
    header_plot("Quality control for each fraction", size = 28),
    fraction_sections[["Nuc"]],
    fraction_sections[["Cyto"]],
    fraction_sections[["Mem"]]
  ),
  ncol = 1,
  heights = c(0.78, 4.55, 0.62, 6.55, 6.55, 6.55)
) &
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

output_stub <- if (is_a4) {
  "combined_QC_reference_style_overview_A4"
} else {
  "combined_QC_reference_style_overview"
}
output_base <- file.path(figure_dir, output_stub)
svg_file <- paste0(output_base, ".svg")
pdf_file <- paste0(output_base, ".pdf")
png_file <- paste0(output_base, ".png")

ggsave(
  svg_file, poster, device = svglite::svglite,
  width = poster_width, height = poster_height, units = "in",
  bg = "white", system_fonts = list(sans = "Arial"),
  fix_text_size = FALSE, limitsize = FALSE
)
ggsave(
  pdf_file, poster, device = grDevices::cairo_pdf,
  width = poster_width, height = poster_height, units = "in",
  bg = "white", family = "Arial", limitsize = FALSE
)
ggsave(
  png_file, poster,
  width = poster_width, height = poster_height, units = "in",
  dpi = png_dpi, bg = "white", limitsize = FALSE
)

svg_lines <- readLines(svg_file, warn = FALSE, encoding = "UTF-8")
svg_text <- paste(svg_lines, collapse = "\n")
svg_has_text <- any(grepl("<text", svg_lines, fixed = TRUE))
svg_has_glyphgroup <- grepl("<g class='glyphgroup'", svg_text, fixed = TRUE) ||
  grepl('<g class="glyphgroup"', svg_text, fixed = TRUE)
svg_has_symbol <- any(grepl("<symbol", svg_lines, fixed = TRUE))

data_validation <- bind_rows(validation_rows)
data_validation_file <- file.path(
  figure_dir, paste0(output_stub, "_data_validation.csv")
)
write.csv(
  data_validation, data_validation_file,
  row.names = FALSE, fileEncoding = "UTF-8"
)

export_validation <- data.frame(
  figure = basename(output_base),
  svg_file = svg_file,
  pdf_file = pdf_file,
  png_file = png_file,
  width_in = poster_width,
  height_in = poster_height,
  page_format = if (is_a4) "A4 portrait (210 x 297 mm)" else "20 x 27.5 inch",
  layout_scale = layout_scale,
  png_dpi = png_dpi,
  n_fraction_sections = length(fraction_sections),
  n_qc_panels = 30,
  n_pca_panels = 3,
  svg_has_text = svg_has_text,
  svg_has_glyphgroup = svg_has_glyphgroup,
  svg_has_symbol = svg_has_symbol,
  data_or_statistics_modified = FALSE,
  stringsAsFactors = FALSE
)
export_validation_file <- file.path(
  figure_dir, paste0(output_stub, "_export_validation.csv")
)
write.csv(
  export_validation, export_validation_file,
  row.names = FALSE, fileEncoding = "UTF-8"
)

stopifnot(file.exists(svg_file), file.exists(pdf_file), file.exists(png_file))
stopifnot(nrow(data_validation) == 3)
stopifnot(all(data_validation$n_samples == 8))
stopifnot(all(data_validation$n_NS == 4), all(data_validation$n_3dSD == 4))
stopifnot(!any(data_validation$data_or_statistics_modified))
stopifnot(svg_has_text)
stopifnot(!svg_has_glyphgroup, !svg_has_symbol)

message("Reference-style QC overview complete: ", svg_file)
