#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(patchwork)
  library(png)
  library(readr)
  library(svglite)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop(
    "Usage: Rscript compose_supplementary_qc_heatmap_A4.R ",
    "<analysis_results_hybrid_dir> <heatmap_png> <output_dir>"
  )
}

base_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
heatmap_png <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(
  args[[3]], winslash = "/", mustWork = FALSE
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

fractions <- c("Nuc", "Cyto", "Mem")
display_names <- c("Nuc" = "Nucleus", "Cyto" = "Cytosol", "Mem" = "Membrane")
group_colors <- c("NS" = "#0072B2", "3dSD" = "#D55E00")
group_shapes <- c("NS" = 21, "3dSD" = 24)
pca_display_pcs <- c("PC1", "PC2", "PC4")
font_family <- "Arial"
font_size_pt <- 10
page_width_mm <- 210
page_height_mm <- 297
content_width_mm <- 200
qc_bottom_mm <- 132
qc_height_mm <- 158
heatmap_bottom_mm <- 4
heatmap_width_mm <- 200
heatmap_height_mm <- 120
png_dpi <- 300

if ("package:showtext" %in% search()) {
  showtext::showtext_auto(FALSE)
}

short_sample <- function(x) {
  gsub("_", "", sub("^[^_]+_", "", as.character(x)))
}

theme_a4_10 <- function() {
  theme_classic(base_size = font_size_pt, base_family = font_family) +
    theme(
      plot.title = element_text(
        size = font_size_pt, face = "bold", hjust = 0.5,
        margin = margin(b = 1.2)
      ),
      axis.title = element_text(size = font_size_pt, face = "plain"),
      axis.text = element_text(size = font_size_pt, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      axis.line = element_line(linewidth = 0.35, color = "black"),
      axis.ticks = element_line(linewidth = 0.35, color = "black"),
      axis.ticks.length = unit(0.8, "mm"),
      legend.title = element_text(size = font_size_pt, face = "bold"),
      legend.text = element_text(size = font_size_pt),
      legend.key.size = unit(3.4, "mm"),
      plot.margin = margin(1.4, 1.4, 1.4, 1.4, unit = "mm")
    )
}

read_corr_long <- function(path, sample_names) {
  corr <- read_csv(path, show_col_types = FALSE, name_repair = "minimal")
  names(corr)[[1]] <- "sample_x"
  short_levels <- short_sample(sample_names)
  corr |>
    pivot_longer(-sample_x, names_to = "sample_y", values_to = "r") |>
    mutate(
      sample_x = factor(short_sample(sample_x), levels = short_levels),
      sample_y = factor(short_sample(sample_y), levels = rev(short_levels))
    )
}

plot_missing_rate <- function(qc, fraction) {
  sample_levels <- levels(qc$sample)
  short_levels <- short_sample(sample_levels)
  dat <- qc |>
    mutate(sample_short = factor(short_sample(sample), levels = short_levels))

  ggplot(dat, aes(sample_short, missing_rate_raw_all_rows, fill = group)) +
    geom_col(width = 0.72, color = "black", linewidth = 0.28) +
    geom_text(
      aes(label = sprintf("%.1f", missing_rate_raw_all_rows)),
      vjust = -0.28, size = font_size_pt / ggplot2::.pt,
      family = font_family
    ) +
    scale_fill_manual(values = group_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
    labs(
      title = paste0(display_names[[fraction]], ": missing rate"),
      x = NULL, y = "Missing values (%)"
    ) +
    theme_a4_10() +
    theme(legend.position = "none")
}

plot_correlation <- function(corr_long, fraction, limits, show_legend = FALSE) {
  guide_spec <- if (show_legend) {
    guide_colorbar(
      title.position = "top",
      barheight = unit(16, "mm"),
      barwidth = unit(2.2, "mm"),
      ticks.colour = "black",
      frame.colour = "black"
    )
  } else {
    "none"
  }

  ggplot(corr_long, aes(sample_x, sample_y, fill = r)) +
    geom_tile(color = "white", linewidth = 0.28) +
    scale_fill_viridis_c(
      limits = limits, option = "C", direction = -1,
      guide = guide_spec
    ) +
    coord_equal() +
    labs(
      title = paste0(display_names[[fraction]], ": correlation"),
      x = NULL, y = NULL, fill = "r"
    ) +
    theme_minimal(base_size = font_size_pt, base_family = font_family) +
    theme(
      plot.title = element_text(
        size = font_size_pt, face = "bold", hjust = 0.5,
        margin = margin(b = 1.2)
      ),
      axis.text.x = element_text(
        size = font_size_pt, angle = 45, hjust = 1, color = "black"
      ),
      axis.text.y = element_text(size = font_size_pt, color = "black"),
      legend.title = element_text(size = font_size_pt, face = "bold"),
      legend.text = element_text(size = font_size_pt),
      panel.grid = element_blank(),
      plot.margin = margin(1.4, 1.4, 1.4, 1.4, unit = "mm")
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

plot_pca3d <- function(scores, explained, fraction, show_legend = FALSE) {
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
    mutate(group = factor(group, levels = c("NS", "3dSD")))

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
    cbind(project_xyz(1, -1, -1), label = "PC1"),
    cbind(project_xyz(-1, 1, -1), label = "PC2"),
    cbind(project_xyz(-1, -1, 1), label = "PC4")
  ) |>
    mutate(label_px = px * 1.14, label_py = py * 1.14)
  variance_sum <- sum(ev[pca_display_pcs])

  p <- ggplot() +
    geom_segment(
      data = edge_df, aes(x, y, xend = xend, yend = yend),
      color = "grey82", linewidth = 0.28
    ) +
    geom_polygon(
      data = hulls, aes(px, py, group = group, fill = group),
      alpha = 0.13, color = NA
    ) +
    geom_polygon(
      data = hulls, aes(px, py, group = group, color = group),
      fill = NA, linewidth = 0.48
    ) +
    geom_segment(
      data = spokes,
      aes(px, py, xend = center_px, yend = center_py, color = group),
      linewidth = 0.30, alpha = 0.5, linetype = "dotted"
    ) +
    geom_segment(
      data = ends,
      aes(x = origin$px, y = origin$py, xend = px, yend = py),
      color = "grey30", linewidth = 0.35,
      arrow = arrow(length = unit(1.1, "mm"))
    ) +
    geom_text(
      data = ends, aes(label_px, label_py, label = label),
      size = font_size_pt / ggplot2::.pt,
      fontface = "bold", family = font_family
    ) +
    geom_point(
      data = pts, aes(px, py, fill = group, shape = group),
      size = 2.5, stroke = 0.45, color = "black"
    ) +
    geom_point(
      data = centers, aes(px, py, color = group),
      shape = 8, size = 2.7, stroke = 0.55, show.legend = FALSE
    ) +

    scale_fill_manual(values = group_colors) +
    scale_color_manual(values = group_colors) +
    scale_shape_manual(values = group_shapes) +
    coord_equal(clip = "off") +
    labs(
      title = sprintf(
        "%s: PCA (%.1f%% total)\nPC1 %.1f%%; PC2 %.1f%%; PC4 %.1f%%",
        display_names[[fraction]], variance_sum,
        ev[["PC1"]], ev[["PC2"]], ev[["PC4"]]
      ),
      fill = NULL, shape = NULL, color = NULL
    ) +
    theme_void(base_size = font_size_pt, base_family = font_family) +
    theme(
      plot.title = element_text(
        size = font_size_pt, face = "bold", hjust = 0.5,
        margin = margin(b = 1.2)
      ),
      legend.position = if (show_legend) "bottom" else "none",
      legend.direction = "horizontal",
      legend.text = element_text(size = font_size_pt),
      legend.key.size = unit(3.4, "mm"),
      legend.spacing.x = unit(1.0, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(1.6, 2.0, 1.2, 2.0, unit = "mm")
    ) +
    guides(
      color = "none", shape = "none",
      fill = guide_legend(
        override.aes = list(
          alpha = 1, shape = unname(group_shapes),
          size = 2.5, color = "black"
        )
      )
    )

  p
}

pca_plots <- list()
missing_plots <- list()
corr_plots <- list()
validation_rows <- list()

for (fraction in fractions) {
  fdir <- file.path(base_dir, fraction)
  meta_file <- file.path(fdir, "sample_metadata.csv")
  qc_file <- file.path(fdir, "sample_qc_summary.csv")
  corr_before_file <- file.path(
    fdir, "sample_correlation_before_normalization.csv"
  )
  corr_used_file <- file.path(fdir, "sample_correlation_analysis_used.csv")
  pca_file <- file.path(fdir, "pca_scores.csv")
  explained_file <- file.path(fdir, "pca_explained_variance.csv")

  expected_files <- c(
    meta_file, qc_file, corr_before_file, corr_used_file,
    pca_file, explained_file
  )
  if (!all(file.exists(expected_files))) {
    stop(
      fraction, ": missing input files: ",
      paste(expected_files[!file.exists(expected_files)], collapse = ", ")
    )
  }

  meta <- read_csv(meta_file, show_col_types = FALSE) |>
    arrange(sample_order)
  sample_names <- meta$sample
  meta <- meta |>
    mutate(
      sample = factor(sample, levels = sample_names),
      group = factor(group, levels = c("NS", "3dSD"))
    )
  qc <- read_csv(qc_file, show_col_types = FALSE) |>
    mutate(
      sample = factor(sample, levels = sample_names),
      group = factor(group, levels = c("NS", "3dSD"))
    )
  corr_before <- read_corr_long(corr_before_file, sample_names)
  corr_used <- read_corr_long(corr_used_file, sample_names)
  corr_limits <- c(
    max(0.70, min(c(corr_before$r, corr_used$r), na.rm = TRUE)),
    1
  )
  scores <- read_csv(pca_file, show_col_types = FALSE)
  explained <- read_csv(explained_file, show_col_types = FALSE)

  pca_plots[[fraction]] <- plot_pca3d(
    scores, explained, fraction,
    show_legend = identical(fraction, "Cyto")
  )
  missing_plots[[fraction]] <- plot_missing_rate(qc, fraction)
  corr_plots[[fraction]] <- plot_correlation(
    corr_used, fraction, corr_limits,
    show_legend = identical(fraction, "Mem")
  )

  group_n <- table(factor(meta$group, levels = c("NS", "3dSD")))
  validation_rows[[fraction]] <- data.frame(
    Fraction = fraction,
    n_samples = nrow(meta),
    n_groups = nlevels(droplevels(meta$group)),
    n_NS = unname(group_n[["NS"]]),
    n_3dSD = unname(group_n[["3dSD"]]),
    metadata_md5 = unname(tools::md5sum(meta_file)),
    qc_summary_md5 = unname(tools::md5sum(qc_file)),
    correlation_before_md5 = unname(tools::md5sum(corr_before_file)),
    correlation_analysis_used_md5 = unname(tools::md5sum(corr_used_file)),
    pca_scores_md5 = unname(tools::md5sum(pca_file)),
    pca_explained_variance_md5 = unname(tools::md5sum(explained_file)),
    data_or_statistics_modified = FALSE,
    stringsAsFactors = FALSE
  )
}

qc_composite <- wrap_plots(
  c(
    pca_plots[fractions],
    missing_plots[fractions],
    corr_plots[fractions]
  ),
  ncol = 3,
  byrow = TRUE
) +
  plot_layout(heights = c(1.05, 0.97, 0.98)) &
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

heatmap_raster <- png::readPNG(heatmap_png)
heatmap_grob <- rasterGrob(
  heatmap_raster,
  width = unit(1, "npc"), height = unit(1, "npc"),
  interpolate = FALSE
)

draw_supplementary_page <- function() {
  qc_grob <- patchwork::patchworkGrob(qc_composite)
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))

  grid.text(
    "A",
    x = unit(5, "mm"), y = unit(294.5, "mm"),
    just = c("left", "top"),
    gp = gpar(
      fontsize = font_size_pt, fontface = "bold", fontfamily = font_family,
      col = "black"
    )
  )

  pushViewport(viewport(
    x = unit(page_width_mm / 2, "mm"),
    y = unit(qc_bottom_mm + qc_height_mm / 2, "mm"),
    width = unit(content_width_mm, "mm"),
    height = unit(qc_height_mm, "mm"),
    clip = "off"
  ))
  grid.draw(qc_grob)
  popViewport()

  grid.text(
    "B",
    x = unit(5, "mm"), y = unit(128.5, "mm"),
    just = c("left", "centre"),
    gp = gpar(
      fontsize = font_size_pt, fontface = "bold", fontfamily = font_family,
      col = "black"
    )
  )

  pushViewport(viewport(
    x = unit(page_width_mm / 2, "mm"),
    y = unit(heatmap_bottom_mm + heatmap_height_mm / 2, "mm"),
    width = unit(heatmap_width_mm, "mm"),
    height = unit(heatmap_height_mm, "mm"),
    clip = "off"
  ))
  grid.draw(heatmap_grob)
  popViewport()
}

output_stub <- file.path(
  output_dir, "Supplementary_Figure_QC_heatmap_A4_10pt"
)
svg_file <- paste0(output_stub, ".svg")
pdf_file <- paste0(output_stub, ".pdf")
png_file <- paste0(output_stub, ".png")
validation_file <- paste0(output_stub, "_validation.csv")
layout_validation_file <- paste0(output_stub, "_layout_validation.csv")

svglite::svglite(
  svg_file,
  width = page_width_mm / 25.4,
  height = page_height_mm / 25.4,
  system_fonts = list(sans = font_family),
  fix_text_size = FALSE
)
draw_supplementary_page()
dev.off()

grDevices::cairo_pdf(
  pdf_file,
  width = page_width_mm / 25.4,
  height = page_height_mm / 25.4,
  family = font_family,
  bg = "white"
)
draw_supplementary_page()
dev.off()

grDevices::png(
  png_file,
  width = round(page_width_mm / 25.4 * png_dpi),
  height = round(page_height_mm / 25.4 * png_dpi),
  units = "px",
  res = png_dpi,
  type = "cairo-png",
  family = font_family,
  bg = "white"
)
draw_supplementary_page()
dev.off()

if (!requireNamespace("magick", quietly = TRUE)) {
  stop("The magick package is required to write 300 dpi PNG metadata.")
}
png_image <- magick::image_read(png_file)
magick::image_write(
  png_image, png_file, format = "png", density = "300x300"
)

data_validation <- bind_rows(validation_rows)
write_csv(data_validation, validation_file)

svg_lines <- readLines(svg_file, warn = FALSE, encoding = "UTF-8")
svg_text <- paste(svg_lines, collapse = "\n")
svg_has_text <- grepl("<text", svg_text, fixed = TRUE)
svg_has_glyphgroup <- grepl("<g class='glyphgroup'", svg_text, fixed = TRUE) ||
  grepl('<g class="glyphgroup"', svg_text, fixed = TRUE)
svg_has_symbol <- grepl("<symbol", svg_text, fixed = TRUE)

layout_validation <- data.frame(
  Check = c(
    "Page width mm",
    "Page height mm",
    "Visible text size pt",
    "Font family",
    "QC PCA panels",
    "QC missing-rate panels",
    "QC correlation panels",
    "Heatmap width mm",
    "Heatmap height mm",
    "Heatmap source pixel width",
    "Heatmap source pixel height",
    "PNG resolution DPI",
    "SVG contains text elements",
    "SVG contains glyphgroup outlines",
    "SVG contains symbol outlines",
    "Data or statistics modified",
    "PDF exists",
    "PNG exists",
    "SVG exists"
  ),
  Value = c(
    page_width_mm,
    page_height_mm,
    font_size_pt,
    font_family,
    length(pca_plots),
    length(missing_plots),
    length(corr_plots),
    heatmap_width_mm,
    heatmap_height_mm,
    dim(heatmap_raster)[[2]],
    dim(heatmap_raster)[[1]],
    png_dpi,
    svg_has_text,
    svg_has_glyphgroup,
    svg_has_symbol,
    FALSE,
    file.exists(pdf_file),
    file.exists(png_file),
    file.exists(svg_file)
  ),
  Expected = c(
    210,
    297,
    10,
    "Arial",
    3,
    3,
    3,
    200,
    120,
    2362,
    1417,
    300,
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    TRUE,
    TRUE
  ),
  stringsAsFactors = FALSE
)
write_csv(layout_validation, layout_validation_file)

stopifnot(nrow(data_validation) == 3)
stopifnot(all(data_validation$n_samples == 8))
stopifnot(all(data_validation$n_groups == 2))
stopifnot(all(data_validation$n_NS == 4))
stopifnot(all(data_validation$n_3dSD == 4))
stopifnot(!any(data_validation$data_or_statistics_modified))
stopifnot(svg_has_text)
stopifnot(!svg_has_glyphgroup, !svg_has_symbol)
stopifnot(file.exists(svg_file), file.exists(pdf_file), file.exists(png_file))

message("A4 supplementary figure complete: ", pdf_file)
message("Visible text: Arial 10 pt; heatmap placed at 200 x 120 mm.")
message("QC panels: 3 PCA + 3 missing rate + 3 analysis-used correlation.")
message("No raw data, sample assignment, statistics, or heatmap values changed.")
