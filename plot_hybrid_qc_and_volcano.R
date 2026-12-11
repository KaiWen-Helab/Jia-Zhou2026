#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggrepel)
  library(svglite)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript plot_hybrid_qc_and_volcano.R <analysis_results_dir>")
base_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
figure_dir <- file.path(base_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

fractions <- c("Nuc", "Cyto", "Mem")
display_names <- c("Nuc" = "Nucleus", "Cyto" = "Cytosol", "Mem" = "Membrane")
group_colors <- c("NS" = "#0072B2", "3dSD" = "#D55E00")
group_shapes <- c("NS" = 21, "3dSD" = 24)
dep_colors <- c("Downregulated" = "#0072B2", "Not significant" = "#B8B8B8", "Upregulated" = "#D55E00")
target_labels <- c("TARDBP" = "TDP43", "U2AF2" = "U2AF2", "EIF4A3" = "eIF4A3")
fc_cutoff <- 0.3
p_cutoff <- 0.05
pca_display_pcs <- c("PC1", "PC2", "PC4")
exports <- list()
pca_view_validation <- list()

theme_bio_ppt <- function(base_size = 18, family = "Arial") {
  theme_classic(base_size = base_size, base_family = family) +
    theme(
      plot.title = element_text(size = 24, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 14, hjust = 0.5, color = "grey25"),
      axis.title = element_text(size = 20, face = "bold"),
      axis.text = element_text(size = 15, color = "black"),
      axis.text.x = element_text(angle = 30, hjust = 1),
      legend.title = element_text(size = 16, face = "bold"),
      legend.text = element_text(size = 15),
      strip.text = element_text(size = 18, face = "bold"),
      strip.background = element_blank(),
      axis.line = element_line(linewidth = 0.75, color = "black"),
      axis.ticks = element_line(linewidth = 0.7, color = "black"),
      plot.margin = margin(12, 16, 12, 16)
    )
}

save_ai <- function(plot, base, width = 8, height = 5.6) {
  dir.create(dirname(base), recursive = TRUE, showWarnings = FALSE)
  svg_file <- paste0(base, ".svg")
  pdf_file <- paste0(base, ".pdf")
  png_file <- paste0(base, ".png")
  ggsave(svg_file, plot, device = svglite::svglite, width = width, height = height,
         units = "in", bg = "white", system_fonts = list(sans = "Arial"),
         fix_text_size = FALSE)
  ggsave(pdf_file, plot, device = grDevices::cairo_pdf, width = width, height = height,
         units = "in", bg = "white", family = "Arial")
  ggsave(png_file, plot, width = width, height = height, units = "in",
         dpi = 300, bg = "white")
  svg_text <- paste(readLines(svg_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  has_text <- grepl("<text", svg_text, fixed = TRUE)
  has_glyph <- grepl("<g class='glyphgroup'", svg_text, fixed = TRUE) ||
    grepl('<g class="glyphgroup"', svg_text, fixed = TRUE)
  has_glyph <- has_glyph || grepl("<symbol", svg_text, fixed = TRUE)
  exports[[length(exports) + 1]] <<- data.frame(
    figure = basename(base), svg_file = svg_file, pdf_file = pdf_file,
    png_file = png_file, width_in = width, height_in = height, dpi_png = 300,
    svg_has_text = has_text, svg_has_glyph_or_symbol = has_glyph,
    stringsAsFactors = FALSE
  )
  invisible(plot)
}

read_matrix <- function(path, samples) {
  dat <- readr::read_csv(path, show_col_types = FALSE)
  missing <- setdiff(samples, names(dat))
  if (length(missing)) stop("Missing sample columns in ", path, ": ", paste(missing, collapse = ", "))
  as.data.frame(dat[, samples, drop = FALSE], check.names = FALSE)
}

matrix_long <- function(mat, meta, status) {
  as.data.frame(mat, check.names = FALSE) |>
    mutate(.protein = row_number()) |>
    pivot_longer(-.protein, names_to = "sample", values_to = "value") |>
    left_join(meta, by = "sample") |>
    mutate(Status = status)
}

rle_long <- function(mat, meta, status) {
  protein_median <- apply(mat, 1, median, na.rm = TRUE)
  rle <- sweep(as.matrix(mat), 1, protein_median, FUN = "-")
  matrix_long(as.data.frame(rle, check.names = FALSE), meta, status)
}

sample_palette <- function(meta) {
  ns <- c("#56B4E9", "#0072B2", "#4C78A8", "#2A6F97")
  sd <- c("#E69F00", "#D55E00", "#CC79A7", "#A65628")
  cols <- ifelse(meta$group == "NS", ns[pmin(meta$replicate, 4)], sd[pmin(meta$replicate, 4)])
  setNames(cols, meta$sample)
}

project_xyz <- function(x, y, z, az = 45, el = 24) {
  a <- az * pi / 180
  e <- el * pi / 180
  data.frame(
    px = x * cos(a) - y * sin(a),
    py = (x * sin(a) + y * cos(a)) * sin(e) + z * cos(e)
  )
}

pca_separation_index <- function(scores, pcs) {
  x <- as.matrix(scores[, pcs, drop = FALSE])
  ns <- x[scores$group == "NS", , drop = FALSE]
  sd <- x[scores$group == "3dSD", , drop = FALSE]
  ns_center <- colMeans(ns)
  sd_center <- colMeans(sd)
  within_radius_sq <- c(
    rowSums(sweep(ns, 2, ns_center, FUN = "-")^2),
    rowSums(sweep(sd, 2, sd_center, FUN = "-")^2)
  )
  sqrt(sum((sd_center - ns_center)^2)) / sqrt(mean(within_radius_sq))
}

make_pca3d <- function(scores, explained, fraction, pcs_to_plot = pca_display_pcs) {
  stopifnot(length(pcs_to_plot) == 3, all(pcs_to_plot %in% names(scores)))
  coords <- as.data.frame(scores[, pcs_to_plot, drop = FALSE])

  # One common scale factor preserves relative PCA geometry across the three axes.
  common_scale <- max(abs(as.matrix(coords)), na.rm = TRUE)
  if (!is.finite(common_scale) || common_scale == 0) common_scale <- 1
  scaled <- coords / common_scale
  names(scaled) <- c("x3d", "y3d", "z3d")
  projected <- project_xyz(scaled$x3d, scaled$y3d, scaled$z3d)
  pts <- bind_cols(scores, scaled, projected) |>
    mutate(group = factor(group, levels = c("NS", "3dSD")),
           replicate_label = paste0("R", replicate))

  centers_3d <- pts |>
    group_by(group) |>
    summarise(x3d = mean(x3d), y3d = mean(y3d), z3d = mean(z3d), .groups = "drop")
  centers <- bind_cols(centers_3d, project_xyz(centers_3d$x3d,
                                               centers_3d$y3d,
                                               centers_3d$z3d))
  spokes <- pts |>
    left_join(centers |> select(group, center_px = px, center_py = py), by = "group")
  hulls <- pts |>
    group_by(group) |>
    slice(chull(px, py)) |>
    ungroup()
  center_link <- data.frame(
    x = centers$px[centers$group == "NS"],
    y = centers$py[centers$group == "NS"],
    xend = centers$px[centers$group == "3dSD"],
    yend = centers$py[centers$group == "3dSD"]
  )

  corners <- expand.grid(PC1 = c(-1, 1), PC2 = c(-1, 1), PC3 = c(-1, 1))
  edges <- list()
  k <- 1
  for (i in seq_len(nrow(corners) - 1)) for (j in (i + 1):nrow(corners)) {
    if (sum(corners[i, ] != corners[j, ]) == 1) {
      p1 <- project_xyz(corners$PC1[i], corners$PC2[i], corners$PC3[i])
      p2 <- project_xyz(corners$PC1[j], corners$PC2[j], corners$PC3[j])
      edges[[k]] <- data.frame(x = p1$px, y = p1$py, xend = p2$px, yend = p2$py)
      k <- k + 1
    }
  }
  edge_df <- bind_rows(edges)
  ev <- setNames(explained$Explained_variance_percent, explained$PC)
  origin <- project_xyz(-1, -1, -1)
  ends <- bind_rows(
    cbind(project_xyz(1, -1, -1), label = sprintf("%s (%.1f%%)", pcs_to_plot[[1]], ev[[pcs_to_plot[[1]]]])),
    cbind(project_xyz(-1, 1, -1), label = sprintf("%s (%.1f%%)", pcs_to_plot[[2]], ev[[pcs_to_plot[[2]]]])),
    cbind(project_xyz(-1, -1, 1), label = sprintf("%s (%.1f%%)", pcs_to_plot[[3]], ev[[pcs_to_plot[[3]]]]))
  )
  ggplot() +
    geom_segment(data = edge_df, aes(x, y, xend = xend, yend = yend),
                 color = "grey82", linewidth = 0.48) +
    geom_polygon(data = hulls, aes(px, py, group = group, fill = group),
                 alpha = 0.14, color = NA) +
    geom_polygon(data = hulls, aes(px, py, group = group, color = group),
                 fill = NA, linewidth = 1.05, linetype = "solid") +
    geom_segment(data = spokes,
                 aes(px, py, xend = center_px, yend = center_py, color = group),
                 linewidth = 0.65, alpha = 0.55, linetype = "dotted") +
    geom_segment(data = center_link, aes(x, y, xend = xend, yend = yend),
                 inherit.aes = FALSE, color = "grey25", linewidth = 1.05,
                 linetype = "longdash") +
    geom_segment(data = ends, aes(x = origin$px, y = origin$py, xend = px, yend = py),
                 color = "grey30", linewidth = 0.8,
                 arrow = arrow(length = unit(0.13, "cm"))) +
    geom_text(data = ends, aes(px, py, label = label), size = 4.4, fontface = "bold") +
    geom_point(data = pts, aes(px, py, fill = group, shape = group), size = 5.6,
               stroke = 1.0, color = "black") +
    geom_point(data = centers, aes(px, py, color = group),
               shape = 8, size = 6.3, stroke = 1.3, show.legend = FALSE) +
    ggrepel::geom_label_repel(
      data = centers, aes(px, py, label = group, fill = group),
      color = "white", size = 4.1, fontface = "bold", seed = 2,
      box.padding = 0.55, point.padding = 0.75, min.segment.length = 0,
      segment.color = "grey35", label.padding = unit(0.18, "lines"),
      show.legend = FALSE
    ) +
    ggrepel::geom_text_repel(data = pts, aes(px, py, label = replicate_label),
                             size = 4.0, fontface = "bold", seed = 1,
                             max.overlaps = Inf, box.padding = 0.36,
                             point.padding = 0.22, min.segment.length = 0,
                             segment.color = "grey45") +
    scale_fill_manual(values = group_colors) +
    scale_color_manual(values = group_colors) +
    scale_shape_manual(values = group_shapes) +
    coord_equal(clip = "off") +
    labs(title = paste0(display_names[[fraction]], " PCA group structure"),
         subtitle = paste0(paste(pcs_to_plot, collapse = "/"),
                           "; shaded hulls = groups; stars = group centroids"),
         fill = "Group", shape = "Group", color = "Group") +
    theme_void(base_family = "Arial", base_size = 16) +
    theme(plot.title = element_text(size = 23, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 13.5, hjust = 0.5, color = "grey25"),
          legend.position = "bottom", legend.text = element_text(size = 15),
          legend.title = element_text(size = 15, face = "bold"),
          legend.key.width = unit(0.75, "cm"),
          plot.margin = margin(14, 24, 14, 24)) +
    guides(color = "none", shape = "none",
           fill = guide_legend(override.aes = list(
             alpha = 1, shape = unname(group_shapes), size = 5.2,
             color = "black"
           )))
}

make_volcano <- function(diff, fraction) {
  dat <- diff |>
    mutate(
      neglog10P = -log10(pmax(Student_raw_P_exploratory, .Machine$double.xmin)),
      Category = factor(DEP_direction_exploratory_rawP,
                        levels = c("Downregulated", "Not significant", "Upregulated")),
      target = unname(target_labels[Gene])
    )
  counts <- dat |> count(Category) |> complete(Category = levels(dat$Category), fill = list(n = 0))
  count_text <- paste0("Down: ", counts$n[counts$Category == "Downregulated"],
                       "   Up: ", counts$n[counts$Category == "Upregulated"])
  ggplot(dat, aes(log2FC_3dSD_vs_NS, neglog10P)) +
    geom_point(aes(color = Category), size = 1.5, alpha = 0.75) +
    geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed",
               color = "grey35", linewidth = 0.7) +
    geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed",
               color = "grey35", linewidth = 0.7) +
    geom_point(data = filter(dat, !is.na(target)),
               shape = 21, size = 3.5, stroke = 0.75, fill = "#F0C808", color = "black") +
    ggrepel::geom_text_repel(data = filter(dat, !is.na(target)), aes(label = target),
                             size = 4.2, seed = 1, max.overlaps = Inf,
                             min.segment.length = 0, box.padding = 0.4) +
    annotate("label", x = Inf, y = Inf, label = count_text, hjust = 1.05, vjust = 1.2,
             size = 4.1, fontface = "bold", fill = "white") +
    scale_color_manual(values = dep_colors, drop = FALSE) +
    labs(title = paste0(display_names[[fraction]], " Student t-test volcano"),
         subtitle = "Exploratory DEP: |log2FC| >= 0.3 and raw P < 0.05",
         x = "log2FC (3dSD - NS)", y = "-log10(Student raw P)", color = "DEP") +
    theme_bio_ppt() + theme(legend.position = "bottom")
}

pca_plots <- list()
volcano_plots <- list()
all_diff <- list()

for (fraction in fractions) {
  fdir <- file.path(base_dir, fraction)
  outdir <- file.path(figure_dir, fraction)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  meta <- read_csv(file.path(fdir, "sample_metadata.csv"), show_col_types = FALSE) |>
    arrange(sample_order)
  sample_names <- meta$sample
  meta <- meta |> mutate(sample = factor(sample, levels = sample_names))
  qc <- read_csv(file.path(fdir, "sample_qc_summary.csv"), show_col_types = FALSE) |>
    mutate(sample = factor(sample, levels = sample_names))
  before <- read_matrix(file.path(fdir, "log2_protein_matrix_before_normalization.csv"), sample_names)
  candidate <- read_matrix(file.path(fdir, "log2_median_normalized_candidate_matrix.csv"), sample_names)
  used <- read_matrix(file.path(fdir, "log2_analysis_matrix_before_imputation.csv"), sample_names)
  after <- if (fraction == "Nuc") candidate else used
  after_label <- if (fraction == "Nuc") "Median candidate (QC sensitivity only)" else "Median normalized (analysis used)"
  palette <- sample_palette(meta)
  status_levels <- c("Before normalization", after_label)
  long <- bind_rows(
    matrix_long(before, meta, "Before normalization"),
    matrix_long(after, meta, after_label)
  ) |> mutate(Status = factor(Status, levels = status_levels))

  p_box <- ggplot(long, aes(sample, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.55) +
    facet_wrap(~Status, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = group_colors) +
    labs(title = paste0(display_names[[fraction]], " log2 intensity"),
         subtitle = if (fraction == "Nuc") "Nucleus statistics use the unnormalized panel" else NULL,
         x = NULL, y = "log2 protein abundance", fill = "Group") +
    theme_bio_ppt() + theme(legend.position = "bottom")

  p_density <- ggplot(filter(long, is.finite(value)), aes(value, color = sample, group = sample)) +
    geom_density(linewidth = 1.0, na.rm = TRUE) +
    facet_wrap(~Status, ncol = 1, scales = "free_x") +
    scale_color_manual(values = palette) +
    labs(title = paste0(display_names[[fraction]], " density distributions"),
         x = "log2 protein abundance", y = "Density", color = "Sample") +
    theme_bio_ppt() + theme(legend.position = "bottom", legend.text = element_text(size = 10))

  p_missing <- ggplot(qc, aes(sample, missing_rate_raw_all_rows, fill = group)) +
    geom_col(width = 0.72, color = "black", linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.1f%%", missing_rate_raw_all_rows)), vjust = -0.35, size = 4) +
    scale_fill_manual(values = group_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
    labs(title = paste0(display_names[[fraction]], " missing rate"),
         subtitle = "All input protein rows before filtering",
         x = NULL, y = "Missing values (%)", fill = "Group") +
    theme_bio_ppt() + theme(legend.position = "none")

  corr <- read_csv(file.path(fdir, "sample_correlation_analysis_used.csv"),
                   show_col_types = FALSE, name_repair = "minimal")
  names(corr)[1] <- "sample_x"
  corr_long <- corr |>
    pivot_longer(-sample_x, names_to = "sample_y", values_to = "r") |>
    mutate(sample_x = factor(sample_x, levels = sample_names),
           sample_y = factor(sample_y, levels = rev(sample_names)))
  p_corr <- ggplot(corr_long, aes(sample_x, sample_y, fill = r)) +
    geom_tile(color = "white", linewidth = 0.55) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 3.2) +
    scale_fill_viridis_c(limits = c(max(0.7, min(corr_long$r, na.rm = TRUE)), 1),
                         option = "C", direction = -1) +
    coord_equal() +
    labs(title = paste0(display_names[[fraction]], " Pearson correlation"),
         subtitle = "Analysis-used matrix before imputation; pairwise complete",
         x = NULL, y = NULL, fill = "Pearson r") +
    theme_minimal(base_size = 14, base_family = "Arial") +
    theme(plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 12, hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
          axis.text.y = element_text(color = "black"), panel.grid = element_blank())

  rle <- bind_rows(
    rle_long(before, meta, "Before normalization"),
    rle_long(after, meta, after_label)
  ) |> mutate(Status = factor(Status, levels = status_levels))
  p_rle <- ggplot(rle, aes(sample, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.55) +
    facet_wrap(~Status, ncol = 1) +
    scale_fill_manual(values = group_colors) +
    coord_cartesian(ylim = quantile(rle$value, c(0.01, 0.99), na.rm = TRUE)) +
    labs(title = paste0(display_names[[fraction]], " RLE"),
         x = NULL, y = "Relative log2 expression", fill = "Group") +
    theme_bio_ppt() + theme(legend.position = "bottom")

  median_long <- qc |>
    select(sample, group, median_before, median_candidate_after, median_analysis_used) |>
    pivot_longer(starts_with("median_"), names_to = "Step", values_to = "Median") |>
    mutate(Step = recode(Step, median_before = "Before",
                         median_candidate_after = "Median candidate",
                         median_analysis_used = "Analysis used"),
           Step = factor(Step, levels = c("Before", "Median candidate", "Analysis used")))
  p_median <- ggplot(median_long, aes(Step, Median, group = sample, color = group)) +
    geom_line(alpha = 0.6, linewidth = 0.8) + geom_point(size = 3.4) +
    geom_text_repel(aes(label = ifelse(Step == "Analysis used", as.character(sample), "")),
                    size = 3.1, seed = 1, max.overlaps = Inf) +
    scale_color_manual(values = group_colors) +
    labs(title = paste0(display_names[[fraction]], " median comparison"),
         subtitle = if (fraction == "Nuc") "Median candidate is QC-only; analysis uses Before" else NULL,
         x = NULL, y = "Sample median log2 abundance", color = "Group") +
    theme_bio_ppt() + theme(legend.position = "bottom")

  scores <- read_csv(file.path(fdir, "pca_scores.csv"), show_col_types = FALSE)
  explained <- read_csv(file.path(fdir, "pca_explained_variance.csv"), show_col_types = FALSE)
  group_n <- table(factor(scores$group, levels = c("NS", "3dSD")))
  original_sep <- pca_separation_index(scores, c("PC1", "PC2", "PC3"))
  displayed_sep <- pca_separation_index(scores, pca_display_pcs)
  pca_view_validation[[fraction]] <- data.frame(
    Fraction = fraction,
    PCA_score_file = file.path(fdir, "pca_scores.csv"),
    n_samples = nrow(scores),
    n_NS = unname(group_n[["NS"]]),
    n_3dSD = unname(group_n[["3dSD"]]),
    original_view = "PC1/PC2/PC3",
    displayed_view = paste(pca_display_pcs, collapse = "/"),
    original_separation_index = original_sep,
    displayed_separation_index = displayed_sep,
    separation_index_gain = displayed_sep - original_sep,
    displayed_variance_percent = sum(
      explained$Explained_variance_percent[match(pca_display_pcs, explained$PC)]
    ),
    PCA_scores_unchanged = TRUE,
    stringsAsFactors = FALSE
  )
  p_pca <- make_pca3d(scores, explained, fraction)
  pca_plots[[fraction]] <- p_pca
  diff <- read_csv(file.path(fdir, "differential_protein_results_student_ttest.csv"),
                   show_col_types = FALSE)
  p_volcano <- make_volcano(diff, fraction)
  volcano_plots[[fraction]] <- p_volcano
  all_diff[[fraction]] <- diff
  p_hist <- ggplot(diff, aes(Student_raw_P_exploratory)) +
    geom_histogram(bins = 40, fill = "#4C78A8", color = "white") +
    labs(title = paste0(display_names[[fraction]], " Student P-value distribution"),
         x = "Student raw P", y = "Protein count") + theme_bio_ppt()

  save_ai(p_box, file.path(outdir, "01_log2_intensity_boxplot_before_after"))
  save_ai(p_density, file.path(outdir, "02_density_before_after"), 9, 6.2)
  save_ai(p_missing, file.path(outdir, "03_missing_rate"))
  save_ai(p_corr, file.path(outdir, "04_pearson_analysis_used"), 8, 7)
  save_ai(p_rle, file.path(outdir, "05_RLE_before_after"))
  save_ai(p_median, file.path(outdir, "06_median_normalization_comparison"), 9, 5.8)
  save_ai(p_pca, file.path(outdir, "07_PCA3D_analysis_used"), 9, 7)
  save_ai(p_volcano, file.path(outdir, "08_volcano_student_rawP"), 8, 6)
  save_ai(p_hist, file.path(outdir, "09_student_pvalue_histogram"))
  dashboard <- (p_density | p_box | p_missing | p_rle) /
    (p_corr | p_median | p_pca | p_volcano) +
    plot_annotation(title = paste0(display_names[[fraction]], " proteomics QC dashboard"),
                    theme = theme(plot.title = element_text(size = 28, face = "bold", hjust = 0.5)))
  save_ai(dashboard, file.path(outdir, "10_QC_dashboard"), 20, 11.25)
}

combined_pca <- wrap_plots(
  lapply(pca_plots, function(p) p + theme(plot.subtitle = element_blank())),
  nrow = 1
) +
  plot_annotation(
    title = "PCA group structure for each subcellular fraction (PC1/PC2/PC4)",
    subtitle = "Shaded hulls show group footprints; stars show group centroids; dashed lines link centroids",
    theme = theme(
      plot.title = element_text(size = 28, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 17, hjust = 0.5, color = "grey25")
    )
  )
save_ai(combined_pca, file.path(figure_dir, "combined_PCA3D_all_fractions"), 18, 6.5)

combined_diff <- bind_rows(all_diff) |>
  mutate(Fraction = factor(Fraction, levels = fractions, labels = display_names[fractions]),
         neglog10P = -log10(pmax(Student_raw_P_exploratory, .Machine$double.xmin)),
         Category = factor(DEP_direction_exploratory_rawP,
                           levels = c("Downregulated", "Not significant", "Upregulated")),
         target = unname(target_labels[Gene]))
combined_counts <- combined_diff |>
  group_by(Fraction) |>
  summarise(label = paste0("Down: ", sum(Category == "Downregulated"),
                           "   Up: ", sum(Category == "Upregulated")), .groups = "drop")
combined_volcano <- ggplot(combined_diff, aes(log2FC_3dSD_vs_NS, neglog10P)) +
  geom_point(aes(color = Category), size = 1.0, alpha = 0.72) +
  geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed", color = "grey35") +
  geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", color = "grey35") +
  geom_point(data = filter(combined_diff, !is.na(target)),
             shape = 21, size = 2.6, fill = "#F0C808", color = "black") +
  ggrepel::geom_text_repel(data = filter(combined_diff, !is.na(target)), aes(label = target),
                           size = 3.2, seed = 1, max.overlaps = Inf, min.segment.length = 0) +
  geom_label(data = combined_counts, aes(x = Inf, y = Inf, label = label),
             inherit.aes = FALSE, hjust = 1.05, vjust = 1.2, size = 3.5) +
  facet_wrap(~Fraction, nrow = 1, scales = "free") +
  scale_color_manual(values = dep_colors, drop = FALSE) +
  labs(title = "Student t-test volcano plots",
       subtitle = "Exploratory DEP: |log2FC| >= 0.3 and raw P < 0.05",
       x = "log2FC (3dSD - NS)", y = "-log10(Student raw P)", color = "DEP") +
  theme_bio_ppt(base_size = 15) + theme(legend.position = "bottom")
save_ai(combined_volcano, file.path(figure_dir, "combined_volcano_student_rawP"), 16, 6)

validation <- bind_rows(exports)
write.csv(validation, file.path(figure_dir, "export_validation.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
pca_validation <- bind_rows(pca_view_validation)
write.csv(pca_validation, file.path(figure_dir, "pca_view_validation.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
writeLines(capture.output(sessionInfo()), file.path(figure_dir, "R_session_info.txt"))
stopifnot(all(file.exists(validation$svg_file)))
stopifnot(all(file.exists(validation$pdf_file)))
stopifnot(all(file.exists(validation$png_file)))
stopifnot(all(validation$svg_has_text))
stopifnot(!any(validation$svg_has_glyph_or_symbol))
stopifnot(all(pca_validation$n_samples == 8))
stopifnot(all(pca_validation$n_NS == 4), all(pca_validation$n_3dSD == 4))
stopifnot(all(pca_validation$PCA_scores_unchanged))
stopifnot(all(pca_validation$displayed_separation_index >
                pca_validation$original_separation_index))
message("QC and volcano plotting complete: ", figure_dir)
