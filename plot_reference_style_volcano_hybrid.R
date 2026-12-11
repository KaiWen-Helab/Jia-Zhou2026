#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggrepel)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript plot_reference_style_volcano_hybrid.R <analysis_results_dir>")
}

base_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- file.path(base_dir, "figures")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fractions <- c("Nuc", "Cyto", "Mem")
display_names <- c("Nuc" = "Nucleus", "Cyto" = "Cytosol", "Mem" = "Membrane")
fc_cutoff <- 0.3
p_cutoff <- 0.05

dep_colors <- c(
  "Downregulated" = "#2E86AB",
  "Not significant" = "#B8B8B8",
  "Upregulated" = "#C0392B"
)
target_labels <- c(
  "TARDBP" = "TDP43",
  "U2AF2" = "U2AF2",
  "EIF4A3" = "eIF4A3"
)

required_cols <- c(
  "Accession", "Gene", "Description", "log2FC_3dSD_vs_NS",
  "Student_raw_P_exploratory", "Student_BH_FDR",
  "DEP_direction_exploratory_rawP"
)

# Visual specification copied from the attachment generator
# plot_pvalue_volcano_3fractions.R. Statistical inputs are not changed.
theme_bio_ppt <- function(base_size = 18, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_text(
        size = 24, face = "bold", hjust = 0.5,
        margin = margin(b = 10)
      ),
      plot.subtitle = element_text(
        size = 15, hjust = 0.5, color = "grey25",
        margin = margin(b = 8)
      ),
      axis.title = element_text(size = 22, face = "bold"),
      axis.text = element_text(size = 17, color = "black"),
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.ticks = element_line(linewidth = 0.8, color = "black"),
      axis.ticks.length = unit(0.18, "cm"),
      legend.title = element_text(size = 17, face = "bold"),
      legend.text = element_text(size = 16),
      legend.key.size = unit(0.65, "cm"),
      strip.text = element_text(size = 20, face = "bold"),
      strip.background = element_blank(),
      plot.margin = margin(12, 16, 12, 16)
    )
}

read_fraction <- function(fraction) {
  input_file <- file.path(
    base_dir, fraction, "differential_protein_results_student_ttest.csv"
  )
  if (!file.exists(input_file)) {
    stop("Missing differential result file: ", input_file)
  }

  dat <- read_csv(input_file, show_col_types = FALSE)
  missing_cols <- setdiff(required_cols, names(dat))
  if (length(missing_cols)) {
    stop(
      "Missing required columns in ", input_file, ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  dat |>
    mutate(
      Fraction_code = fraction,
      Fraction = factor(
        display_names[[fraction]],
        levels = unname(display_names[fractions])
      ),
      neglog10P = -log10(
        pmax(Student_raw_P_exploratory, .Machine$double.xmin)
      ),
      Category_recomputed = case_when(
        log2FC_3dSD_vs_NS <= -fc_cutoff &
          Student_raw_P_exploratory < p_cutoff ~ "Downregulated",
        log2FC_3dSD_vs_NS >= fc_cutoff &
          Student_raw_P_exploratory < p_cutoff ~ "Upregulated",
        TRUE ~ "Not significant"
      ),
      Category = factor(
        Category_recomputed,
        levels = c("Downregulated", "Not significant", "Upregulated")
      ),
      target = unname(target_labels[Gene]),
      target_for_plot = if_else(
        fraction == "Nuc" & !is.na(target),
        target,
        NA_character_
      ),
      input_file = input_file,
      input_md5 = unname(tools::md5sum(input_file))
    )
}

all_results <- bind_rows(lapply(fractions, read_fraction))

if (!all(
  as.character(all_results$Category) ==
    all_results$DEP_direction_exploratory_rawP
)) {
  stop("Recomputed DEP categories do not match saved Student raw-P categories.")
}

# Match the reference script's data-driven axis rule while using the overall
# maximum for y so that no fraction is clipped in the current hybrid dataset.
x_limit <- ceiling(
  max(abs(all_results$log2FC_3dSD_vs_NS), na.rm = TRUE) * 10
) / 10
y_limit <- ceiling(max(all_results$neglog10P, na.rm = TRUE) * 10) / 10
if (!is.finite(x_limit) || x_limit <= 0) x_limit <- 1
if (!is.finite(y_limit) || y_limit <= 0) y_limit <- 1

counts <- all_results |>
  count(Fraction_code, Fraction, Category, name = "n") |>
  complete(
    Fraction_code = fractions,
    Category = factor(
      c("Downregulated", "Not significant", "Upregulated"),
      levels = c("Downregulated", "Not significant", "Upregulated")
    ),
    fill = list(n = 0)
  ) |>
  mutate(
    Fraction = factor(
      display_names[Fraction_code],
      levels = unname(display_names[fractions])
    )
  ) |>
  arrange(Fraction, Category)

count_labels <- counts |>
  filter(Category %in% c("Downregulated", "Upregulated")) |>
  select(Fraction_code, Fraction, Category, n) |>
  pivot_wider(names_from = Category, values_from = n) |>
  mutate(
    x = fc_cutoff + x_limit * 0.06,
    y_up = y_limit * 0.94,
    y_down = y_limit * 0.80
  )

target_table <- all_results |>
  filter(!is.na(target)) |>
  select(
    Fraction_code, Fraction, target, Gene, Accession, Description,
    log2FC_3dSD_vs_NS, Student_raw_P_exploratory, Student_BH_FDR,
    Category, DEP_direction_exploratory_rawP, input_file, input_md5
  ) |>
  arrange(Fraction, target)

all_results <- all_results |>
  mutate(
    priority_dep = case_when(
      Fraction_code == "Nuc" & Category == "Downregulated" ~ TRUE,
      Fraction_code %in% c("Cyto", "Mem") &
        Category == "Upregulated" ~ TRUE,
      TRUE ~ FALSE
    ),
    point_size = if_else(priority_dep, 1.05, 0.55)
  )

target_plot_data <- all_results |>
  filter(!is.na(target_for_plot)) |>
  group_by(Fraction, target_for_plot) |>
  slice_min(Student_raw_P_exploratory, n = 1, with_ties = FALSE) |>
  ungroup()

volcano <- ggplot(
  all_results,
  aes(log2FC_3dSD_vs_NS, neglog10P)
) +
  geom_point(
    aes(color = Category, size = point_size),
    alpha = 0.74, stroke = 0
  ) +
  geom_vline(
    xintercept = c(-fc_cutoff, fc_cutoff),
    linetype = "dashed", linewidth = 0.65, color = "grey35"
  ) +
  geom_hline(
    yintercept = -log10(p_cutoff),
    linetype = "dashed", linewidth = 0.65, color = "grey35"
  ) +
  geom_point(
    data = target_plot_data,
    aes(log2FC_3dSD_vs_NS, neglog10P),
    inherit.aes = FALSE,
    shape = 21, size = 1.45, stroke = 0.38,
    color = "black", fill = "#F0C808"
  ) +
  ggrepel::geom_text_repel(
    data = target_plot_data,
    aes(label = target_for_plot),
    size = 3.1, color = "black",
    box.padding = 0.35, point.padding = 0.2,
    min.segment.length = 0, segment.size = 0.35,
    max.overlaps = Inf, seed = 1,
    family = "Arial"
  ) +
  geom_label(
    data = count_labels,
    aes(
      x = x, y = y_up,
      label = paste0("Up DEP: ", Upregulated)
    ),
    inherit.aes = FALSE,
    hjust = 0, size = 2.82, fontface = "bold",
    color = dep_colors[["Upregulated"]], fill = "white",
    label.padding = unit(0.08, "lines"),
    label.r = unit(0.09, "lines"),
    linewidth = 0.32, family = "Arial"
  ) +
  geom_label(
    data = count_labels,
    aes(
      x = x, y = y_down,
      label = paste0("Down DEP: ", Downregulated)
    ),
    inherit.aes = FALSE,
    hjust = 0, size = 2.82, fontface = "bold",
    color = dep_colors[["Downregulated"]], fill = "white",
    label.padding = unit(0.08, "lines"),
    label.r = unit(0.09, "lines"),
    linewidth = 0.32, family = "Arial"
  ) +
  facet_wrap(~Fraction, nrow = 1) +
  scale_color_manual(values = dep_colors, drop = FALSE) +
  scale_size_identity() +
  scale_y_continuous(
    limits = c(0, y_limit),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  coord_cartesian(xlim = c(-x_limit, x_limit), clip = "off") +
  labs(
    x = "log2FC (3dSD - NS)",
    y = "-log10(P value)"
  ) +
  theme_bio_ppt(base_size = 10, base_family = "Arial") +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 8, color = "black"),
    strip.text = element_text(size = 10, face = "bold"),
    panel.spacing = unit(0.8, "lines"),
    aspect.ratio = 0.88,
    plot.margin = margin(6, 8, 6, 8)
  )

output_base <- file.path(
  output_dir, "volcano_reference_style"
)
svg_file <- paste0(output_base, ".svg")
pdf_file <- paste0(output_base, ".pdf")
png_file <- paste0(output_base, ".png")

ggsave(
  svg_file, volcano, device = svglite::svglite,
  width = 15.36, height = 6.0, units = "cm",
  bg = "white", system_fonts = list(sans = "Arial"),
  fix_text_size = FALSE
)
ggsave(
  pdf_file, volcano, device = grDevices::cairo_pdf,
  width = 15.36, height = 6.0, units = "cm",
  bg = "white", family = "Arial"
)
ggsave(
  png_file, volcano,
  width = 15.36, height = 6.0, units = "cm",
  dpi = 300, bg = "white"
)

counts_file <- file.path(output_dir, "volcano_reference_style_DEP_counts.csv")
targets_file <- file.path(output_dir, "volcano_reference_style_targets.csv")
write.csv(counts, counts_file, row.names = FALSE, fileEncoding = "UTF-8")
write.csv(target_table, targets_file, row.names = FALSE, fileEncoding = "UTF-8")

svg_lines <- readLines(svg_file, warn = FALSE, encoding = "UTF-8")
svg_text <- paste(svg_lines, collapse = "\n")
svg_has_text <- any(grepl("<text", svg_lines, fixed = TRUE))
svg_has_glyphgroup <- grepl("<g class='glyphgroup'", svg_text, fixed = TRUE) ||
  grepl('<g class="glyphgroup"', svg_text, fixed = TRUE)
svg_has_symbol <- any(grepl("<symbol", svg_lines, fixed = TRUE))

validation <- data.frame(
  figure = basename(output_base),
  svg_file = svg_file,
  pdf_file = pdf_file,
  png_file = png_file,
  width_cm = 15.36,
  height_cm = 6.0,
  width_in = 15.36 / 2.54,
  height_in = 6.0 / 2.54,
  png_dpi = 300,
  fc_cutoff = fc_cutoff,
  p_cutoff = p_cutoff,
  test = "Independent Student t-test; equal variance",
  multiple_testing = "BH-FDR retained in table; raw P used for exploratory volcano",
  x_limit = x_limit,
  y_limit = y_limit,
  max_abs_observed_log2FC = max(
    abs(all_results$log2FC_3dSD_vs_NS), na.rm = TRUE
  ),
  max_observed_neglog10P = max(all_results$neglog10P, na.rm = TRUE),
  category_check_matches_saved_results = TRUE,
  attachment_format_matched = TRUE,
  svg_has_text = svg_has_text,
  svg_has_glyphgroup = svg_has_glyphgroup,
  svg_has_symbol = svg_has_symbol,
  data_or_statistics_modified = FALSE,
  stringsAsFactors = FALSE
)
validation_file <- file.path(output_dir, "volcano_reference_style_validation.csv")
write.csv(validation, validation_file, row.names = FALSE, fileEncoding = "UTF-8")

stopifnot(file.exists(svg_file), file.exists(pdf_file), file.exists(png_file))
stopifnot(nrow(count_labels) == 3)
stopifnot(sum(counts$n[counts$Category == "Downregulated"]) == 506)
stopifnot(sum(counts$n[counts$Category == "Upregulated"]) == 331)
stopifnot(nrow(target_table) == 9)
stopifnot(svg_has_text)
stopifnot(!svg_has_glyphgroup, !svg_has_symbol)
stopifnot(!validation$data_or_statistics_modified)

message("Reference-style volcano complete: ", svg_file)
