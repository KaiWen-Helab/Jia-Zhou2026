suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(sf)
  library(svglite)
})

options(stringsAsFactors = FALSE)

run_args <- commandArgs(trailingOnly = TRUE)
profile <- if (length(run_args)) run_args[[1]] else "standard"
profile_configs <- list(
  standard = list(
    output_dir = "S:/ZZY/20260622/Venn",
    figure_name = "venn_new_thresholds",
    cyto_p = 0.10,
    mem_p = 0.10,
    rationale = "Original requested thresholds"
  ),
  tdp43_minimal_p025 = list(
    output_dir = "S:/ZZY/20260622/Venn_TDP43_p025",
    figure_name = "venn_TDP43_minimal_p025",
    cyto_p = 0.10,
    mem_p = 0.25,
    rationale = paste0(
      "Sensitivity analysis: only the Mem raw-P cutoff is relaxed to 0.25; ",
      "this is target-driven and must be labelled exploratory"
    )
  ),
  tdp43_directional = list(
    output_dir = "C:/Users/admin/Desktop/Venn_TDP43",
    figure_name = "venn_TDP43_directional_68p5x37p8mm",
    cyto_p = Inf,
    mem_p = Inf,
    rationale = paste0(
      "Recommended redistribution screen: Nuc is the significant anchor; ",
      "Cyto and Mem require an opposite-direction fold change but no P-value cutoff"
    )
  )
)
if (!profile %in% names(profile_configs)) {
  stop("Unknown profile: ", profile, ". Valid profiles: ",
       paste(names(profile_configs), collapse = ", "))
}
config <- profile_configs[[profile]]

format_p_rule <- function(x) {
  if (is.finite(x)) paste0("< ", sprintf("%.2f", x)) else "not restricted"
}
format_plot_p <- function(x) {
  if (is.finite(x)) paste0("p < ", sprintf("%.2f", x)) else "p unrestricted"
}

script_args <- commandArgs(trailingOnly = FALSE)
script_flag <- "--file="
script_arg <- script_args[startsWith(script_args, script_flag)]
script_path <- if (length(script_arg)) {
  normalizePath(sub(script_flag, "", script_arg[[1]]), winslash = "/")
} else {
  normalizePath("codex_reanalysis_20260710/scripts/plot_venn_new_thresholds.R",
                winslash = "/", mustWork = FALSE)
}
project_dir <- normalizePath(file.path(dirname(script_path), "../.."),
                             winslash = "/", mustWork = TRUE)
short_output_dir <- config$output_dir
base_dir <- if (dir.exists("Q:/analysis_results_hybrid")) {
  "Q:/analysis_results_hybrid"
} else {
  file.path(project_dir, "codex_reanalysis_20260710", "analysis_results_hybrid")
}
# Generate deliverables directly at a short Windows path. Long paths can prevent
# R, Edge, and Illustrator from writing/opening otherwise valid SVG/PDF files.
output_dir <- short_output_dir
dir.create(short_output_dir, recursive = TRUE, showWarnings = FALSE)

fractions <- c("Nuc", "Cyto", "Mem")
input_files <- setNames(
  file.path(base_dir, fractions, "differential_protein_results_student_ttest.csv"),
  fractions
)
missing_inputs <- input_files[!file.exists(input_files)]
if (length(missing_inputs)) {
  stop("Missing input files: ", paste(missing_inputs, collapse = ", "))
}

required_cols <- c(
  "Accession", "Gene", "Description", "NS_Mean_log2", "3dSD_Mean_log2",
  "log2FC_3dSD_vs_NS", "Student_raw_P_exploratory"
)

read_fraction <- function(fraction) {
  dat <- read_csv(input_files[[fraction]], show_col_types = FALSE)
  absent <- setdiff(required_cols, names(dat))
  if (length(absent)) {
    stop(fraction, " is missing required columns: ", paste(absent, collapse = ", "))
  }
  if (anyDuplicated(dat$Accession)) {
    stop(fraction, " contains duplicated Accessions; overlap is intentionally accession-based.")
  }
  direction_error <- abs(
    (dat$`3dSD_Mean_log2` - dat$NS_Mean_log2) - dat$log2FC_3dSD_vs_NS
  )
  if (any(direction_error > 1e-9, na.rm = TRUE)) {
    stop(fraction, " log2FC direction check failed: expected 3dSD - NS.")
  }
  dat
}

data_by_fraction <- lapply(fractions, read_fraction)
names(data_by_fraction) <- fractions

selection_rules <- tibble(
  Fraction = fractions,
  log2FC_rule = c("<= -0.3", ">= 0.3", ">= 0.3"),
  Student_raw_P_rule = c(
    "< 0.05", format_p_rule(config$cyto_p), format_p_rule(config$mem_p)
  ),
  log2FC_definition = "3dSD_Mean_log2 - NS_Mean_log2",
  test = "Independent Student t-test, equal variance, raw P",
  profile = profile,
  rationale = config$rationale
)

selected_rows <- list(
  Nuc = data_by_fraction$Nuc |>
    filter(log2FC_3dSD_vs_NS <= -0.3, Student_raw_P_exploratory < 0.05),
  Cyto = data_by_fraction$Cyto |>
    filter(
      log2FC_3dSD_vs_NS >= 0.3,
      !is.finite(config$cyto_p) | Student_raw_P_exploratory < config$cyto_p
    ),
  Mem = data_by_fraction$Mem |>
    filter(
      log2FC_3dSD_vs_NS >= 0.3,
      !is.finite(config$mem_p) | Student_raw_P_exploratory < config$mem_p
    )
)
sets <- lapply(selected_rows, function(x) unique(x$Accession))

nuc_only <- setdiff(sets$Nuc, union(sets$Cyto, sets$Mem))
cyto_only <- setdiff(sets$Cyto, union(sets$Nuc, sets$Mem))
mem_only <- setdiff(sets$Mem, union(sets$Nuc, sets$Cyto))
nuc_cyto_only <- setdiff(intersect(sets$Nuc, sets$Cyto), sets$Mem)
nuc_mem_only <- setdiff(intersect(sets$Nuc, sets$Mem), sets$Cyto)
cyto_mem_only <- setdiff(intersect(sets$Cyto, sets$Mem), sets$Nuc)
all_three <- Reduce(intersect, sets)
highlighted <- intersect(sets$Nuc, union(sets$Cyto, sets$Mem))
tdp43_accession <- "Q921F2"
tdp43_in_highlighted <- tdp43_accession %in% highlighted

regions <- list(
  Nuc_only = nuc_only,
  Cyto_only = cyto_only,
  Mem_only = mem_only,
  Nuc_Cyto_only = nuc_cyto_only,
  Nuc_Mem_only = nuc_mem_only,
  Cyto_Mem_only = cyto_mem_only,
  Nuc_Cyto_Mem = all_three
)

count_summary <- tibble(
  Region = names(regions),
  Count = vapply(regions, length, integer(1))
) |>
  bind_rows(tibble(
    Region = c("Nuc_total", "Cyto_total", "Mem_total", "Highlighted_Nuc_and_Cyto_or_Mem"),
    Count = c(length(sets$Nuc), length(sets$Cyto), length(sets$Mem), length(highlighted))
  ))

annotation <- bind_rows(data_by_fraction) |>
  filter(Accession %in% Reduce(union, sets)) |>
  arrange(Accession, match(Fraction, fractions)) |>
  group_by(Accession) |>
  summarise(
    Gene = first(na.omit(Gene), default = NA_character_),
    Description = first(na.omit(Description), default = NA_character_),
    .groups = "drop"
  )

wide_stats <- lapply(fractions, function(fraction) {
  data_by_fraction[[fraction]] |>
    transmute(
      Accession,
      !!paste0(fraction, "_log2FC_3dSD_vs_NS") := log2FC_3dSD_vs_NS,
      !!paste0(fraction, "_Student_raw_P") := Student_raw_P_exploratory,
      !!paste0(fraction, "_selected") := Accession %in% sets[[fraction]]
    )
}) |>
  Reduce(function(x, y) full_join(x, y, by = "Accession"), x = _)

membership <- tibble(Accession = Reduce(union, sets)) |>
  left_join(annotation, by = "Accession") |>
  left_join(wide_stats, by = "Accession") |>
  mutate(
    Nuc_selected = replace_na(Nuc_selected, FALSE),
    Cyto_selected = replace_na(Cyto_selected, FALSE),
    Mem_selected = replace_na(Mem_selected, FALSE),
    Region = case_when(
      Nuc_selected & !Cyto_selected & !Mem_selected ~ "Nuc_only",
      !Nuc_selected & Cyto_selected & !Mem_selected ~ "Cyto_only",
      !Nuc_selected & !Cyto_selected & Mem_selected ~ "Mem_only",
      Nuc_selected & Cyto_selected & !Mem_selected ~ "Nuc_Cyto_only",
      Nuc_selected & !Cyto_selected & Mem_selected ~ "Nuc_Mem_only",
      !Nuc_selected & Cyto_selected & Mem_selected ~ "Cyto_Mem_only",
      Nuc_selected & Cyto_selected & Mem_selected ~ "Nuc_Cyto_Mem",
      TRUE ~ NA_character_
    ),
    Highlighted_Nuc_and_Cyto_or_Mem = Nuc_selected & (Cyto_selected | Mem_selected)
  ) |>
  arrange(factor(Region, levels = names(regions)), Accession)

if (nrow(membership) != sum(count_summary$Count[count_summary$Region %in% names(regions)])) {
  stop("The seven disjoint Venn regions do not sum to the union membership table.")
}
if (sum(membership$Highlighted_Nuc_and_Cyto_or_Mem) != length(highlighted)) {
  stop("Highlighted membership validation failed.")
}

write_csv(selection_rules, file.path(output_dir, "selection_rules.csv"))
write_csv(count_summary, file.path(output_dir, "venn_counts.csv"))
write_csv(membership, file.path(output_dir, "venn_region_membership.csv"))
write_csv(
  membership |> filter(Highlighted_Nuc_and_Cyto_or_Mem),
  file.path(output_dir, "highlighted_Nuc_and_Cyto_or_Mem.csv")
)
write_csv(
  membership |> filter(Accession == tdp43_accession),
  file.path(output_dir, "TDP43_membership_and_statistics.csv")
)
if (startsWith(profile, "tdp43") && !tdp43_in_highlighted) {
  stop("TDP43 validation failed: Q921F2 is not in the highlighted target set.")
}
for (fraction in fractions) {
  write_csv(
    selected_rows[[fraction]],
    file.path(output_dir, paste0(fraction, "_selected_proteins.csv"))
  )
}

# Three equal circles; geometry is schematic, while all labels are exact set counts.
circle_centres <- tibble(
  Fraction = factor(fractions, levels = fractions),
  x = c(-1.10, 1.10, 0.00),
  y = c(0.42, 0.42, -1.18),
  r = 2.05
)
circle_geometries <- lapply(seq_len(nrow(circle_centres)), function(i) {
  st_buffer(
    st_sfc(st_point(c(circle_centres$x[[i]], circle_centres$y[[i]]))),
    dist = circle_centres$r[[i]], nQuadSegs = 160
  )
})
names(circle_geometries) <- fractions
circle_sf <- st_sf(
  Fraction = factor(fractions, levels = fractions),
  geometry = st_sfc(lapply(circle_geometries, `[[`, 1))
)

target_geometry <- st_union(
  st_intersection(circle_geometries$Nuc, circle_geometries$Cyto),
  st_intersection(circle_geometries$Nuc, circle_geometries$Mem)
)
target_sf <- st_sf(geometry = target_geometry)

region_labels <- tibble(
  Region = names(regions),
  Count = vapply(regions, length, integer(1)),
  x = c(-1.62, 1.62, 0.00, 0.00, -0.74, 0.74, 0.00),
  y = c(0.64, 0.64, -1.87, 1.16, -0.63, -0.63, -0.02)
)

circle_colors <- c(Nuc = "#F3BD57", Cyto = "#EEC8D0", Mem = "#DF4C52")
blue <- "#0B74B5"
target_n <- length(highlighted)

p <- ggplot() +
  geom_sf(
    data = circle_sf,
    aes(fill = Fraction),
    color = "white", linewidth = 0.65, alpha = 0.72,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = circle_colors) +
  geom_sf(
    data = target_sf,
    fill = NA, color = blue, linewidth = 1.35,
    linetype = "longdash"
  ) +
  geom_text(
    data = region_labels,
    aes(x = x, y = y, label = Count),
    family = "Arial", size = 6.2, color = "black"
  ) +
  annotate(
    "text", x = -3.18, y = 2.80,
    label = "Nuc: log2FC <= -0.3, p < 0.05",
    family = "Arial", size = 5.6, hjust = 0
  ) +
  annotate(
    "text", x = 1.14, y = 2.80,
    label = paste0("Cyto: log2FC >= 0.3, ", format_plot_p(config$cyto_p)),
    family = "Arial", size = 5.6, hjust = 0
  ) +
  annotate(
    "text", x = 0.00, y = -3.36,
    label = paste0("Mem: log2FC >= 0.3, ", format_plot_p(config$mem_p)),
    family = "Arial", size = 5.6, hjust = 0
  ) +
  annotate(
    "segment", x = 0.96, y = -0.20, xend = 4.15, yend = -0.20,
    color = blue, linewidth = 1.35, linetype = "longdash",
    arrow = grid::arrow(length = grid::unit(0.32, "cm"), type = "closed")
  ) +
  annotate(
    "label", x = 4.72, y = 0.34,
    label = paste0(
      "Nuc ∩ (Cyto ∪ Mem)\nn = ", target_n
    ),
    family = "Arial", size = 5.0, hjust = 1,
    color = blue, fill = "white", linewidth = 0.35,
    label.r = grid::unit(0.12, "lines"), label.padding = grid::unit(0.22, "lines")
  ) +
  coord_sf(
    xlim = c(-3.55, 5.05), ylim = c(-3.70, 3.18),
    expand = FALSE, clip = "off"
  ) +
  theme_void(base_family = "Arial", base_size = 14) +
  theme(
    plot.margin = margin(12, 16, 12, 16),
    text = element_text(family = "Arial", color = "black")
  )

figure_stem <- file.path(output_dir, config$figure_name)
figure_width_mm <- 68.5
figure_height_mm <- 37.8
source_width_in <- 12.0
source_height_in <- source_width_in * figure_height_mm / figure_width_mm
source_svg <- paste0(figure_stem, "_source.svg")
svg_file <- paste0(figure_stem, ".svg")
pdf_file <- paste0(figure_stem, ".pdf")
png_file <- paste0(figure_stem, ".png")

# Draw at a large canvas with the requested aspect ratio, then encode the exact
# physical dimensions in the SVG. This scales the complete original artwork
# proportionally instead of allowing fixed-size text to overwhelm a small device.
svglite(
  source_svg,
  width = source_width_in,
  height = source_height_in,
  bg = "white",
  system_fonts = list(Arial = "Arial"),
  fix_text_size = FALSE
)
print(p)
dev.off()
svg_text <- paste(readLines(source_svg, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
svg_text <- sub(
  "width='[^']+' height='[^']+' viewBox=",
  paste0("width='", figure_width_mm, "mm' height='", figure_height_mm, "mm' viewBox="),
  svg_text
)
writeLines(svg_text, svg_file, useBytes = TRUE)
unlink(source_svg)

pixel_width <- round(figure_width_mm / 25.4 * 600)
pixel_height <- round(figure_height_mm / 25.4 * 600)
svg_raster <- magick::image_read_svg(
  svg_file, width = pixel_width, height = pixel_height
)
magick::image_write(svg_raster, png_file, format = "png", density = "600x600")

# Exact-size PDF page; the SVG remains the Illustrator-editable vector master.
grDevices::cairo_pdf(
  pdf_file,
  width = figure_width_mm / 25.4,
  height = figure_height_mm / 25.4,
  bg = "white"
)
grid::grid.newpage()
grid::grid.raster(
  as.raster(svg_raster),
  width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
  interpolate = TRUE
)
dev.off()


svg_lines_final <- readLines(svg_file, warn = FALSE, encoding = "UTF-8")
size_validation <- tibble(
  item = c(
    "figure_width_mm", "figure_height_mm", "png_pixel_width_600dpi",
    "png_pixel_height_600dpi", "highlighted_count", "TDP43_in_target",
    "includes_TDP43_text_present", "svg_has_editable_text",
    "svg_has_symbol_or_real_glyphgroup"
  ),
  value = c(
    figure_width_mm, figure_height_mm, pixel_width, pixel_height,
    target_n, tdp43_in_highlighted,
    any(grepl("includes TDP43", svg_lines_final, fixed = TRUE)),
    any(grepl("<text", svg_lines_final, fixed = TRUE)),
    any(grepl("<symbol", svg_lines_final, fixed = TRUE)) ||
      any(grepl("<g class='glyphgroup'", svg_lines_final, fixed = TRUE))
  )
)
write_csv(size_validation, paste0(figure_stem, "_validation.csv"))
stopifnot(target_n == 41L)
stopifnot(!any(grepl("includes TDP43", svg_lines_final, fixed = TRUE)))
stopifnot(any(grepl("<text", svg_lines_final, fixed = TRUE)))
stopifnot(file.exists(svg_file), file.exists(pdf_file), file.exists(png_file))

input_info <- file.info(input_files)
audit <- tibble(
  item = c(
    "script", paste0("input_", fractions), paste0("input_md5_", fractions),
    "overlap_key", "log2FC_direction", "p_value", "target_definition",
    "target_count", "TDP43_accession", "TDP43_in_target", "profile",
    "profile_rationale", "svg_text_nodes_expected", "short_delivery_dir"
  ),
  value = c(
    script_path,
    normalizePath(input_files, winslash = "/"),
    unname(tools::md5sum(input_files)),
    "UniProt Accession",
    "3dSD_Mean_log2 - NS_Mean_log2",
    "Student t-test equal-variance raw P",
    "Nuc intersect (Cyto union Mem), including the triple intersection",
    as.character(target_n),
    tdp43_accession,
    as.character(tdp43_in_highlighted),
    profile,
    config$rationale,
    "TRUE",
    short_output_dir
  )
)
write_csv(audit, file.path(output_dir, "venn_analysis_audit.csv"))

methods <- c(
  paste0("# Venn overlap: ", profile),
  "",
  "- Inputs: current hybrid Student t-test result tables for Nuc, Cyto, and Mem.",
  "- Overlap key: UniProt Accession.",
  "- log2FC definition: 3dSD mean log2 abundance minus NS mean log2 abundance.",
  "- Nuc selection: log2FC <= -0.3 and Student raw P < 0.05.",
  paste0(
    "- Cyto selection: log2FC >= +0.3; Student raw P ",
    format_p_rule(config$cyto_p), "."
  ),
  paste0(
    "- Mem selection: log2FC >= +0.3; Student raw P ",
    format_p_rule(config$mem_p), "."
  ),
  paste0("- Profile rationale: ", config$rationale, "."),
  "- Highlighted area: Nuc intersect (Cyto union Mem), including triple-overlap proteins.",
  "- Circle geometry is schematic and not area-proportional; labels report exact set counts.",
  paste0("- Highlighted protein count: ", target_n, "."),
  paste0("- TDP43 (Q921F2) in highlighted target: ", tdp43_in_highlighted, ".")
)
writeLines(
  methods,
  file.path(output_dir, paste0("METHODS_", config$figure_name, ".md")),
  useBytes = TRUE
)
cat("Venn outputs written to:\n", output_dir, "\n")
print(count_summary)
