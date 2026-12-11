#!/usr/bin/env Rscript

# Reproducible two-panel summary for nuclear-decreased proteins that also
# increase in the cytosol and/or membrane fraction.

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(flag, default = NULL) {
  hit <- which(args == flag)
  if (length(hit) && hit[1] < length(args)) args[hit[1] + 1] else default
}

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- if (length(script_file)) {
  dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE))
} else {
  getwd()
}

project_root <- arg_value("--project-root", script_dir)
input_file <- arg_value(
  "--input",
  file.path(
    project_root, "codex_reanalysis_20260710", "analysis_results_hybrid",
    "figures", "venn_new_thresholds", "venn_region_membership.csv"
  )
)
output_dir <- arg_value("--output", file.path(project_root, "outputs"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Enlarge all layout coordinates while retaining a true 10 pt font.
layout_scale <- 1.4

required_packages <- c("grid", "svglite", "ragg")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}
if (!file.exists(input_file)) stop("Input file not found: ", input_file)

required_columns <- c(
  "Accession", "Gene", "Description",
  "Nuc_log2FC_3dSD_vs_NS", "Nuc_Student_raw_P",
  "Cyto_log2FC_3dSD_vs_NS", "Mem_log2FC_3dSD_vs_NS"
)
d <- read.csv(input_file, check.names = FALSE, na.strings = c("NA", "", "NaN"))
missing_columns <- setdiff(required_columns, names(d))
if (length(missing_columns)) stop("Missing required columns: ", paste(missing_columns, collapse = ", "))

numeric_columns <- c(
  "Nuc_log2FC_3dSD_vs_NS", "Nuc_Student_raw_P",
  "Cyto_log2FC_3dSD_vs_NS", "Mem_log2FC_3dSD_vs_NS"
)
numeric_parse_failures <- setNames(integer(length(numeric_columns)), numeric_columns)
for (nm in numeric_columns) {
  raw <- d[[nm]]
  original_nonmissing <- !is.na(raw) & trimws(as.character(raw)) != ""
  parsed <- suppressWarnings(as.numeric(raw))
  numeric_parse_failures[nm] <- sum(original_nonmissing & is.na(parsed))
  d[[nm]] <- parsed
}

# Selection-set membership. A missing non-nuclear value does not meet that
# fraction's increase criterion, but it does not exclude a protein when the
# other fraction meets the criterion. Raw missing heatmap values stay NA.
d$nuc_down <- is.finite(d$Nuc_log2FC_3dSD_vs_NS) &
  is.finite(d$Nuc_Student_raw_P) &
  d$Nuc_log2FC_3dSD_vs_NS <= -0.3 & d$Nuc_Student_raw_P < 0.05
d$cyto_up <- is.finite(d$Cyto_log2FC_3dSD_vs_NS) & d$Cyto_log2FC_3dSD_vs_NS >= 0.3
d$mem_up <- is.finite(d$Mem_log2FC_3dSD_vs_NS) & d$Mem_log2FC_3dSD_vs_NS >= 0.3
d$target <- d$nuc_down & (d$cyto_up | d$mem_up)
d$group <- ifelse(
  d$target & d$cyto_up & d$mem_up, "Cyto + Mem",
  ifelse(
    d$target & d$cyto_up, "Cyto only",
    ifelse(d$target & d$mem_up, "Mem only", NA_character_)
  )
)

expected <- c(
  nuclear_decreased = 183L,
  below_cyto_mem_cutoff = 142L,
  target = 41L,
  cyto_only = 21L,
  mem_only = 14L,
  both = 6L
)
actual <- c(
  nuclear_decreased = sum(d$nuc_down),
  below_cyto_mem_cutoff = sum(d$nuc_down & !d$target),
  target = sum(d$target),
  cyto_only = sum(d$target & d$group == "Cyto only"),
  mem_only = sum(d$target & d$group == "Mem only"),
  both = sum(d$target & d$group == "Cyto + Mem")
)
if (!identical(as.integer(actual), as.integer(expected))) {
  stop(
    "Mandatory count check failed. Actual: ",
    paste(names(actual), actual, sep = "=", collapse = ", "),
    "; expected: ", paste(names(expected), expected, sep = "=", collapse = ", ")
  )
}

target <- d[d$target, , drop = FALSE]
target$Cyto_value_missing <- !is.finite(target$Cyto_log2FC_3dSD_vs_NS)
target$Mem_value_missing <- !is.finite(target$Mem_log2FC_3dSD_vs_NS)
target$missing_heatmap_fields <- vapply(seq_len(nrow(target)), function(i) {
  out <- character()
  if (target$Cyto_value_missing[i]) out <- c(out, "Cyto_log2FC")
  if (target$Mem_value_missing[i]) out <- c(out, "Mem_log2FC")
  paste(out, collapse = ";")
}, character(1))

base_label <- ifelse(
  !is.na(target$Gene) & trimws(target$Gene) != "",
  trimws(target$Gene), target$Accession
)
duplicate_label <- duplicated(base_label) | duplicated(base_label, fromLast = TRUE)
target$display_label <- ifelse(
  duplicate_label,
  paste0(base_label, " | ", target$Accession),
  base_label
)

order_group <- function(x, group_name) {
  idx <- which(x$group == group_name)
  if (group_name == "Cyto only") {
    idx[order(-x$Cyto_log2FC_3dSD_vs_NS[idx], x$Nuc_log2FC_3dSD_vs_NS[idx], x$display_label[idx])]
  } else if (group_name == "Mem only") {
    idx[order(-x$Mem_log2FC_3dSD_vs_NS[idx], x$Nuc_log2FC_3dSD_vs_NS[idx], x$display_label[idx])]
  } else {
    mean_non_nuc <- rowMeans(
      x[idx, c("Cyto_log2FC_3dSD_vs_NS", "Mem_log2FC_3dSD_vs_NS")],
      na.rm = TRUE
    )
    idx[order(-mean_non_nuc, x$Nuc_log2FC_3dSD_vs_NS[idx], x$display_label[idx])]
  }
}

ordered_index <- c(
  order_group(target, "Cyto only"),
  order_group(target, "Mem only"),
  order_group(target, "Cyto + Mem")
)
target <- target[ordered_index, , drop = FALSE]
target$row_order <- seq_len(nrow(target))
target$group_order <- match(target$group, c("Cyto only", "Mem only", "Cyto + Mem"))

used_columns <- c(
  "row_order", "group_order", "group", "display_label",
  "Accession", "Gene", "Description",
  "Nuc_log2FC_3dSD_vs_NS", "Nuc_Student_raw_P",
  "Cyto_log2FC_3dSD_vs_NS", "Mem_log2FC_3dSD_vs_NS",
  "nuc_down", "cyto_up", "mem_up", "target",
  "Cyto_value_missing", "Mem_value_missing", "missing_heatmap_fields"
)
write.csv(
  target[, used_columns],
  file.path(output_dir, "TDP43_overlap_41_used.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  target[, c(
    "row_order", "group_order", "group", "display_label", "Accession", "Gene",
    "Nuc_log2FC_3dSD_vs_NS", "Cyto_log2FC_3dSD_vs_NS", "Mem_log2FC_3dSD_vs_NS"
  )],
  file.path(output_dir, "TDP43_overlap_row_order.csv"),
  row.names = FALSE, na = ""
)

heatmap_columns <- c(
  "Nuc_log2FC_3dSD_vs_NS", "Cyto_log2FC_3dSD_vs_NS", "Mem_log2FC_3dSD_vs_NS"
)
heatmap_labels <- c("Nuc", "Cyto", "Mem")
heatmap_values <- as.matrix(target[, heatmap_columns])
finite_values <- heatmap_values[is.finite(heatmap_values)]
max_abs <- max(abs(finite_values))
q98_abs <- unname(stats::quantile(abs(finite_values), 0.98, na.rm = TRUE))
use_saturation <- max_abs / q98_abs > 1.4
scale_limit <- if (use_saturation) ceiling(q98_abs * 10) / 10 else ceiling(max_abs * 10) / 10
saturated_cell_n <- sum(abs(finite_values) > scale_limit)

low_color <- "#08306B"
mid_color <- "#FFFFFF"
high_color <- "#99000D"
na_color <- "#E6E6E6"
group_colors <- c(
  "Cyto only" = "#2B7BBB",
  "Mem only" = "#E69F00",
  "Cyto + Mem" = "#8E5BA6"
)
color_ramp <- grDevices::colorRamp(c(low_color, mid_color, high_color), space = "Lab")
value_to_color <- function(x) {
  if (!is.finite(x)) return(na_color)
  z <- max(-scale_limit, min(scale_limit, x))
  rgb <- color_ramp((z + scale_limit) / (2 * scale_limit))
  grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 255)
}

mm <- function(x) grid::unit(x * layout_scale, "mm")
draw_rect_mm <- function(x, y, width, height, fill, col = NA, lwd = 0.5) {
  grid::grid.rect(
    x = mm(x), y = mm(y), width = mm(width), height = mm(height),
    just = c("left", "bottom"),
    gp = grid::gpar(fill = fill, col = col, lwd = lwd)
  )
}
draw_line_mm <- function(x, y, col = "#444444", lwd = 0.5) {
  grid::grid.lines(mm(x), mm(y), gp = grid::gpar(col = col, lwd = lwd, lineend = "round"))
}
draw_text_mm <- function(label, x, y, just = "centre", rot = 0, face = "plain", svg_mode = FALSE) {
  # SVG is authored at 7.5 CSS px and then explicitly rewritten to 10 pt.
  # PDF/PNG are drawn directly at 10 pt.
  size <- if (svg_mode) 7.5 else 10
  grid::grid.text(
    label = label, x = mm(x), y = mm(y), just = just, rot = rot,
    gp = grid::gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = "#111111")
  )
}

draw_color_scale_horizontal <- function(height_mm, svg_mode) {
  x0 <- 65
  x1 <- 151
  y0 <- height_mm - 10.3
  n <- 160
  cell_w <- (x1 - x0) / n
  vals <- seq(-scale_limit, scale_limit, length.out = n)
  for (i in seq_len(n)) {
    draw_rect_mm(x0 + (i - 1) * cell_w, y0, cell_w + 0.02, 2.2, value_to_color(vals[i]))
  }
  draw_rect_mm(x0, y0, x1 - x0, 2.2, NA, col = "#555555", lwd = 0.35)
  draw_text_mm("Heatmap: raw log2FC; NA = light gray", 11, y0 + 1.5, just = "left", svg_mode = svg_mode)
  tick_values <- c(-scale_limit, -0.3, 0, 0.3, scale_limit)
  tick_x <- x0 + (tick_values + scale_limit) / (2 * scale_limit) * (x1 - x0)
  for (i in seq_along(tick_values)) {
    draw_line_mm(c(tick_x[i], tick_x[i]), c(y0, y0 - 0.8), col = "#333333", lwd = 0.4)
    tick_label <- if (tick_values[i] > 0) paste0("+", format(tick_values[i], trim = TRUE)) else format(tick_values[i], trim = TRUE)
    draw_text_mm(tick_label, tick_x[i], y0 - 2.8, svg_mode = svg_mode)
  }
}

draw_color_scale_vertical <- function(y_bottom, y_top, svg_mode) {
  # Shared raw log2FC scale for Panel B. Low values are blue at the bottom,
  # high values are red at the top, matching conventional vertical legends.
  x0 <- 80.5
  bar_w <- 2.4
  n <- 160
  cell_h <- (y_top - y_bottom) / n
  vals <- seq(-scale_limit, scale_limit, length.out = n)
  for (i in seq_len(n)) {
    draw_rect_mm(
      x0, y_bottom + (i - 1) * cell_h,
      bar_w, cell_h + 0.02, value_to_color(vals[i])
    )
  }
  draw_rect_mm(x0, y_bottom, bar_w, y_top - y_bottom, NA, col = "#555555", lwd = 0.35)

  tick_values <- c(-scale_limit, -0.3, 0, 0.3, scale_limit)
  tick_y <- y_bottom + (tick_values + scale_limit) / (2 * scale_limit) * (y_top - y_bottom)
  for (i in seq_along(tick_values)) {
    draw_line_mm(
      c(x0 + bar_w, x0 + bar_w + 0.8),
      c(tick_y[i], tick_y[i]),
      col = "#333333", lwd = 0.4
    )
    tick_label <- if (tick_values[i] > 0) {
      paste0("+", format(tick_values[i], trim = TRUE))
    } else {
      format(tick_values[i], trim = TRUE)
    }
    draw_text_mm(
      tick_label, x0 + bar_w + 1.2, tick_y[i],
      just = "left", svg_mode = svg_mode
    )
  }

  draw_text_mm(
    "log2FC", x0 + 12.0, (y_bottom + y_top) / 2,
    rot = 90, svg_mode = svg_mode
  )
  draw_rect_mm(x0, y_top + 0.8, 2.4, 2.4, na_color, col = "#BBBBBB", lwd = 0.35)
  draw_text_mm("NA", x0 + 3.2, y_top + 2.0, just = "left", svg_mode = svg_mode)
}

draw_panel_a <- function(height_mm, svg_mode, show_horizontal_scale = TRUE) {
  y_title <- height_mm - 4
  draw_text_mm("A", 3, y_title, just = "left", face = "bold", svg_mode = svg_mode)
  draw_text_mm(
    "Nuclear-decreased proteins (Nuc log2FC <= -0.3, raw Student p < 0.05; n = 183)",
    10, y_title, just = "left", svg_mode = svg_mode
  )
  if (show_horizontal_scale) {
    draw_color_scale_horizontal(height_mm, svg_mode)
  }

  bar_x <- 12
  bar_w <- 136
  bar_h <- 5
  first_y <- height_mm - 20

  # Keep the full nuclear-decreased set as title context and visually focus
  # Panel A on the 41-protein cross-fraction subset. The 142-protein
  # complement remains in the audit/QC output but is not labeled in the figure.
  focus_x <- 28
  focus_w <- 120
  draw_rect_mm(focus_x, first_y, focus_w, bar_h, "#2B7BBB", col = "white", lwd = 0.7)
  focus_text_size <- if (svg_mode) 7.5 else 10
  grid::grid.text(
    "Cyto and/or Mem increase: n = 41 (22.4%)",
    x = mm(focus_x + focus_w / 2), y = mm(first_y + bar_h / 2),
    gp = grid::gpar(fontfamily = "Arial", fontsize = focus_text_size, col = "white")
  )

  second_header_y <- height_mm - 28
  draw_text_mm(
    "The 41 proteins partitioned by the fulfilled non-nuclear criterion",
    bar_x, second_header_y, just = "left", svg_mode = svg_mode
  )
  second_y <- height_mm - 35
  segment_counts <- c("Cyto only" = 21, "Mem only" = 14, "Cyto + Mem" = 6)
  left <- bar_x
  for (nm in names(segment_counts)) {
    w <- bar_w * segment_counts[nm] / sum(segment_counts)
    draw_rect_mm(left, second_y, w, bar_h, group_colors[nm], col = "white", lwd = 0.7)
    text_col <- if (nm == "Mem only") "#111111" else "white"
    size <- if (svg_mode) 7.5 else 10
    grid::grid.text(
      paste0("n = ", segment_counts[nm]), x = mm(left + w / 2), y = mm(second_y + bar_h / 2),
      gp = grid::gpar(fontfamily = "Arial", fontsize = size, col = text_col)
    )
    draw_text_mm(nm, left + w / 2, second_y - 3.1, svg_mode = svg_mode)
    left <- left + w
  }
}

draw_heatmap_block <- function(rows, label_x, cell_x, body_top, row_h, show_labels, svg_mode) {
  if (!length(rows)) return(invisible(NULL))
  for (j in seq_along(rows)) {
    i <- rows[j]
    y <- body_top - j * row_h
    draw_rect_mm(label_x - 2.7, y, 1.8, row_h, group_colors[target$group[i]])
    if (show_labels) {
      draw_text_mm(target$display_label[i], label_x - 3.5, y + row_h / 2, just = "right", svg_mode = svg_mode)
    }
    for (k in seq_len(3)) {
      draw_rect_mm(cell_x + (k - 1) * 8, y, 7.6, row_h, value_to_color(heatmap_values[i, k]), col = "white", lwd = 0.25)
    }
  }
}

draw_column_headers <- function(cell_x, y, svg_mode) {
  for (k in seq_len(3)) {
    draw_text_mm(heatmap_labels[k], cell_x + (k - 1) * 8 + 3.8, y, svg_mode = svg_mode)
  }
}

draw_panel_b_full <- function(height_mm, svg_mode) {
  title_y <- height_mm - 43.5
  header_y <- height_mm - 48
  body_top <- height_mm - 52
  body_bottom <- 3
  row_h <- (body_top - body_bottom) / 21
  draw_text_mm("B", 3, title_y, just = "left", face = "bold", svg_mode = svg_mode)
  draw_text_mm("Raw compartment-specific log2FC", 10, title_y, just = "left", svg_mode = svg_mode)

  legend_items <- c("Cyto only", "Mem only", "Cyto + Mem")
  legend_x <- c(82, 108, 132)
  for (i in seq_along(legend_items)) {
    draw_rect_mm(legend_x[i], title_y - 1.5, 3, 3, group_colors[legend_items[i]])
    draw_text_mm(legend_items[i], legend_x[i] + 4, title_y, just = "left", svg_mode = svg_mode)
  }

  cyto_rows <- which(target$group == "Cyto only")
  mem_rows <- which(target$group == "Mem only")
  both_rows <- which(target$group == "Cyto + Mem")
  draw_column_headers(54, header_y, svg_mode)
  draw_column_headers(132, header_y, svg_mode)
  draw_heatmap_block(cyto_rows, 54, 54, body_top, row_h, TRUE, svg_mode)
  draw_heatmap_block(mem_rows, 132, 132, body_top, row_h, TRUE, svg_mode)
  right_both_top <- body_top - (length(mem_rows) + 1) * row_h
  draw_heatmap_block(both_rows, 132, 132, right_both_top, row_h, TRUE, svg_mode)
  draw_color_scale_vertical(body_bottom, body_top, svg_mode)
}

draw_panel_b_compact <- function(height_mm, svg_mode) {
  title_y <- height_mm - 43.5
  header_y <- height_mm - 48
  body_top <- height_mm - 52
  body_bottom <- 3
  slots <- nrow(target) + 2
  row_h <- (body_top - body_bottom) / slots
  draw_text_mm("B", 3, title_y, just = "left", face = "bold", svg_mode = svg_mode)
  draw_text_mm("Raw compartment-specific log2FC (all 41 proteins)", 10, title_y, just = "left", svg_mode = svg_mode)
  draw_column_headers(65, header_y, svg_mode)

  group_names <- c("Cyto only", "Mem only", "Cyto + Mem")
  cursor_top <- body_top
  for (g in seq_along(group_names)) {
    rows <- which(target$group == group_names[g])
    draw_heatmap_block(rows, 65, 65, cursor_top, row_h, FALSE, svg_mode)
    group_mid <- cursor_top - length(rows) * row_h / 2
    draw_text_mm(
      paste0(group_names[g], " (n = ", length(rows), ")"),
      59, group_mid, just = "right", svg_mode = svg_mode
    )
    cursor_top <- cursor_top - length(rows) * row_h
    if (g < length(group_names)) cursor_top <- cursor_top - row_h
  }
  draw_rect_mm(105, body_top - 3.3, 3, 3, na_color, col = "#BBBBBB", lwd = 0.35)
  draw_text_mm("Missing raw log2FC", 109, body_top - 1.8, just = "left", svg_mode = svg_mode)
}

draw_figure <- function(height_mm, compact = FALSE, svg_mode = FALSE) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    x = 0, y = 0, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
    just = c("left", "bottom")
  ))
  draw_rect_mm(0, 0, 160, height_mm, "white")
  draw_panel_a(height_mm, svg_mode, show_horizontal_scale = compact)
  if (compact) draw_panel_b_compact(height_mm, svg_mode) else draw_panel_b_full(height_mm, svg_mode)
  grid::popViewport()
}

postprocess_svg <- function(svg_file) {
  txt <- paste(readLines(svg_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  txt <- gsub("font-size: 7\\.50px", "font-size: 10pt", txt, perl = TRUE)
  txt <- gsub("font-size: 7\\.5px", "font-size: 10pt", txt, perl = TRUE)
  txt <- gsub(
    "\\n[[:space:]]*\\.svglite g\\.glyphgroup path \\{\\n[[:space:]]*fill: inherit;\\n[[:space:]]*stroke: none;\\n[[:space:]]*\\}",
    "", txt, perl = TRUE
  )
  writeLines(txt, svg_file, useBytes = TRUE)
}

export_figure <- function(base_name, height_mm, compact) {
  width_in <- 160 * layout_scale / 25.4
  height_in <- height_mm * layout_scale / 25.4
  svg_file <- file.path(output_dir, paste0(base_name, ".svg"))
  pdf_file <- file.path(output_dir, paste0(base_name, ".pdf"))
  png_file <- file.path(output_dir, paste0(base_name, "_600dpi.png"))

  svglite::svglite(
    svg_file, width = width_in, height = height_in, bg = "white",
    system_fonts = list(sans = "Arial"), fix_text_size = FALSE
  )
  draw_figure(height_mm, compact = compact, svg_mode = TRUE)
  grDevices::dev.off()
  postprocess_svg(svg_file)

  grDevices::cairo_pdf(pdf_file, width = width_in, height = height_in, family = "Arial", bg = "white")
  draw_figure(height_mm, compact = compact, svg_mode = FALSE)
  grDevices::dev.off()

  ragg::agg_png(
    png_file, width = width_in, height = height_in, units = "in", res = 600,
    background = "white", scaling = 1
  )
  draw_figure(height_mm, compact = compact, svg_mode = FALSE)
  grDevices::dev.off()

  invisible(c(svg = svg_file, pdf = pdf_file, png = png_file))
}

full_files <- export_figure("TDP43_overlap_partition_heatmap_full_224x168mm", 120, FALSE)
compact_files <- export_figure("TDP43_overlap_partition_heatmap_compact_224x123p8mm", 88.4, TRUE)

png_dimensions <- function(path) {
  header <- readBin(path, what = "raw", n = 24)
  if (length(header) < 24) stop("Invalid PNG header: ", path)
  c(
    width = sum(as.integer(header[17:20]) * 256^(3:0)),
    height = sum(as.integer(header[21:24]) * 256^(3:0))
  )
}
full_png_dimensions <- png_dimensions(full_files["png"])
compact_png_dimensions <- png_dimensions(compact_files["png"])

svg_validate <- function(path) {
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  c(
    text_elements = lengths(regmatches(txt, gregexpr("<text\\b", txt, perl = TRUE))),
    explicit_10pt = lengths(regmatches(txt, gregexpr("font-size: 10pt", txt, fixed = TRUE))),
    image_elements = lengths(regmatches(txt, gregexpr("<image\\b", txt, perl = TRUE))),
    glyphgroup_elements = lengths(regmatches(txt, gregexpr("<g class=['\"]glyphgroup['\"]", txt, perl = TRUE))),
    symbol_elements = lengths(regmatches(txt, gregexpr("<symbol\\b", txt, perl = TRUE)))
  )
}
full_svg_check <- svg_validate(full_files["svg"])
compact_svg_check <- svg_validate(compact_files["svg"])
if (full_svg_check["text_elements"] < 1 || compact_svg_check["text_elements"] < 1) stop("SVG text validation failed")
if (full_svg_check["text_elements"] != full_svg_check["explicit_10pt"] ||
    compact_svg_check["text_elements"] != compact_svg_check["explicit_10pt"]) stop("Not all SVG text is explicitly 10 pt")
if (any(full_svg_check[c("image_elements", "glyphgroup_elements", "symbol_elements")] > 0) ||
    any(compact_svg_check[c("image_elements", "glyphgroup_elements", "symbol_elements")] > 0)) {
  stop("SVG contains raster images or path-based glyph structures")
}

validation <- data.frame(
  check = c(
    names(actual), "duplicate_accessions", "duplicate_nonempty_genes",
    "target_missing_cyto", "target_missing_mem", "saturated_heatmap_cells",
    "full_svg_text_elements", "full_svg_10pt_elements", "compact_svg_text_elements",
    "compact_svg_10pt_elements", "full_png_width_px", "full_png_height_px",
    "compact_png_width_px", "compact_png_height_px"
  ),
  value = c(
    unname(actual),
    sum(duplicated(d$Accession[!is.na(d$Accession) & d$Accession != ""])),
    sum(duplicated(d$Gene[!is.na(d$Gene) & d$Gene != ""])),
    sum(target$Cyto_value_missing), sum(target$Mem_value_missing), saturated_cell_n,
    full_svg_check["text_elements"], full_svg_check["explicit_10pt"],
    compact_svg_check["text_elements"], compact_svg_check["explicit_10pt"],
    unname(full_png_dimensions["width"]), unname(full_png_dimensions["height"]),
    unname(compact_png_dimensions["width"]), unname(compact_png_dimensions["height"])
  ),
  stringsAsFactors = FALSE
)
write.csv(validation, file.path(output_dir, "TDP43_overlap_validation.csv"), row.names = FALSE)

caption <- c(
  "# Figure caption", "",
  "**A,** Among 183 proteins meeting the nuclear-decrease criterion (Nucleus log2FC <= -0.3 and raw Student's t-test p < 0.05), 41 proteins (22.4%) also met the increase criterion (log2FC >= 0.3) in at least one non-nuclear fraction. Of these, 21 met the cytosol criterion only, 14 met the membrane criterion only, and 6 met both criteria.",
  "",
  "**B,** Heatmaps show the raw compartment-specific log2FC values (3dSD - NS) for the same 41 proteins. Column headers are abbreviated as Nuc (Nucleus), Cyto (Cytosol), and Mem (Membrane). Rows are ordered within each criterion-membership group as specified in the analysis script. No row or column z-score was applied. Missing counterpart values are retained as NA and shown in light gray; they are not imputed. The color scale is centered at zero and symmetrically saturated at +/- 2.6 (the rounded 98th percentile of absolute finite values) to preserve contrast; the underlying exported values remain unchanged.",
  "",
  "The labels 'Cyto only' and 'Mem only' denote criterion-set membership, not proof of biological translocation or absence from the other fraction. Cytosol and membrane p values were not used for selection."
)
writeLines(caption, file.path(output_dir, "TDP43_overlap_figure_caption.md"), useBytes = TRUE)

pkg_versions <- c(R = paste(R.version$major, R.version$minor, sep = "."))
for (p in c("svglite", "ragg", "grid")) {
  pkg_versions[p] <- if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "not installed"
}
missing_target <- target[target$Cyto_value_missing | target$Mem_value_missing, c(
  "Gene", "Accession", "group", "missing_heatmap_fields"
)]
missing_lines <- if (nrow(missing_target)) {
  paste0(
    "- ", missing_target$Gene, " (", missing_target$Accession, "): ",
    missing_target$group, "; missing ", missing_target$missing_heatmap_fields
  )
} else {
  "- None"
}
qc <- c(
  "# TDP43 overlap figure QC report", "",
  "## Status", "",
  "**PASS: both figures and all supporting tables were generated.**", "",
  "## Input and direction", "",
  paste0("- Input: `", normalizePath(input_file, winslash = "/", mustWork = FALSE), "`"),
  paste0("- Rows read: ", nrow(d)),
  "- log2FC direction: 3dSD - NS in all three fractions.", "",
  "## Selection and membership rules", "",
  "- `nuc_down = Nuc log2FC <= -0.3 AND Nuc raw Student p < 0.05`",
  "- `cyto_up = observed Cyto log2FC >= 0.3` (Cyto p unrestricted)",
  "- `mem_up = observed Mem log2FC >= 0.3` (Mem p unrestricted)",
  "- `target = nuc_down AND (cyto_up OR mem_up)`",
  "- A missing Cyto or Mem value does not meet that fraction's criterion, but it does not exclude a target when the other fraction meets its criterion.",
  "- Missing raw values remain NA in the heatmap and are displayed in light gray; no imputation was performed.", "",
  "## Verified counts", "",
  paste0("- Nuclear-decreased: ", actual["nuclear_decreased"]),
  paste0("- Below Cyto/Mem increase cutoff: ", actual["below_cyto_mem_cutoff"]),
  paste0("- Cyto and/or Mem increase: ", actual["target"], " (22.4%)"),
  paste0("- Cyto only: ", actual["cyto_only"]),
  paste0("- Mem only: ", actual["mem_only"]),
  paste0("- Cyto + Mem: ", actual["both"]), "",
  "## Target proteins with a missing counterpart", "",
  missing_lines, "",
  "## Heatmap and ordering", "",
  "- Values: raw fraction-specific log2FC; no z-score and no imputation.",
  "- Columns: Nucleus, Cytosol, Membrane.",
  "- Cyto only: descending Cyto log2FC, then ascending Nuc log2FC.",
  "- Mem only: descending Mem log2FC, then ascending Nuc log2FC.",
  "- Cyto + Mem: descending mean(Cyto, Mem) log2FC, then ascending Nuc log2FC.",
  sprintf("- Finite-value maximum absolute log2FC: %.4f.", max_abs),
  sprintf("- Absolute-value 98th percentile: %.4f.", q98_abs),
  sprintf("- Symmetric display saturation: +/- %.1f; saturated cells: %d. Raw CSV values are unchanged.", scale_limit, saturated_cell_n), "",
  "## Integrity checks", "",
  paste0("- Duplicate accession rows: ", sum(duplicated(d$Accession[!is.na(d$Accession) & d$Accession != ""]))),
  paste0("- Duplicate non-empty gene symbols: ", sum(duplicated(d$Gene[!is.na(d$Gene) & d$Gene != ""]))),
  paste0("- Numeric parsing failures: ", paste(sprintf("%s=%d", names(numeric_parse_failures), numeric_parse_failures), collapse = ", ")),
  paste0("- Full SVG text elements / explicit 10 pt: ", full_svg_check["text_elements"], " / ", full_svg_check["explicit_10pt"]),
  paste0("- Compact SVG text elements / explicit 10 pt: ", compact_svg_check["text_elements"], " / ", compact_svg_check["explicit_10pt"]),
  "- SVG contains no embedded image, glyphgroup, or symbol elements.", "",
  "## Output specifications", "",
  "- Full figure: 224 x 168 mm; SVG, Cairo PDF, and 600 dpi PNG.",
  "- Compact figure: 224 x 123.8 mm; SVG, Cairo PDF, and 600 dpi PNG.",
  "- Font: Arial; all SVG text explicitly `font-size: 10pt`; panel letters are bold and all other text is regular.", "",
  "## Reproducibility", "",
  paste0("- R ", pkg_versions["R"]),
  paste0("- svglite ", pkg_versions["svglite"], "; ragg ", pkg_versions["ragg"], "; grid ", pkg_versions["grid"]),
  "- Re-run from the project root with: `Rscript make_TDP43_overlap_figure.R`"
)
writeLines(qc, file.path(output_dir, "TDP43_overlap_QC.md"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "TDP43_overlap_sessionInfo.txt"), useBytes = TRUE)

message("Generated final figures and supporting files in: ", normalizePath(output_dir, winslash = "/", mustWork = FALSE))
