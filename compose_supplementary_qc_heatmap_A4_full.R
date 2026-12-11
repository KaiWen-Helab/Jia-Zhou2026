#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(grid)
  library(png)
  library(readr)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop(
    "Usage: Rscript compose_supplementary_qc_heatmap_A4_full.R ",
    "<full_qc_png> <heatmap_png> <output_dir>"
  )
}

full_qc_png <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
heatmap_png <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[3]], winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

page_width_mm <- 210
page_height_mm <- 297
margin_x_mm <- 5
margin_top_mm <- 3.5
margin_bottom_mm <- 3.5
gap_mm <- 4.5
heatmap_width_mm <- 200
heatmap_height_mm <- 120
full_qc_width_mm <- 120
full_qc_height_mm <- full_qc_width_mm * 8250 / 6000
panel_font_pt <- 10
png_dpi <- 300
font_family <- "Arial"

qc_raster <- png::readPNG(full_qc_png)
heatmap_raster <- png::readPNG(heatmap_png)
qc_height_px <- dim(qc_raster)[[1]]
qc_width_px <- dim(qc_raster)[[2]]
heatmap_height_px <- dim(heatmap_raster)[[1]]
heatmap_width_px <- dim(heatmap_raster)[[2]]

qc_height_mm <- full_qc_width_mm * qc_height_px / qc_width_px
heatmap_height_mm <- heatmap_width_mm * heatmap_height_px / heatmap_width_px
total_content_height_mm <- margin_top_mm + qc_height_mm + gap_mm + heatmap_height_mm + margin_bottom_mm
if (total_content_height_mm > page_height_mm) {
  stop(
    sprintf(
      "Full-image layout exceeds A4 height: %.2f mm > %.2f mm.",
      total_content_height_mm, page_height_mm
    )
  )
}

qc_x_mm <- (page_width_mm - full_qc_width_mm) / 2
qc_bottom_mm <- margin_bottom_mm + heatmap_height_mm + gap_mm
heatmap_x_mm <- (page_width_mm - heatmap_width_mm) / 2
heatmap_bottom_mm <- margin_bottom_mm

draw_page <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))

  grid.text(
    "A",
    x = unit(margin_x_mm, "mm"),
    y = unit(page_height_mm - margin_top_mm, "mm"),
    just = c("left", "top"),
    gp = gpar(
      fontsize = panel_font_pt,
      fontface = "bold",
      fontfamily = font_family,
      col = "black"
    )
  )
  pushViewport(viewport(
    x = unit(qc_x_mm + full_qc_width_mm / 2, "mm"),
    y = unit(qc_bottom_mm + qc_height_mm / 2, "mm"),
    width = unit(full_qc_width_mm, "mm"),
    height = unit(qc_height_mm, "mm"),
    clip = "off"
  ))
  grid.raster(qc_raster, width = unit(1, "npc"), height = unit(1, "npc"), interpolate = FALSE)
  popViewport()

  grid.text(
    "B",
    x = unit(margin_x_mm, "mm"),
    y = unit(qc_bottom_mm - gap_mm / 2, "mm"),
    just = c("left", "centre"),
    gp = gpar(
      fontsize = panel_font_pt,
      fontface = "bold",
      fontfamily = font_family,
      col = "black"
    )
  )
  pushViewport(viewport(
    x = unit(heatmap_x_mm + heatmap_width_mm / 2, "mm"),
    y = unit(heatmap_bottom_mm + heatmap_height_mm / 2, "mm"),
    width = unit(heatmap_width_mm, "mm"),
    height = unit(heatmap_height_mm, "mm"),
    clip = "off"
  ))
  grid.raster(heatmap_raster, width = unit(1, "npc"), height = unit(1, "npc"), interpolate = FALSE)
  popViewport()
}

output_stub <- file.path(output_dir, "Supplementary_Figure_QC_heatmap_A4_full")
svg_file <- paste0(output_stub, ".svg")
pdf_file <- paste0(output_stub, ".pdf")
png_file <- paste0(output_stub, ".png")
validation_file <- paste0(output_stub, "_validation.csv")

svglite::svglite(
  svg_file,
  width = page_width_mm / 25.4,
  height = page_height_mm / 25.4,
  system_fonts = list(sans = font_family),
  fix_text_size = FALSE
)
draw_page()
dev.off()

grDevices::cairo_pdf(
  pdf_file,
  width = page_width_mm / 25.4,
  height = page_height_mm / 25.4,
  family = font_family,
  bg = "white"
)
draw_page()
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
draw_page()
dev.off()

if (!requireNamespace("magick", quietly = TRUE)) {
  stop("The magick package is required to write 300 dpi PNG metadata.")
}
png_image <- magick::image_read(png_file)
magick::image_write(png_image, png_file, format = "png", density = "300x300")

validation <- data.frame(
  Check = c(
    "Page width mm",
    "Page height mm",
    "Full QC source width px",
    "Full QC source height px",
    "Heatmap source width px",
    "Heatmap source height px",
    "Full QC placed width mm",
    "Full QC placed height mm",
    "Heatmap placed width mm",
    "Heatmap placed height mm",
    "QC effective scale vs 20 inch source",
    "QC approximate 10.5 pt source text after scale",
    "Heatmap effective scale vs 200 mm source",
    "Heatmap text size after scale pt",
    "Top margin mm",
    "Bottom margin mm",
    "Gap mm",
    "Total content height mm",
    "PNG width px",
    "PNG height px",
    "PNG resolution DPI",
    "PDF exists",
    "PNG exists",
    "SVG exists",
    "Data or statistics modified"
  ),
  Value = c(
    page_width_mm,
    page_height_mm,
    qc_width_px,
    qc_height_px,
    heatmap_width_px,
    heatmap_height_px,
    full_qc_width_mm,
    qc_height_mm,
    heatmap_width_mm,
    heatmap_height_mm,
    full_qc_width_mm / (20 * 25.4),
    10.5 * full_qc_width_mm / (20 * 25.4),
    heatmap_width_mm / 200,
    10 * heatmap_width_mm / 200,
    margin_top_mm,
    margin_bottom_mm,
    gap_mm,
    total_content_height_mm,
    round(page_width_mm / 25.4 * png_dpi),
    round(page_height_mm / 25.4 * png_dpi),
    png_dpi,
    file.exists(pdf_file),
    file.exists(png_file),
    file.exists(svg_file),
    FALSE
  ),
  Expected = c(
    210,
    297,
    6000,
    8250,
    2362,
    1417,
    120,
    qc_height_mm,
    200,
    heatmap_height_mm,
    full_qc_width_mm / (20 * 25.4),
    10.5 * full_qc_width_mm / (20 * 25.4),
    1,
    10,
    margin_top_mm,
    margin_bottom_mm,
    gap_mm,
    total_content_height_mm,
    round(page_width_mm / 25.4 * png_dpi),
    round(page_height_mm / 25.4 * png_dpi),
    300,
    TRUE,
    TRUE,
    TRUE,
    FALSE
  ),
  stringsAsFactors = FALSE
)
write_csv(validation, validation_file)

stopifnot(file.exists(svg_file), file.exists(pdf_file), file.exists(png_file))
stopifnot(qc_width_px == 6000, qc_height_px == 8250)
stopifnot(heatmap_width_px == 2362, heatmap_height_px == 1417)
stopifnot(abs(heatmap_width_mm - 200) < 1e-8)
stopifnot(total_content_height_mm <= page_height_mm)

message("Full-image A4 supplementary figure complete: ", pdf_file)
message(sprintf("QC placed at %.1f x %.1f mm; heatmap placed at %.1f x %.1f mm.", full_qc_width_mm, qc_height_mm, heatmap_width_mm, heatmap_height_mm))
message(sprintf("QC text is intentionally reduced to approximately %.1f pt; heatmap text remains approximately 10 pt.", 10.5 * full_qc_width_mm / (20 * 25.4)))
