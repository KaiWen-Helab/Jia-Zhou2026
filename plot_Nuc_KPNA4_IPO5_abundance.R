#!/usr/bin/env Rscript
# Reproducible plotting script for Fig 4a: Nuclear abundance of KPNA4 and IPO5 (3dSD/NS)
# Source data:
#   ../data/Nuc_log2_analysis_imputed_protein_matrix.csv
#   ../data/Nuc_differential_protein_results_student_ttest.csv
# Output:
#   ../figures/Nuc_KPNA4_IPO5_abundance_reproduced.svg / .pdf / _600dpi.png
#   ../data/Nuc_KPNA4_IPO5_plot_points.csv
#   ../data/Nuc_KPNA4_IPO5_plot_statistics.csv

suppressPackageStartupMessages({
  library(ggplot2)
  library(svglite)
})

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = FALSE)
script_flag <- "--file="
script_arg <- args[startsWith(args, script_flag)]
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub(script_flag, "", script_arg[[1]]), winslash = "/", mustWork = TRUE))
} else {
  getwd()
}
base_dir <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
data_dir <- file.path(base_dir, "data")
fig_dir <- file.path(base_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read.csv(file.path(data_dir, "Nuc_log2_analysis_imputed_protein_matrix.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
diff_res <- read.csv(file.path(data_dir, "Nuc_differential_protein_results_student_ttest.csv"),
                     check.names = FALSE, stringsAsFactors = FALSE)

ns_cols <- c("Nuc_NS_1", "Nuc_NS_2", "Nuc_NS_3", "Nuc_NS_4")
sd_cols <- c("Nuc_3dSD_1", "Nuc_3dSD_2", "Nuc_3dSD_3", "Nuc_3dSD_4")

genes <- c("KPNA4", "IPO5")
point_rows <- list()
stat_rows <- list()

for (g in genes) {
  m_hit <- mat[toupper(mat$Gene) == g, , drop = FALSE]
  d_hit <- diff_res[toupper(diff_res$Gene) == g, , drop = FALSE]
  if (nrow(m_hit) != 1L || nrow(d_hit) != 1L) {
    stop("Expected exactly one row for ", g)
  }
  ns_vals <- as.numeric(m_hit[1, ns_cols])
  sd_vals <- as.numeric(m_hit[1, sd_cols])
  ns_mean <- mean(ns_vals)
  ratios <- 2^(sd_vals - ns_mean)

  p_val <- as.numeric(d_hit$Student_raw_P_exploratory[1])
  fdr_val <- as.numeric(d_hit$Student_BH_FDR[1])
  log2fc <- as.numeric(d_hit$log2FC_3dSD_vs_NS[1])

  mean_r <- mean(ratios)
  sem_r <- sd(ratios) / sqrt(length(ratios))
  annot <- if (p_val < 0.001) {
    "***"
  } else if (p_val < 0.01) {
    "**"
  } else if (p_val < 0.05) {
    "*"
  } else {
    sprintf("p=%.3f", p_val)
  }

  point_rows[[g]] <- data.frame(
    Fraction = "Nuc",
    Accession = m_hit$Accession[1],
    Gene = g,
    Replicate = seq_along(ratios),
    Sample = sd_cols,
    Log2_abundance = sd_vals,
    NS_Mean_log2 = ns_mean,
    Normalized_abundance = ratios,
    stringsAsFactors = FALSE
  )

  stat_rows[[g]] <- data.frame(
    Fraction = "Nuc",
    Accession = m_hit$Accession[1],
    Gene = g,
    Mean = mean_r,
    SEM = sem_r,
    Student_raw_P = p_val,
    Student_BH_FDR = fdr_val,
    log2FC_3dSD_vs_NS = log2fc,
    Annotation = annot,
    Annotation_x = mean_r + sem_r + 0.03,
    stringsAsFactors = FALSE
  )
}

plot_points <- do.call(rbind, point_rows)
rownames(plot_points) <- NULL
plot_stats <- do.call(rbind, stat_rows)
rownames(plot_stats) <- NULL

write.csv(plot_points, file.path(data_dir, "Nuc_KPNA4_IPO5_plot_points.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(plot_stats, file.path(data_dir, "Nuc_KPNA4_IPO5_plot_statistics.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

plot_stats$Gene <- factor(plot_stats$Gene, levels = c("IPO5", "KPNA4"))
plot_points$Gene <- factor(plot_points$Gene, levels = c("IPO5", "KPNA4"))
plot_stats$fontface <- ifelse(grepl("^\\*", plot_stats$Annotation), "bold", "plain")

# Deterministic y-offsets for individual replicates (matching Nuc_KPNA4_IPO5_abundance.svg)
plot_points$y_num <- as.numeric(plot_points$Gene) - c(0.22, 0.24, 0.25, 0.27, 0.21, 0.22, 0.24, 0.25)

p <- ggplot(plot_stats, aes(x = Mean, y = Gene)) +
  geom_vline(xintercept = 1, linewidth = 0.55, linetype = "dotted", colour = "black") +
  geom_col(width = 0.56, fill = "#E8787D") +
  geom_errorbar(aes(xmin = Mean - SEM, xmax = Mean + SEM),
                width = 0.16, linewidth = 0.50, colour = "#E8787D", orientation = "y") +
  geom_point(data = plot_points,
             aes(x = Normalized_abundance, y = y_num),
             inherit.aes = FALSE, shape = 21, size = 1.6, stroke = 0.50,
             fill = "white", colour = "#B84F57") +
  geom_text(aes(x = Annotation_x, label = Annotation, fontface = fontface),
            hjust = 0, size = 10 / ggplot2::.pt, family = "Arial") +
  scale_x_continuous(breaks = c(0, 1, 2), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 2.55), clip = "off") +
  labs(x = "Nuclear abundance\n(3dSD/NS)", y = NULL) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    text = element_text(family = "Arial", size = 10, colour = "black"),
    axis.text = element_text(size = 10, colour = "black"),
    axis.title.x = element_text(size = 10, lineheight = 0.95, margin = margin(t = 2.0)),
    axis.line = element_line(linewidth = 0.55, colour = "black"),
    axis.ticks = element_line(linewidth = 0.55, colour = "black"),
    axis.ticks.length = unit(2.5, "pt"),
    plot.margin = margin(t = 2.0, r = 10.0, b = 2.0, l = 2.0, unit = "pt")
  )

out_base <- file.path(fig_dir, "Nuc_KPNA4_IPO5_abundance_reproduced")
svglite(paste0(out_base, ".svg"), width = 48.5 / 25.4, height = 33.5 / 25.4,
        bg = "white", system_fonts = list(Arial = "Arial"), fix_text_size = FALSE)
print(p)
dev.off()

cairo_pdf(paste0(out_base, ".pdf"), width = 48.5 / 25.4, height = 33.5 / 25.4,
          family = "Arial", bg = "white", onefile = TRUE)
print(p)
dev.off()

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(paste0(out_base, "_600dpi.png"), width = 48.5, height = 33.5,
                units = "mm", res = 600, background = "white")
} else {
  png(paste0(out_base, "_600dpi.png"), width = 48.5, height = 33.5,
      units = "mm", res = 600, type = "cairo", bg = "white")
}
print(p)
dev.off()

cat("Fig 4a data tables and reproduced figures saved to:", base_dir, "\n")
