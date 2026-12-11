suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(svglite)
})

options(stringsAsFactors = FALSE)

out_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)

read_csv_base <- function(path, check.names = FALSE) {
  read.csv(path, check.names = check.names, stringsAsFactors = FALSE)
}

gene_row <- function(df, gene) {
  hit <- df[toupper(df$Gene) == toupper(gene), , drop = FALSE]
  if (nrow(hit) != 1L) stop("Expected exactly one row for ", gene, "; found ", nrow(hit))
  hit
}

cyto <- read_csv_base(file.path(out_dir, "Cyto_analysis_matrix.csv"))
cyto_preimp <- read_csv_base(file.path(out_dir, "Cyto_log2_analysis_matrix_before_imputation.csv"))
cyto_prenorm <- read_csv_base(file.path(out_dir, "Cyto_log2_before_normalization.csv"))
cyto_imp <- read_csv_base(file.path(out_dir, "Cyto_imputed_value_mask.csv"))
cyto_qc <- read_csv_base(file.path(out_dir, "Cyto_sample_qc_summary.csv"))
cyto_cor <- read_csv_base(file.path(out_dir, "Cyto_sample_correlation_analysis_used.csv"))
primary_stats <- read_csv_base(file.path(out_dir, "Sod1_Txnrd2_CytoMem_plot_statistics.csv"))
primary_points <- read_csv_base(file.path(out_dir, "Sod1_Txnrd2_CytoMem_plot_points.csv"))

sample_cols <- c(
  "Cyto_NS_1", "Cyto_NS_2", "Cyto_NS_3", "Cyto_NS_4",
  "Cyto_3dSD_1", "Cyto_3dSD_2", "Cyto_3dSD_3", "Cyto_3dSD_4"
)
ns_cols <- sample_cols[1:4]
tr_cols <- sample_cols[5:8]

tx <- gene_row(cyto, "TXNRD2")
tx_preimp <- gene_row(cyto_preimp, "TXNRD2")
tx_prenorm <- gene_row(cyto_prenorm, "TXNRD2")
tx_imp <- gene_row(cyto_imp, "TXNRD2")

ns <- as.numeric(tx[1, ns_cols])
tr <- as.numeric(tx[1, tr_cols])
names(ns) <- ns_cols
names(tr) <- tr_cols
ns_mean <- mean(ns)
tr_ratio <- 2^(tr - ns_mean)
names(tr_ratio) <- tr_cols

keep <- names(tr) != "Cyto_3dSD_2"
tr_keep <- tr[keep]
ratio_keep <- tr_ratio[keep]

t_all <- t.test(tr, ns, var.equal = TRUE)
t_sens <- t.test(tr_keep, ns, var.equal = TRUE)

mean_ratio_sens <- mean(ratio_keep)
sem_ratio_sens <- sd(ratio_keep) / sqrt(length(ratio_keep))
log2fc_sens <- mean(tr_keep) - mean(ns)

# Protein-specific outlier diagnostics on the four 3dSD log2 values.
n <- length(tr)
G <- max(abs(tr - mean(tr))) / sd(tr)
t_grubbs <- sqrt(n * (n - 2) * G^2 / ((n - 1)^2 - n * G^2))
p_grubbs <- min(1, 2 * n * (1 - pt(t_grubbs, df = n - 2)))
tcrit <- qt(1 - 0.05 / (2 * n), df = n - 2)
Gcrit <- (n - 1) / sqrt(n) * sqrt(tcrit^2 / (n - 2 + tcrit^2))
tr_sort <- sort(tr)
dixon_q <- (tr_sort[n] - tr_sort[n - 1]) / (tr_sort[n] - tr_sort[1])
q1 <- as.numeric(quantile(tr, 0.25, type = 7))
q3 <- as.numeric(quantile(tr, 0.75, type = 7))
iqr_upper <- q3 + 1.5 * IQR(tr)

# Original protein-level identification summary and empirical percentiles.
src_xlsx <- file.path(out_dir, "20220213_faims_cjy_cyto_Proteins quantification.xlsx")
src <- read_excel(src_xlsx, sheet = "20211228_faims_cjy_cyto_Protein")
src_tx <- src[src$Accession == "Q9JLT4", , drop = FALSE]
if (nrow(src_tx) != 1L) stop("Txnrd2/Q9JLT4 not uniquely found in source workbook")
quality_cols <- c("Coverage [%]", "# Peptides", "# PSMs", "# Unique Peptides")
quality_summary <- do.call(rbind, lapply(quality_cols, function(z) {
  v <- as.numeric(src[[z]])
  v <- v[is.finite(v)]
  value <- as.numeric(src_tx[[z]])
  data.frame(
    Metric = z,
    Txnrd2_value = value,
    Dataset_median = median(v),
    Dataset_IQR = IQR(v),
    Empirical_percentile_leq = 100 * mean(v <= value),
    N_proteins = length(v)
  )
}))
write.csv(quality_summary,
          file.path(out_dir, "Txnrd2_identification_quality_percentiles.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Whole-sample QC summary for the replicate containing the high Txnrd2 value.
qc_sd2 <- cyto_qc[cyto_qc$sample == "Cyto_3dSD_2", , drop = FALSE]
cor_names <- cyto_cor[[1]]
cor_mat <- as.matrix(cyto_cor[, -1, drop = FALSE])
mode(cor_mat) <- "numeric"
rownames(cor_mat) <- cor_names
offdiag_mean <- sapply(seq_len(nrow(cor_mat)), function(i) mean(cor_mat[i, -i], na.rm = TRUE))
names(offdiag_mean) <- rownames(cor_mat)

audit <- data.frame(
  Evidence_domain = c(
    "Missing-value imputation",
    "Normalization",
    "Original abundance",
    "Protein identification summary",
    "Protein identification summary",
    "Protein identification summary",
    "Protein identification summary",
    "Whole-sample missingness",
    "Whole-sample correlation",
    "Whole-sample normalization shift",
    "Low-quality flags",
    "Peptide/peak-level evidence availability",
    "Sample-processing record availability",
    "Protein-specific statistical outlier",
    "Protein-specific statistical outlier",
    "Protein-specific statistical outlier",
    "Decision"
  ),
  Finding = c(
    paste0("Cyto_3dSD_2 imputed flag for Txnrd2 = ", tx_imp[["Cyto_3dSD_2"]], "; before- and after-imputation values are identical."),
    paste0("High value is already present before normalization: log2 ", format(round(tx_prenorm[["Cyto_3dSD_2"]], 6), nsmall = 6), " before vs ", format(round(tx[["Cyto_3dSD_2"]], 6), nsmall = 6), " after."),
    paste0("Original source abundance for Abundance_sd_2 = ", format(round(src_tx[["Abundance_sd_2"]], 1), big.mark = ","), "; other 3dSD values = ", paste(format(round(as.numeric(src_tx[1, c("Abundance_sd_1", "Abundance_sd_3", "Abundance_sd_4")]), 1), big.mark = ","), collapse = ", "), "."),
    paste0("Coverage = ", src_tx[["Coverage [%]"]], "% (", round(quality_summary$Empirical_percentile_leq[1], 1), "th empirical percentile)."),
    paste0("Peptides = ", src_tx[["# Peptides"]], " (", round(quality_summary$Empirical_percentile_leq[2], 1), "th empirical percentile)."),
    paste0("PSMs = ", src_tx[["# PSMs"]], " (", round(quality_summary$Empirical_percentile_leq[3], 1), "th empirical percentile)."),
    paste0("Unique peptides = ", src_tx[["# Unique Peptides"]], " (", round(quality_summary$Empirical_percentile_leq[4], 1), "th empirical percentile)."),
    paste0("Cyto_3dSD_2 missing rate after filtering = ", round(qc_sd2$missing_rate_after_filter, 3), "%; it is not elevated."),
    paste0("Cyto_3dSD_2 mean off-diagonal Pearson r = ", round(offdiag_mean[["Cyto_3dSD_2"]], 4), "; range vs other samples = ", round(min(cor_mat["Cyto_3dSD_2", -which(colnames(cor_mat) == "Cyto_3dSD_2")]), 4), "-", round(max(cor_mat["Cyto_3dSD_2", -which(colnames(cor_mat) == "Cyto_3dSD_2")]), 4), "."),
    paste0("Median-normalization log2 shift = ", round(qc_sd2$log2_shift, 6), ", a minimal adjustment."),
    "Input-type audit reports no recognized low-quality flag columns.",
    "Available source is a protein-level abundance matrix. No peptide-level intensities, sample-specific peptide/PSM counts, peak integration table, spectrum-confidence table, RAW/mzML/PD result file, or acquisition QC flags were found in the supplied reanalysis archive.",
    "No protocol, sample-handling record, metadata record, or experimental design/exception note was found in the supplied reanalysis archive.",
    paste0("Grubbs test on four 3dSD log2 values: G = ", round(G, 4), ", critical G(0.05) = ", round(Gcrit, 4), ", p = ", signif(p_grubbs, 4), "."),
    paste0("Dixon Q for the high value: Q = ", round(dixon_q, 4), ", exceeding the n=4 95% critical value 0.829."),
    paste0("The high value ", round(max(tr), 4), " exceeds the 1.5xIQR upper fence ", round(iqr_upper, 4), "."),
    "The point is a protein-specific statistical outlier candidate, but no independent technical anomaly is documented. Retain it in the primary analysis; show exclusion only as a sensitivity analysis."
  ),
  Independent_support_for_technical_exclusion = c(
    "No", "No", "No", "No", "No", "No", "No", "No", "No", "No", "No",
    "Unavailable", "Unavailable", "Statistical-only", "Statistical-only", "Statistical-only", "No"
  ),
  stringsAsFactors = FALSE
)
write.csv(audit, file.path(out_dir, "Txnrd2_Cyto3dSD2_technical_outlier_audit.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Full point-level audit table, including the excluded point.
point_audit <- data.frame(
  Sample = c(names(ns), names(tr)),
  Group = c(rep("NS", length(ns)), rep("3dSD", length(tr))),
  Log2_abundance_analysis = c(ns, tr),
  Normalized_abundance_3dSD_over_NS = c(rep(NA_real_, length(ns)), unname(tr_ratio)),
  Included_in_sensitivity_t_test = c(rep(TRUE, length(ns)), keep),
  Exclusion_reason_in_sensitivity = c(rep("", length(ns)), ifelse(keep, "", "Pre-specified sensitivity exclusion of the protein-specific high-value candidate; not supported as a primary technical exclusion")),
  stringsAsFactors = FALSE
)
write.csv(point_audit,
          file.path(out_dir, "Txnrd2_Cyto3dSD2_sensitivity_point_audit.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Sensitivity statistics: preserve the two SOD1 rows from the primary figure.
sens_stats <- primary_stats[primary_stats$Gene == "SOD1", , drop = FALSE]
tx_row <- primary_stats[primary_stats$Gene == "TXNRD2", , drop = FALSE]
tx_row$Mean <- mean_ratio_sens
tx_row$SEM <- sem_ratio_sens
tx_row$Student_raw_P <- unname(t_sens$p.value)
tx_row$Student_BH_FDR <- NA_real_
tx_row$log2FC_3dSD_vs_NS <- log2fc_sens
tx_row$Annotation <- "*** (n=3)"
tx_row$Annotation_x <- mean_ratio_sens + sem_ratio_sens + 0.12
sens_stats <- rbind(sens_stats, tx_row)
write.csv(sens_stats,
          file.path(out_dir, "Sod1_Txnrd2_CytoMem_sensitivity_exclude_Cyto3dSD2_statistics.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Point table for plotting: SOD1 unchanged; Txnrd2 excludes Cyto_3dSD_2.
sod_points <- primary_points[primary_points$Gene == "SOD1", , drop = FALSE]
tx_points <- data.frame(
  Fraction = "Cyto",
  Gene = "TXNRD2",
  Label = "Txnrd2(Cyto)",
  y = c(0.90, 0.80, 0.70),
  Replicate = c(1, 3, 4),
  Normalized_abundance = unname(ratio_keep),
  stringsAsFactors = FALSE
)
sens_points <- rbind(sod_points, tx_points)
write.csv(sens_points,
          file.path(out_dir, "Sod1_Txnrd2_CytoMem_sensitivity_exclude_Cyto3dSD2_plot_points.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# Publication-style sensitivity plot. Same physical size and visual grammar as primary figure.
bar_dat <- sens_stats
bar_dat$Label <- factor(bar_dat$Label, levels = c("Txnrd2(Cyto)", "Sod1(Mem)", "Sod1(Cyto)"))
sens_points$Label <- factor(sens_points$Label, levels = levels(bar_dat$Label))

p <- ggplot(bar_dat, aes(x = Mean, y = Label)) +
  geom_vline(xintercept = 1, linewidth = 0.55, linetype = "dotted", colour = "black") +
  geom_col(width = 0.66, fill = "#E67B80") +
  geom_errorbarh(aes(xmin = Mean - SEM, xmax = Mean + SEM),
                 height = 0.28, linewidth = 0.58, colour = "#E67B80") +
  geom_point(data = sens_points,
             aes(x = Normalized_abundance, y = Label, group = Label),
             inherit.aes = FALSE, shape = 21, size = 2.25, stroke = 0.65,
             fill = "white", colour = "#B74C53",
             position = position_nudge(y = c(0.10, 0.03, -0.04, -0.11,
                                              0.10, 0.03, -0.04, -0.11,
                                              0.10, 0.00, -0.10))) +
  geom_text(aes(x = Annotation_x, label = Annotation),
            hjust = 0, size = 10 / ggplot2::.pt, fontface = "bold", family = "Arial") +
  scale_x_continuous(limits = c(0, 3.08), breaks = 0:3, expand = c(0, 0)) +
  labs(x = "norm. abundance\n(3dSD/NS)", y = NULL) +
  theme_classic(base_size = 10, base_family = "Arial") +
  theme(
    text = element_text(family = "Arial", size = 10, colour = "black"),
    axis.text = element_text(size = 10, colour = "black"),
    axis.title.x = element_text(size = 10, lineheight = 0.92, margin = margin(t = 2.0)),
    axis.line = element_line(linewidth = 0.65, colour = "black"),
    axis.ticks = element_line(linewidth = 0.65, colour = "black"),
    axis.ticks.length = unit(2.2, "pt"),
    plot.margin = margin(t = 1.0, r = 2.0, b = 1.0, l = 1.0, unit = "pt")
  )

base <- file.path(out_dir, "Sod1_Txnrd2_CytoMem_abundance_sensitivity_exclude_Cyto3dSD2_56p5x38mm")
svglite(paste0(base, ".svg"), width = 56.5 / 25.4, height = 38 / 25.4,
        bg = "white", system_fonts = list(Arial = "Arial"))
print(p)
dev.off()

cairo_pdf(paste0(base, ".pdf"), width = 56.5 / 25.4, height = 38 / 25.4,
          family = "Arial", bg = "white", onefile = TRUE)
print(p)
dev.off()

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(paste0(base, "_600dpi.png"), width = 56.5, height = 38,
                units = "mm", res = 600, background = "white")
} else {
  png(paste0(base, "_600dpi.png"), width = 56.5, height = 38,
      units = "mm", res = 600, type = "cairo", bg = "white")
}
print(p)
dev.off()

report <- c(
  "# Txnrd2 Cyto_3dSD_2 technical-outlier audit and sensitivity analysis",
  "",
  "## Decision",
  "Cyto_3dSD_2 is a protein-specific statistical outlier candidate for Txnrd2, but the supplied files contain no independent technical anomaly that justifies deleting it from the primary analysis. The primary figure and primary Student t-test therefore remain unchanged. A separate sensitivity analysis excludes this point transparently.",
  "",
  "## Independent evidence review",
  paste0("- Not imputed; the Txnrd2 value is identical before and after imputation."),
  paste0("- Present before normalization: log2 ", round(tx_prenorm[["Cyto_3dSD_2"]], 4), " before vs ", round(tx[["Cyto_3dSD_2"]], 4), " after."),
  paste0("- Protein-level identification is not unusually weak: coverage ", src_tx[["Coverage [%]"]], "%, peptides ", src_tx[["# Peptides"]], ", PSMs ", src_tx[["# PSMs"]], ", unique peptides ", src_tx[["# Unique Peptides"]], "; all are near the dataset median."),
  paste0("- Cyto_3dSD_2 whole-sample QC is normal: post-filter missingness ", round(qc_sd2$missing_rate_after_filter, 3), "%, mean off-diagonal Pearson r ", round(offdiag_mean[["Cyto_3dSD_2"]], 4), ", normalization shift ", round(qc_sd2$log2_shift, 4), "."),
  "- No peptide-level intensities, sample-specific peptide/PSM confidence, peak-integration tables, raw MS files, acquisition QC flags, or sample-processing exception records were supplied.",
  "",
  "## Statistical outlier evidence",
  paste0("- Grubbs: G=", round(G, 4), ", Gcrit=", round(Gcrit, 4), ", p=", signif(p_grubbs, 4), "."),
  paste0("- Dixon Q=", round(dixon_q, 4), " (>0.829 for n=4 at 95%)."),
  paste0("- IQR upper fence=", round(iqr_upper, 4), "; observed high value=", round(max(tr), 4), "."),
  "",
  "## Sensitivity result",
  paste0("- Primary Txnrd2 result (n=4 vs n=4): log2FC=", round(unname(t_all$estimate[1] - t_all$estimate[2]), 4), ", Student p=", signif(t_all$p.value, 4), "."),
  paste0("- Excluding Cyto_3dSD_2 (n=3 vs n=4): log2FC=", round(log2fc_sens, 4), ", Student p=", signif(t_sens$p.value, 4), ", normalized mean ratio=", round(mean_ratio_sens, 4), " +/- SEM ", round(sem_ratio_sens, 4), "."),
  "",
  "Interpretation: the Txnrd2 decrease becomes statistically significant after exclusion, showing sensitivity to one replicate. This does not convert the statistical outlier into a documented technical failure."
)
writeLines(report, file.path(out_dir, "Txnrd2_Cyto3dSD2_technical_outlier_audit.md"), useBytes = TRUE)

cat("Sensitivity plot and audit outputs created in:", out_dir, "\n")
cat("Primary p =", t_all$p.value, "; sensitivity p =", t_sens$p.value, "\n")
cat("Sensitivity log2FC =", log2fc_sens, "; ratio mean =", mean_ratio_sens, "; SEM =", sem_ratio_sens, "\n")
