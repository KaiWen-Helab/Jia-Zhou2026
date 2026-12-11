# Sample-level deltaPSI heatmap
# Input: sample_level_PSI.csv (long format)
# Required columns:
# event_id, gene, event_type, sample, group, cohort, PSI,
# TEM_NS_significant, exact_event_match
#
# IMPORTANT:
# Edit reference_map below to reflect the actual experimental design.
# PSI must be on a consistent scale (0-1 OR 0-100) across all samples.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

input_file <- "sample_level_PSI.csv"
out_prefix <- "sample_level_deltaPSI"

dat <- read_csv(input_file, show_col_types = FALSE)

required <- c("event_id", "gene", "event_type", "sample", "group",
              "cohort", "PSI", "TEM_NS_significant", "exact_event_match")
missing_cols <- setdiff(required, names(dat))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# ---- 1. Set the NS reference group for each cohort ----
# Example only: replace cohort names and reference groups with the real design.
# Each row maps a cohort to the NS samples used as its baseline.
reference_map <- tibble::tribble(
  ~cohort, ~reference_group,
  "cohort1", "NS1",
  "cohort2", "NS2"
)

# If your data encode NS1, SD, NS2 and TEM as four groups in one shared cohort,
# do NOT use the example mapping blindly. Define the correct cohort/reference
# relationship based on the experimental design.

dat <- dat %>%
  mutate(
    PSI = as.numeric(PSI),
    event_type = factor(event_type, levels = c("SE", "A5SS", "A3SS", "MXE", "RI")),
    TEM_NS_significant = as.character(TEM_NS_significant),
    exact_event_match = as.character(exact_event_match)
  )

if (any(!is.finite(dat$PSI), na.rm = TRUE)) {
  stop("PSI contains non-finite values.")
}

# Join the appropriate NS reference group to every sample.
dat <- dat %>% left_join(reference_map, by = "cohort")
if (any(is.na(dat$reference_group))) {
  stop("Some cohorts have no reference_group in reference_map. Please edit reference_map.")
}

ns_means <- dat %>%
  filter(group == reference_group) %>%
  group_by(cohort, event_id) %>%
  summarise(NS_mean_PSI = mean(PSI, na.rm = TRUE), .groups = "drop")

dat_delta <- dat %>%
  left_join(ns_means, by = c("cohort", "event_id")) %>%
  mutate(deltaPSI = PSI - NS_mean_PSI)

if (any(is.na(dat_delta$NS_mean_PSI))) {
  stop("Some cohort/event combinations lack an NS reference PSI.")
}

# ---- 2. Build event-level annotations and sample x event matrix ----
# One event per gene is expected in the displayed figure.
event_info <- dat_delta %>%
  distinct(event_id, gene, event_type, TEM_NS_significant, exact_event_match)

if (anyDuplicated(event_info$gene)) {
  warning("More than one event per gene detected. The plot will retain one event per event_id; ",
          "ensure this matches the intended one-event-per-gene selection.")
}

# Define the sample order to reproduce the displayed panel.
sample_order <- dat_delta %>%
  distinct(sample, group) %>%
  mutate(group = factor(group, levels = c("NS1", "SD", "NS2", "TEM"))) %>%
  arrange(group, sample) %>%
  pull(sample)

# Order events by the mean SD deltaPSI, ascending.
event_order <- dat_delta %>%
  filter(group == "SD") %>%
  group_by(event_id) %>%
  summarise(SD_deltaPSI = mean(deltaPSI, na.rm = TRUE), .groups = "drop") %>%
  arrange(SD_deltaPSI) %>%
  pull(event_id)

mat_df <- dat_delta %>%
  select(sample, event_id, deltaPSI) %>%
  distinct() %>%
  pivot_wider(names_from = event_id, values_from = deltaPSI) %>%
  as.data.frame()

rownames(mat_df) <- mat_df$sample
mat_df$sample <- NULL
mat <- as.matrix(mat_df)
mat <- mat[sample_order, event_order, drop = FALSE]

# Annotation values in the same event order.
event_info <- event_info %>%
  slice(match(event_order, event_id))

# Normalize common yes/no encodings for annotations.
sig <- ifelse(tolower(event_info$TEM_NS_significant) %in%
                c("yes", "true", "1", "significant", "sig"),
              "Significant in TEM vs NS", "Not significant")
matched <- ifelse(tolower(event_info$exact_event_match) %in%
                    c("yes", "true", "1", "matched", "event matched"),
                  "Event matched", "No exact event match")

ha <- HeatmapAnnotation(
  `Gene significant in TEM vs NS` = anno_simple(
    factor(sig, levels = c("Not significant", "Significant in TEM vs NS")),
    col = c("Not significant" = "#D9D9D9",
            "Significant in TEM vs NS" = "#F08045"),
    height = unit(3, "mm")
  ),
  `Exact event matched` = anno_simple(
    factor(matched, levels = c("Event matched", "No exact event match")),
    col = c("Event matched" = "#4C9382",
            "No exact event match" = "#BDBDBD"),
    height = unit(3, "mm")
  ),
  `Event type` = anno_simple(
    event_info$event_type,
    col = c("SE" = "#8172B2", "A5SS" = "#55A868",
            "A3SS" = "#C44E52", "MXE" = "#4C72B0",
            "RI" = "#E6864A"),
    height = unit(3, "mm")
  ),
  annotation_name_side = "left",
  gap = unit(1, "mm")
)

# Symmetric color limits centered at zero.
lim <- max(abs(mat), na.rm = TRUE)
if (!is.finite(lim) || lim == 0) lim <- 0.1
col_fun <- colorRamp2(c(-lim, 0, lim), c("#2166AC", "#F7F7F7", "#B2182B"))

row_group <- dat_delta %>%
  distinct(sample, group) %>%
  slice(match(sample_order, sample)) %>%
  pull(group)

ht <- Heatmap(
  mat,
  name = expression(Delta*PSI),
  col = col_fun,
  top_annotation = ha,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_side = "left",
  row_split = factor(row_group, levels = c("NS1", "SD", "NS2", "TEM")),
  row_title = NULL,
  column_title = "All 3dSD-associated genes (one event per gene, ordered by 3dSD \u0394PSI)",
  heatmap_legend_param = list(
    title = expression(Delta*PSI~"vs same-cohort NS mean"),
    at = pretty(c(-lim, lim), n = 5)
  ),
  border = TRUE,
  use_raster = TRUE
)

pdf(paste0(out_prefix, ".pdf"), width = 16, height = 7)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "top")
dev.off()

png(paste0(out_prefix, ".png"), width = 3200, height = 1400, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "top")
dev.off()

write_csv(
  as.data.frame(mat) %>% tibble::rownames_to_column("sample"),
  paste0(out_prefix, "_matrix.csv")
)

message("Done. Check reference_map and sample/event annotations against the original analysis.")
