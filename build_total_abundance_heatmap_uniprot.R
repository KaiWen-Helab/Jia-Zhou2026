#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(curl)
  library(dplyr)
  library(grid)
  library(jsonlite)
  library(magick)
  library(readr)
  library(readxl)
  library(svglite)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop(
    "Usage: Rscript build_total_abundance_heatmap_uniprot.R ",
    "<project_root> <analysis_results_hybrid_dir> [refresh_uniprot]"
  )
}

project_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
base_dir <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
refresh_uniprot <- length(args) >= 3 &&
  tolower(args[[3]]) %in% c("true", "1", "yes", "refresh")
output_dir <- file.path(
  base_dir, "figures", "total_abundance_heatmap_uniprot_exclusive"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(1)
options(timeout = 600)

fraction_specs <- list(
  Nuc = list(
    file = "20220213_faims_cjy_nuc_Proteins quantification.xlsx",
    normalization = "none",
    sample_map = c(
      "Abundance-ns_1" = "Nuc_NS_1",
      "Abundance-ns_2" = "Nuc_NS_2",
      "Abundance-ns_3" = "Nuc_NS_3",
      "Abundance-ns_4" = "Nuc_NS_4",
      "Abundance_sd_1" = "Nuc_3dSD_1",
      "Abundance_sd_2" = "Nuc_3dSD_2",
      "Abundance_sd_3" = "Nuc_3dSD_3",
      "Abundance_sd_4" = "Nuc_3dSD_4"
    )
  ),
  Cyto = list(
    file = "20220213_faims_cjy_cyto_Proteins quantification.xlsx",
    normalization = "median_centering",
    sample_map = c(
      "Abundance_ns_1" = "Cyto_NS_1",
      "Abundance_ns_2" = "Cyto_NS_2",
      "Abundance_ns_3" = "Cyto_NS_3",
      "Abundance_ns_4" = "Cyto_NS_4",
      "Abundance_sd_1" = "Cyto_3dSD_1",
      "Abundance_sd_2" = "Cyto_3dSD_2",
      "Abundance_sd_3" = "Cyto_3dSD_3",
      "Abundance_sd_4" = "Cyto_3dSD_4"
    )
  ),
  Mem = list(
    file = "20220213_faims_cjy_mem_Proteing quantification.xlsx",
    normalization = "median_centering",
    sample_map = c(
      "Abundance-ns_1" = "Mem_NS_1",
      "Abundance-ns_2" = "Mem_NS_2",
      "Abundance-ns_3" = "Mem_NS_3",
      "Abundance-ns_4" = "Mem_NS_4",
      "Abundance_sd_1" = "Mem_3dSD_1",
      "Abundance_sd_2" = "Mem_3dSD_2",
      "Abundance_sd_3" = "Mem_3dSD_3",
      "Abundance_sd_4" = "Mem_3dSD_4"
    )
  )
)

first_nonempty <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  if (length(x)) x[[1]] else NA_character_
}

extract_gene <- function(description) {
  hit <- regexec("\\bGN=([^ ]+)", description, perl = TRUE)
  pieces <- regmatches(description, hit)
  out <- vapply(
    pieces,
    function(x) if (length(x) >= 2) toupper(x[[2]]) else NA_character_,
    character(1)
  )
  out
}

median_center_log2 <- function(x) {
  medians <- apply(x, 2, median, na.rm = TRUE)
  if (any(!is.finite(medians))) {
    stop("Cannot median-center a sample without observed values.")
  }
  global_median <- median(medians)
  centered <- sweep(x, 2, medians, "-")
  centered <- centered + global_median
  list(
    matrix = centered,
    sample_medians = medians,
    global_median = global_median,
    shifts = global_median - medians
  )
}

impute_left_shifted_gaussian <- function(x, seed = 1) {
  set.seed(seed)
  mask <- is.na(x)
  rows <- vector("list", ncol(x))
  for (j in seq_len(ncol(x))) {
    observed <- x[!mask[, j], j]
    observed_mean <- mean(observed)
    observed_sd <- sd(observed)
    if (!is.finite(observed_sd) || observed_sd <= 0) {
      stop("Degenerate observed SD for sample: ", colnames(x)[[j]])
    }
    center <- observed_mean - 1.8 * observed_sd
    width <- 0.3 * observed_sd
    n_missing <- sum(mask[, j])
    if (n_missing) {
      x[mask[, j], j] <- rnorm(n_missing, mean = center, sd = width)
    }
    rows[[j]] <- data.frame(
      sample = colnames(x)[[j]],
      observed_n_before_imputation = length(observed),
      missing_n_before_imputation = n_missing,
      percent_imputed = 100 * n_missing / nrow(x),
      observed_mean_log2 = observed_mean,
      observed_sd_log2 = observed_sd,
      imputation_center_mean_minus_1.8SD = center,
      imputation_width_0.3SD = width,
      random_seed = seed,
      stringsAsFactors = FALSE
    )
  }
  if (anyNA(x)) stop("Full heatmap matrix still contains missing values.")
  list(matrix = x, mask = mask, summary = bind_rows(rows))
}

api_fetch <- function(url, handle = NULL, attempts = 6) {
  last_error <- NULL
  for (i in seq_len(attempts)) {
    result <- try(
      curl_fetch_memory(
        url,
        if (is.null(handle)) {
          new_handle(
            useragent = "Codex subcellular proteomics heatmap/1.0"
          )
        } else {
          handle
        }
      ),
      silent = TRUE
    )
    if (!inherits(result, "try-error") &&
        result$status_code >= 200 &&
        result$status_code < 400) {
      return(result)
    }
    last_error <- result
    Sys.sleep(min(2 ^ (i - 1), 20))
  }
  stop("UniProt API request failed: ", url, "\n", last_error)
}

header_value <- function(raw_headers, name) {
  lines <- strsplit(rawToChar(raw_headers), "\r?\n")[[1]]
  hit <- grep(
    paste0("^", name, ":"), lines,
    ignore.case = TRUE, value = TRUE
  )
  if (!length(hit)) return(NA_character_)
  trimws(sub("^[^:]+:", "", tail(hit, 1)))
}

write_gz_text <- function(text, path) {
  con <- gzfile(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(charToRaw(text), con)
}

nested_chr <- function(x, path) {
  cur <- x
  for (key in path) {
    if (is.null(cur) || is.null(cur[[key]])) return(NA_character_)
    cur <- cur[[key]]
  }
  if (!length(cur) || is.null(cur)) NA_character_ else as.character(cur[[1]])
}

fractions <- c("Nuc", "Cyto", "Mem")
fraction_display <- c(
  "Nuc" = "Nucleus",
  "Cyto" = "Cytosol",
  "Mem" = "Membrane"
)
matrix_filename <- "log2_analysis_imputed_protein_matrix.csv"

read_final_fraction <- function(fraction) {
  path <- file.path(base_dir, fraction, matrix_filename)
  if (!file.exists(path)) stop("Missing final hybrid matrix: ", path)
  dat <- read_csv(path, show_col_types = FALSE)
  required <- c("Accession", "Description", "Gene", "Fraction")
  missing_required <- setdiff(required, names(dat))
  if (length(missing_required)) {
    stop(
      "Missing annotation columns in ", path, ": ",
      paste(missing_required, collapse = ", ")
    )
  }
  sample_cols <- grep(
    paste0("^", fraction, "_(NS|3dSD)_[1-4]$"),
    names(dat), value = TRUE
  )
  expected_samples <- c(
    paste0(fraction, "_NS_", 1:4),
    paste0(fraction, "_3dSD_", 1:4)
  )
  if (!identical(sample_cols, expected_samples)) {
    stop(
      fraction, ": unexpected sample order. Observed: ",
      paste(sample_cols, collapse = ", ")
    )
  }
  if (anyDuplicated(dat$Accession)) {
    stop(fraction, ": duplicate Accessions in final hybrid matrix.")
  }
  values <- as.matrix(dat[, sample_cols, drop = FALSE])
  storage.mode(values) <- "double"
  if (anyNA(values) || any(!is.finite(values))) {
    stop(fraction, ": final analysis matrix contains non-finite values.")
  }
  list(
    fraction = fraction,
    path = path,
    md5 = unname(tools::md5sum(path)),
    data = dat,
    sample_cols = sample_cols,
    values = values
  )
}

fraction_data <- lapply(fractions, read_final_fraction)
names(fraction_data) <- fractions

all_accessions <- sort(unique(unlist(lapply(
  fraction_data, function(x) x$data$Accession
))))
if (length(all_accessions) != 6418) {
  stop(
    "Expected 6418 unique proteins from current hybrid matrices; observed ",
    length(all_accessions), "."
  )
}

experimental_annotations <- bind_rows(lapply(
  fraction_data,
  function(x) {
    x$data |>
      select(Accession, Description, Gene, Fraction)
  }
)) |>
  group_by(Accession) |>
  summarise(
    Gene = first_nonempty(Gene),
    Description = first_nonempty(Description),
    .groups = "drop"
  ) |>
  right_join(data.frame(Accession = all_accessions), by = "Accession") |>
  arrange(Accession)

sample_order <- unlist(lapply(
  fraction_data, function(x) x$sample_cols
), use.names = FALSE)
combined_log2 <- matrix(
  NA_real_,
  nrow = length(all_accessions),
  ncol = length(sample_order),
  dimnames = list(all_accessions, sample_order)
)
presence <- matrix(
  FALSE,
  nrow = length(all_accessions),
  ncol = length(fractions),
  dimnames = list(all_accessions, fractions)
)

for (fraction in fractions) {
  x <- fraction_data[[fraction]]
  row_index <- match(x$data$Accession, all_accessions)
  combined_log2[row_index, x$sample_cols] <- x$values
  presence[row_index, fraction] <- TRUE
}

structural_missing_mask <- is.na(combined_log2)
structural_missing_n <- sum(structural_missing_mask)
imputed_union <- impute_left_shifted_gaussian(combined_log2, seed = 1)
combined_imputed_log2 <- imputed_union$matrix
stopifnot(all(
  combined_imputed_log2[!structural_missing_mask] ==
    combined_log2[!structural_missing_mask]
))

row_means <- rowMeans(combined_imputed_log2)
row_sds <- apply(combined_imputed_log2, 1, sd)
constant_rows <- !is.finite(row_sds) | row_sds <= 0
row_z <- sweep(combined_imputed_log2, 1, row_means, "-")
row_z[!constant_rows, ] <- sweep(
  row_z[!constant_rows, , drop = FALSE],
  1, row_sds[!constant_rows], "/"
)
row_z[constant_rows, ] <- 0

sample_metadata <- data.frame(
  Sample = sample_order,
  Fraction_code = sub("_.*$", "", sample_order),
  Condition = ifelse(grepl("_NS_", sample_order), "NS", "3dSD"),
  Replicate = as.integer(sub("^.*_", "", sample_order)),
  stringsAsFactors = FALSE
) |>
  mutate(
    Fraction = unname(fraction_display[Fraction_code]),
    Fraction = factor(
      Fraction,
      levels = unname(fraction_display[fractions])
    ),
    Condition = factor(Condition, levels = c("NS", "3dSD")),
    Normalization_used = ifelse(
      Fraction_code == "Nuc",
      "none",
      "median_centering"
    )
  )

protein_presence <- data.frame(
  Accession = all_accessions,
  Present_in_Nuc_final_matrix = presence[, "Nuc"],
  Present_in_Cyto_final_matrix = presence[, "Cyto"],
  Present_in_Mem_final_matrix = presence[, "Mem"],
  Fractions_present_n = rowSums(presence),
  Structural_missing_cells_imputed = rowSums(structural_missing_mask),
  stringsAsFactors = FALSE
)

source_files <- data.frame(
  Fraction = fractions,
  Input_matrix = vapply(fraction_data, function(x) x$path, character(1)),
  Input_md5 = vapply(fraction_data, function(x) x$md5, character(1)),
  Protein_rows = vapply(fraction_data, function(x) nrow(x$data), integer(1)),
  Sample_columns = vapply(
    fraction_data, function(x) length(x$sample_cols), integer(1)
  ),
  stringsAsFactors = FALSE
)

annotation_file <- file.path(
  output_dir, "uniprot_subcellular_location_annotations_all_proteins.csv"
)
api_metadata_file <- file.path(output_dir, "uniprot_api_metadata.csv")
raw_api_file <- file.path(
  output_dir, "uniprot_idmapping_results_raw.json.gz"
)

classify_location_term <- function(value) {
  low <- tolower(trimws(value))
  if (grepl("membrane", low, fixed = TRUE)) return("Membrane")
  if (grepl("^nucleus([, ]|$)", low, perl = TRUE)) return("Nucleus")
  if (grepl("^cytoplasm([, ]|$)", low, perl = TRUE) ||
      identical(low, "cytosol")) {
    return("Cytoplasm")
  }
  "Other"
}

extract_locations <- function(entry) {
  comments <- entry$comments
  if (is.null(comments) || !length(comments)) {
    return(list(values = character(), ids = character()))
  }
  comments <- Filter(
    function(x) identical(x$commentType, "SUBCELLULAR LOCATION"),
    comments
  )
  location_objects <- unlist(
    lapply(comments, function(x) x$subcellularLocations),
    recursive = FALSE
  )
  if (!length(location_objects)) {
    return(list(values = character(), ids = character()))
  }
  values <- vapply(
    location_objects,
    function(x) {
      if (is.null(x$location$value)) NA_character_
      else as.character(x$location$value)
    },
    character(1)
  )
  ids <- vapply(
    location_objects,
    function(x) {
      if (is.null(x$location$id)) NA_character_
      else as.character(x$location$id)
    },
    character(1)
  )
  keep <- !is.na(values) & nzchar(values)
  list(values = unique(values[keep]), ids = unique(ids[keep]))
}

extract_protein_name <- function(entry) {
  value <- nested_chr(
    entry,
    c("proteinDescription", "recommendedName", "fullName", "value")
  )
  if (!is.na(value)) return(value)
  names_list <- entry$proteinDescription$submissionNames
  if (is.null(names_list) || !length(names_list)) return(NA_character_)
  nested_chr(names_list[[1]], c("fullName", "value"))
}

extract_gene_primary <- function(entry) {
  genes <- entry$genes
  if (is.null(genes) || !length(genes)) return(NA_character_)
  nested_chr(genes[[1]], c("geneName", "value"))
}

flatten_mapping_result <- function(result) {
  entry <- result$to
  locations <- extract_locations(entry)
  location_classes <- if (length(locations$values)) {
    vapply(locations$values, classify_location_term, character(1))
  } else {
    character()
  }
  data.frame(
    Input_accession = as.character(result$from),
    Primary_accession = if (is.null(entry$primaryAccession)) {
      NA_character_
    } else {
      as.character(entry$primaryAccession)
    },
    UniProt_entry_id = if (is.null(entry$uniProtkbId)) {
      NA_character_
    } else {
      as.character(entry$uniProtkbId)
    },
    Reviewed = !is.null(entry$entryType) &&
      grepl("UniProtKB reviewed", entry$entryType, fixed = TRUE),
    UniProt_entry_type = if (is.null(entry$entryType)) {
      NA_character_
    } else {
      as.character(entry$entryType)
    },
    Taxon_ID = if (is.null(entry$organism$taxonId)) {
      NA_integer_
    } else {
      as.integer(entry$organism$taxonId)
    },
    UniProt_gene_primary = extract_gene_primary(entry),
    UniProt_protein_name = extract_protein_name(entry),
    UniProt_location_values = paste(locations$values, collapse = " | "),
    UniProt_location_IDs = paste(locations$ids, collapse = " | "),
    Broad_location_classes = paste(
      unique(location_classes), collapse = " | "
    ),
    stringsAsFactors = FALSE
  )
}

strict_classify <- function(mapped, taxon_id, location_values) {
  if (!isTRUE(mapped)) {
    return(c("Other proteins", "No active UniProtKB mapping"))
  }
  if (is.na(taxon_id) || taxon_id != 10090) {
    return(c("Other proteins", "Mapped entry is not Mus musculus"))
  }
  if (is.na(location_values) || !nzchar(location_values)) {
    return(c(
      "Other proteins",
      "No structured UniProt subcellular-location term"
    ))
  }
  terms <- strsplit(location_values, " \\| ", perl = TRUE)[[1]]
  classes <- unique(vapply(
    terms, classify_location_term, character(1)
  ))
  if (length(classes) == 1 && classes == "Nucleus") {
    return(c(
      "UniProt-exclusive nucleus",
      "All structured location terms are Nucleus descendants"
    ))
  }
  if (length(classes) == 1 && classes == "Cytoplasm") {
    return(c(
      "UniProt-exclusive cytoplasm",
      "All structured location terms are Cytoplasm descendants"
    ))
  }
  if (length(classes) == 1 && classes == "Membrane") {
    return(c(
      "UniProt-exclusive membrane",
      "All structured location terms contain membrane"
    ))
  }
  if ("Other" %in% classes) {
    return(c(
      "Other proteins",
      "Contains a structured location outside nucleus/cytoplasm/membrane"
    ))
  }
  c(
    "Other proteins",
    "Contains structured terms from multiple target compartments"
  )
}

cache_ok <- FALSE
if (file.exists(annotation_file) && !refresh_uniprot) {
  cached <- read_csv(annotation_file, show_col_types = FALSE)
  cache_ok <- "Accession" %in% names(cached) &&
    setequal(cached$Accession, all_accessions)
}

if (cache_ok) {
  uniprot_annotations <- cached |>
    arrange(match(Accession, all_accessions))
  if (file.exists(api_metadata_file)) {
    api_metadata <- read_csv(api_metadata_file, show_col_types = FALSE)
  } else {
    api_metadata <- data.frame(
      UniProt_release = NA_character_,
      UniProt_release_date = NA_character_,
      ID_mapping_job = NA_character_,
      Retrieved_at = NA_character_,
      Input_accessions = length(all_accessions),
      Mapped_accessions = sum(uniprot_annotations$Mapped),
      Failed_accessions = sum(!uniprot_annotations$Mapped),
      Cache_reused = TRUE,
      stringsAsFactors = FALSE
    )
  }
  api_metadata$Cache_reused <- TRUE
} else {
  submit_handle <- new_handle(
    useragent = "Codex subcellular proteomics heatmap/1.0"
  )
  handle_setform(
    submit_handle,
    ids = paste(all_accessions, collapse = ","),
    from = "UniProtKB_AC-ID",
    to = "UniProtKB"
  )
  submission_response <- api_fetch(
    "https://rest.uniprot.org/idmapping/run",
    handle = submit_handle
  )
  submission <- fromJSON(
    rawToChar(submission_response$content),
    simplifyVector = FALSE
  )
  job_id <- submission$jobId
  if (is.null(job_id) || !nzchar(job_id)) {
    stop("UniProt ID mapping submission did not return a jobId.")
  }

  ready <- FALSE
  for (attempt in seq_len(120)) {
    status_handle <- new_handle(
      useragent = "Codex subcellular proteomics heatmap/1.0",
      followlocation = FALSE
    )
    status_response <- api_fetch(
      paste0("https://rest.uniprot.org/idmapping/status/", job_id),
      handle = status_handle
    )
    if (status_response$status_code == 303) {
      ready <- TRUE
      break
    }
    status_body <- fromJSON(
      rawToChar(status_response$content),
      simplifyVector = FALSE
    )
    if (identical(status_body$jobStatus, "RUNNING")) {
      Sys.sleep(3)
      next
    }
    if (identical(status_body$jobStatus, "FAILED")) {
      stop("UniProt ID mapping job failed: ", job_id)
    }
    if (!is.null(status_body$results) ||
        !is.null(status_body$failedIds) ||
        identical(status_body$jobStatus, "FINISHED")) {
      ready <- TRUE
      break
    }
    Sys.sleep(3)
  }
  if (!ready) stop("Timed out waiting for UniProt ID mapping job: ", job_id)

  fields <- paste(
    c(
      "accession", "id", "reviewed", "gene_primary",
      "protein_name", "organism_id", "cc_subcellular_location"
    ),
    collapse = ","
  )
  results_url <- paste0(
    "https://rest.uniprot.org/idmapping/uniprotkb/results/stream/",
    job_id,
    "?format=json&fields=",
    fields
  )
  results_response <- api_fetch(results_url)
  raw_results <- rawToChar(results_response$content)
  write_gz_text(raw_results, raw_api_file)
  parsed_results <- fromJSON(raw_results, simplifyVector = FALSE)

  flat_results <- bind_rows(lapply(
    parsed_results$results, flatten_mapping_result
  ))
  selected_results <- flat_results |>
    mutate(
      Mouse_priority = !is.na(Taxon_ID) & Taxon_ID == 10090,
      Reviewed_priority = ifelse(is.na(Reviewed), FALSE, Reviewed)
    ) |>
    group_by(Input_accession) |>
    mutate(Mapped_target_count = n()) |>
    arrange(
      desc(Mouse_priority),
      desc(Reviewed_priority),
      Primary_accession
    ) |>
    slice_head(n = 1) |>
    ungroup() |>
    select(-Mouse_priority, -Reviewed_priority)

  uniprot_annotations <- data.frame(
    Accession = all_accessions,
    stringsAsFactors = FALSE
  ) |>
    left_join(
      selected_results,
      by = c("Accession" = "Input_accession")
    ) |>
    mutate(
      Mapped = !is.na(Primary_accession),
      Mapped_target_count = replace_na(Mapped_target_count, 0L)
    )

  strict_results <- t(vapply(
    seq_len(nrow(uniprot_annotations)),
    function(i) {
      strict_classify(
        uniprot_annotations$Mapped[[i]],
        uniprot_annotations$Taxon_ID[[i]],
        uniprot_annotations$UniProt_location_values[[i]]
      )
    },
    character(2)
  ))
  uniprot_annotations$Strict_category <- strict_results[, 1]
  uniprot_annotations$Strict_reason <- strict_results[, 2]
  uniprot_annotations <- uniprot_annotations |>
    left_join(experimental_annotations, by = "Accession") |>
    arrange(match(Accession, all_accessions))

  api_metadata <- data.frame(
    UniProt_release = header_value(
      results_response$headers, "X-UniProt-Release"
    ),
    UniProt_release_date = header_value(
      results_response$headers, "X-UniProt-Release-Date"
    ),
    API_deployment_date = header_value(
      results_response$headers, "X-API-Deployment-Date"
    ),
    ID_mapping_job = job_id,
    Retrieved_at = format(
      Sys.time(), "%Y-%m-%dT%H:%M:%S%z"
    ),
    Input_accessions = length(all_accessions),
    Mapped_accessions = sum(uniprot_annotations$Mapped),
    Failed_accessions = sum(!uniprot_annotations$Mapped),
    Cache_reused = FALSE,
    Classification_rule = paste(
      "Exclusive only when every structured UniProt location term maps",
      "to one broad class: Nucleus prefix, Cytoplasm prefix/Cytosol,",
      "or any term containing membrane; mixed/other/unannotated entries",
      "remain Other proteins."
    ),
    stringsAsFactors = FALSE
  )
}

if (!"Gene" %in% names(uniprot_annotations)) {
  uniprot_annotations <- uniprot_annotations |>
    left_join(experimental_annotations, by = "Accession")
}
if (!"Strict_category" %in% names(uniprot_annotations)) {
  stop("Cached UniProt annotation table lacks Strict_category.")
}

# SECTION_PLOT

selection_columns <- c(
  names(protein_presence)[-1],
  "Included_in_left_heatmap",
  "Heatmap_category",
  "Heatmap_selection_reason"
)
uniprot_annotations <- uniprot_annotations |>
  select(-any_of(selection_columns)) |>
  left_join(protein_presence, by = "Accession") |>
  mutate(
    Included_in_left_heatmap = case_when(
      Strict_category == "UniProt-exclusive nucleus" &
        Present_in_Nuc_final_matrix ~ TRUE,
      Strict_category == "UniProt-exclusive cytoplasm" &
        Present_in_Cyto_final_matrix ~ TRUE,
      Strict_category == "UniProt-exclusive membrane" &
        Present_in_Mem_final_matrix ~ TRUE,
      TRUE ~ FALSE
    ),
    Heatmap_category = ifelse(
      Included_in_left_heatmap, Strict_category, "Other proteins"
    ),
    Heatmap_selection_reason = case_when(
      Included_in_left_heatmap ~ paste0(
        Strict_reason, "; detected in the corresponding final fraction matrix"
      ),
      Strict_category == "UniProt-exclusive nucleus" ~
        "Strict nucleus-only annotation, but absent from final Nuc matrix",
      Strict_category == "UniProt-exclusive cytoplasm" ~
        "Strict cytoplasm-only annotation, but absent from final Cyto matrix",
      Strict_category == "UniProt-exclusive membrane" ~
        "Strict membrane-only annotation, but absent from final Mem matrix",
      TRUE ~ Strict_reason
    )
  ) |>
  arrange(match(Accession, all_accessions))

location_levels <- c(
  "UniProt-exclusive nucleus",
  "UniProt-exclusive cytoplasm",
  "UniProt-exclusive membrane",
  "Other proteins"
)
location_labels <- c(
  "UniProt-exclusive nucleus" = "Nucleus only",
  "UniProt-exclusive cytoplasm" = "Cytoplasm only",
  "UniProt-exclusive membrane" = "Membrane only",
  "Other proteins" = "Other proteins"
)
location_colors <- c(
  "UniProt-exclusive nucleus" = "#D96B66",
  "UniProt-exclusive cytoplasm" = "#0B6574",
  "UniProt-exclusive membrane" = "#D79A2B",
  "Other proteins" = "#9A9A78"
)

fraction_mean_z <- cbind(
  Nucleus = rowMeans(row_z[, sample_metadata$Fraction_code == "Nuc"]),
  Cytosol = rowMeans(row_z[, sample_metadata$Fraction_code == "Cyto"]),
  Membrane = rowMeans(row_z[, sample_metadata$Fraction_code == "Mem"])
)
expected_fraction <- c(
  "UniProt-exclusive nucleus" = "Nucleus",
  "UniProt-exclusive cytoplasm" = "Cytosol",
  "UniProt-exclusive membrane" = "Membrane"
)

left_annotation <- uniprot_annotations |>
  filter(Included_in_left_heatmap) |>
  mutate(
    Heatmap_category = factor(Heatmap_category, levels = location_levels),
    Expected_fraction = unname(expected_fraction[as.character(
      Heatmap_category
    )]),
    Expected_fraction_mean_z = vapply(
      seq_len(n()),
      function(i) {
        fraction_mean_z[Accession[[i]], Expected_fraction[[i]]]
      },
      numeric(1)
    ),
    Other_fraction_max_mean_z = vapply(
      seq_len(n()),
      function(i) {
        max(fraction_mean_z[
          Accession[[i]],
          setdiff(colnames(fraction_mean_z), Expected_fraction[[i]])
        ])
      },
      numeric(1)
    ),
    Expected_fraction_specificity_z =
      Expected_fraction_mean_z - Other_fraction_max_mean_z
  ) |>
  arrange(
    Heatmap_category,
    desc(Expected_fraction_specificity_z),
    Accession
  )

left_ids <- left_annotation$Accession
right_ids <- setdiff(all_accessions, left_ids)
if (!length(left_ids) || !length(right_ids)) {
  stop("Both the left and right heatmap panels must contain proteins.")
}

left_matrix <- t(row_z[left_ids, , drop = FALSE])
right_matrix <- t(row_z[right_ids, , drop = FALSE])
right_hclust <- hclust(
  dist(t(right_matrix), method = "euclidean"),
  method = "complete"
)
right_ids_ordered <- right_ids[right_hclust$order]

left_category_vector <- factor(
  left_annotation$Heatmap_category,
  levels = location_levels
)
right_category_vector <- factor(
  rep("Other proteins", length(right_ids)),
  levels = location_levels
)
sample_split <- factor(
  sample_metadata$Fraction,
  levels = unname(fraction_display[fractions])
)

z_col_fun <- colorRamp2(
  c(-2, 0, 4),
  c("#08306B", "#FFFFFF", "#8B0000")
)

figure_width_mm <- 200
figure_height_mm <- 120
figure_width_in <- figure_width_mm / 25.4
figure_height_in <- figure_height_mm / 25.4
figure_font_pt <- 10
figure_font_family <- "Arial"
heatmap_raster_quality <- 4

make_heatmap_list <- function(use_raster_body = TRUE) {
  left_top <- HeatmapAnnotation(
    Location = left_category_vector,
    col = list(Location = location_colors),
    simple_anno_size = unit(4.5, "mm"),
    show_annotation_name = FALSE,
    annotation_name_gp = gpar(
      fontsize = figure_font_pt,
      fontface = "bold",
      fontfamily = figure_font_family
    ),
    annotation_legend_param = list(
      Location = list(
        title = "UniProt-exclusive\nlocation",
        at = location_levels,
        labels = unname(location_labels[location_levels]),
        title_gp = gpar(
          fontsize = figure_font_pt,
          fontface = "bold",
          fontfamily = figure_font_family
        ),
        labels_gp = gpar(
          fontsize = figure_font_pt,
          fontfamily = figure_font_family
        ),
        grid_width = unit(4, "mm"),
        grid_height = unit(4, "mm")
      )
    )
  )
  right_top <- HeatmapAnnotation(
    Location = right_category_vector,
    col = list(Location = location_colors),
    simple_anno_size = unit(4.5, "mm"),
    show_annotation_name = FALSE,
    show_legend = FALSE
  )

  left_ht <- Heatmap(
    left_matrix,
    name = "left_z",
    col = z_col_fun,
    na_col = "#EEEEEE",
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    show_heatmap_legend = FALSE,
    row_split = sample_split,
    row_gap = unit(1.2, "mm"),
    row_title = NULL,
    top_annotation = left_top,
    column_title = sprintf(
      "UniProt-exclusive proteins\n(n = %d)", ncol(left_matrix)
    ),
    column_title_gp = gpar(
      fontsize = figure_font_pt,
      fontface = "bold",
      fontfamily = figure_font_family
    ),
    rect_gp = gpar(col = NA),
    use_raster = use_raster_body,
    raster_device = "png",
    raster_quality = heatmap_raster_quality,
    width = unit(ncol(left_matrix), "null")
  )

  right_ht <- Heatmap(
    right_matrix,
    name = "Row Z-score\n(log2 abundance)",
    col = z_col_fun,
    na_col = "#EEEEEE",
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = right_hclust,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    show_row_names = TRUE,
    row_names_side = "right",
    row_names_gp = gpar(
      fontsize = figure_font_pt,
      fontfamily = figure_font_family
    ),
    show_column_names = FALSE,
    row_split = sample_split,
    row_gap = unit(1.2, "mm"),
    row_title = NULL,
    top_annotation = right_top,
    column_title = sprintf("Other proteins\n(n = %d)", ncol(right_matrix)),
    column_title_gp = gpar(
      fontsize = figure_font_pt,
      fontface = "bold",
      fontfamily = figure_font_family
    ),
    heatmap_legend_param = list(
      at = c(-2, 0, 4),
      title_gp = gpar(
        fontsize = figure_font_pt,
        fontface = "bold",
        fontfamily = figure_font_family
      ),
      labels_gp = gpar(
        fontsize = figure_font_pt,
        fontfamily = figure_font_family
      ),
      legend_height = unit(32, "mm")
    ),
    rect_gp = gpar(col = NA),
    use_raster = use_raster_body,
    raster_device = "png",
    raster_quality = heatmap_raster_quality,
    width = unit(ncol(right_matrix), "null")
  )
  left_ht + right_ht
}

draw_total_heatmap <- function(use_raster_body = TRUE) {
  draw(
    make_heatmap_list(use_raster_body = use_raster_body),
    ht_gap = unit(5, "mm"),
    merge_legends = TRUE,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    padding = unit(c(7, 5, 5, 5), "mm")
  )
}

svg_file <- file.path(
  output_dir, "total_abundance_heatmap_uniprot_exclusive.svg"
)
pdf_file <- file.path(
  output_dir, "total_abundance_heatmap_uniprot_exclusive.pdf"
)
png_file <- file.path(
  output_dir, "total_abundance_heatmap_uniprot_exclusive.png"
)
svg_compat_file <- file.path(
  output_dir,
  "total_abundance_heatmap_Edge_Illustrator_compatible.svg"
)
pdf_compat_file <- file.path(
  output_dir,
  "total_abundance_heatmap_Edge_Illustrator_compatible.pdf"
)
flat_svg_file <- file.path(
  output_dir,
  "total_abundance_heatmap_MAX_COMPAT_FLATTENED.svg"
)
flat_pdf_file <- file.path(
  output_dir,
  "total_abundance_heatmap_MAX_COMPAT_FLATTENED_PDF14.pdf"
)

svglite(
  svg_file,
  width = figure_width_in,
  height = figure_height_in,
  system_fonts = list(sans = figure_font_family),
  fix_text_size = FALSE
)
draw_total_heatmap(use_raster_body = TRUE)
dev.off()

cairo_pdf(
  pdf_file,
  width = figure_width_in,
  height = figure_height_in,
  family = figure_font_family
)
draw_total_heatmap(use_raster_body = TRUE)
dev.off()

png(
  png_file,
  width = figure_width_in,
  height = figure_height_in,
  units = "in",
  res = 300,
  type = "cairo-png",
  family = figure_font_family
)
draw_total_heatmap(use_raster_body = FALSE)
dev.off()

png_image <- image_read(png_file)
image_write(
  png_image,
  png_file,
  format = "png",
  density = "300x300"
)
stopifnot(file.copy(svg_file, svg_compat_file, overwrite = TRUE))
stopifnot(file.copy(pdf_file, pdf_compat_file, overwrite = TRUE))

flat_raster <- png::readPNG(png_file)
svglite(
  flat_svg_file,
  width = figure_width_in,
  height = figure_height_in,
  fix_text_size = FALSE
)
grid.newpage()
grid.raster(
  flat_raster,
  x = unit(0.5, "npc"),
  y = unit(0.5, "npc"),
  width = unit(1, "npc"),
  height = unit(1, "npc"),
  interpolate = FALSE
)
dev.off()

pdf(
  flat_pdf_file,
  width = figure_width_in,
  height = figure_height_in,
  onefile = TRUE,
  paper = "special",
  family = "sans",
  useDingbats = FALSE,
  version = "1.4",
  compress = TRUE,
  bg = "white"
)
grid.newpage()
grid.raster(
  flat_raster,
  x = unit(0.5, "npc"),
  y = unit(0.5, "npc"),
  width = unit(1, "npc"),
  height = unit(1, "npc"),
  interpolate = FALSE
)
dev.off()

# SECTION_EXPORT

summary_table <- uniprot_annotations |>
  count(Heatmap_category, name = "Protein_count") |>
  complete(
    Heatmap_category = location_levels,
    fill = list(Protein_count = 0L)
  ) |>
  mutate(
    Heatmap_category = factor(Heatmap_category, levels = location_levels),
    Percent_of_all_6418 = 100 * Protein_count / length(all_accessions)
  ) |>
  arrange(Heatmap_category)

strict_summary <- uniprot_annotations |>
  count(Strict_category, Strict_reason, name = "Protein_count") |>
  arrange(Strict_category, desc(Protein_count), Strict_reason)

left_export <- left_annotation

write_csv(uniprot_annotations, annotation_file)
write_csv(api_metadata, api_metadata_file)
write_csv(summary_table, file.path(
  output_dir, "uniprot_exclusive_location_summary.csv"
))
write_csv(strict_summary, file.path(
  output_dir, "uniprot_strict_classification_audit.csv"
))
write_csv(left_export, file.path(
  output_dir, "uniprot_exclusive_location_proteins_left_heatmap.csv"
))
write_csv(
  filter(left_export, Heatmap_category == location_levels[[1]]),
  file.path(output_dir, "uniprot_exclusive_nucleus_proteins.csv")
)
write_csv(
  filter(left_export, Heatmap_category == location_levels[[2]]),
  file.path(output_dir, "uniprot_exclusive_cytoplasm_proteins.csv")
)
write_csv(
  filter(left_export, Heatmap_category == location_levels[[3]]),
  file.path(output_dir, "uniprot_exclusive_membrane_proteins.csv")
)
write_csv(
  uniprot_annotations |>
    filter(!Included_in_left_heatmap) |>
    arrange(match(Accession, right_ids_ordered)),
  file.path(output_dir, "other_proteins_right_heatmap.csv")
)
write_csv(sample_metadata, file.path(
  output_dir, "total_heatmap_sample_metadata.csv"
))
write_csv(protein_presence, file.path(
  output_dir, "total_heatmap_protein_presence.csv"
))
write_csv(imputed_union$summary, file.path(
  output_dir, "total_heatmap_structural_imputation_summary.csv"
))
write_csv(source_files, file.path(output_dir, "source_matrix_audit.csv"))

write_matrix_gz <- function(x, path, first_column = "Accession") {
  out <- data.frame(
    Accession = rownames(x), x,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  names(out)[[1]] <- first_column
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.csv(out, con, row.names = FALSE, na = "")
}

write_matrix_gz(combined_imputed_log2, file.path(
  output_dir, "total_heatmap_combined_log2_imputed_matrix.csv.gz"
))
write_matrix_gz(row_z, file.path(
  output_dir, "total_heatmap_row_zscore_matrix.csv.gz"
))
write_matrix_gz(
  structural_missing_mask * 1L,
  file.path(output_dir, "total_heatmap_structural_imputation_mask.csv.gz")
)

svg_text <- paste(readLines(svg_file, warn = FALSE), collapse = "\n")
svg_has_text <- grepl("<text", svg_text, fixed = TRUE)
svg_has_glyph_symbols <- grepl(
  "class=.glyphgroup.|<symbol\\b",
  svg_text,
  perl = TRUE
)
svg_rectangle_count <- lengths(regmatches(
  svg_text,
  gregexpr("<rect ", svg_text, fixed = TRUE)
))
svg_embedded_image_count <- lengths(regmatches(
  svg_text,
  gregexpr("<image ", svg_text, fixed = TRUE)
))
flat_svg_text <- paste(readLines(flat_svg_file, warn = FALSE), collapse = "\n")
flat_svg_embedded_image_count <- lengths(regmatches(
  flat_svg_text,
  gregexpr("<image ", flat_svg_text, fixed = TRUE)
))
flat_svg_rectangle_count <- lengths(regmatches(
  flat_svg_text,
  gregexpr("<rect ", flat_svg_text, fixed = TRUE)
))
original_cells_preserved <- identical(
  combined_imputed_log2[!structural_missing_mask],
  combined_log2[!structural_missing_mask]
)
z_means <- rowMeans(row_z)
z_sds <- apply(row_z, 1, sd)

validation <- data.frame(
  Check = c(
    "Unique proteins",
    "Samples",
    "Left plus right proteins",
    "Structural missing cells filled",
    "Existing final-matrix cells unchanged",
    "Finite values after structural filling",
    "Maximum absolute row-Z mean",
    "Maximum row-Z SD deviation from 1 (nonconstant rows)",
    "SVG contains editable text elements",
    "SVG contains glyph symbol outlines",
    "SVG rectangle elements after compatibility optimization",
    "SVG embedded heatmap raster panels",
    "Maximum-compatibility SVG embedded images",
    "Maximum-compatibility SVG rectangle elements",
    "Maximum-compatibility PDF 1.4 exists",
    "Figure width millimetres",
    "Figure height millimetres",
    "Visible text size pt",
    "Font family",
    "PNG resolution DPI"
  ),
  Value = c(
    as.character(length(all_accessions)),
    as.character(length(sample_order)),
    as.character(length(left_ids) + length(right_ids)),
    as.character(structural_missing_n),
    ifelse(original_cells_preserved, "TRUE", "FALSE"),
    ifelse(all(is.finite(combined_imputed_log2)), "TRUE", "FALSE"),
    format(max(abs(z_means)), scientific = TRUE),
    format(max(abs(z_sds[!constant_rows] - 1)), scientific = TRUE),
    ifelse(svg_has_text, "TRUE", "FALSE"),
    ifelse(svg_has_glyph_symbols, "TRUE", "FALSE"),
    as.character(svg_rectangle_count),
    as.character(svg_embedded_image_count),
    as.character(flat_svg_embedded_image_count),
    as.character(flat_svg_rectangle_count),
    ifelse(file.exists(flat_pdf_file), "TRUE", "FALSE"),
    as.character(figure_width_mm),
    as.character(figure_height_mm),
    as.character(figure_font_pt),
    figure_font_family,
    "300"
  ),
  Expected = c(
    "6418",
    "24",
    "6418",
    as.character(structural_missing_n),
    "TRUE",
    "TRUE",
    "<1e-10",
    "<1e-10",
    "TRUE",
    "FALSE",
    "<10000",
    ">=2",
    "1",
    "<=2",
    "TRUE",
    "200",
    "120",
    "10",
    "Arial",
    "300"
  ),
  stringsAsFactors = FALSE
)
write_csv(validation, file.path(output_dir, "total_heatmap_validation.csv"))

method_lines <- c(
  "# Total abundance heatmap method",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  paste0("Proteins: ", length(all_accessions), " union accessions"),
  paste0("Samples: ", length(sample_order), " (8 Nuc, 8 Cyto, 8 Mem)"),
  "",
  "## Input and preservation",
  paste0(
    "The current hybrid final matrices were used directly: Nuc (",
    nrow(fraction_data$Nuc$data), "), Cyto (",
    nrow(fraction_data$Cyto$data), "), Mem (",
    nrow(fraction_data$Mem$data), ")."
  ),
  paste(
    "Nuc retains the existing no-normalization analysis; Cyto and Mem",
    "retain the existing median-centering analysis. Existing matrix cells",
    "were not transformed, renormalized, or re-imputed."
  ),
  paste(
    "Only structural cells created by the union of fraction-specific protein",
    "lists were filled so that one continuous 24-sample row Z-score could be",
    "drawn. Filling used the established left-shifted Gaussian rule per sample:",
    "mean - 1.8 SD, width 0.3 SD, seed 1."
  ),
  "",
  "## UniProt selection",
  paste0(
    "Official UniProt REST ID mapping was queried for Mus musculus ",
    "(taxon 10090). UniProt release: ",
    api_metadata$UniProt_release[[1]], "."
  ),
  paste(
    "A protein was assigned as exclusive only when every structured",
    "SUBCELLULAR LOCATION term mapped to exactly one broad target class:",
    "Nucleus prefix; Cytoplasm prefix or Cytosol; or a term containing",
    "membrane. Mixed, other-organelle, unannotated, non-mouse, and unmapped",
    "entries remained Other proteins."
  ),
  paste(
    "For the left panel, a strict nucleus/cytoplasm/membrane entry also had",
    "to be present in its corresponding current final Nuc/Cyto/Mem matrix."
  ),
  "",
  "## Heatmap",
  paste(
    "Rows are the 24 samples. Columns are proteins. Values are row Z-scores",
    "computed across all 24 log2 abundance values after structural filling."
  ),
  paste(
    "Left-panel proteins are ordered by UniProt category and expected-fraction",
    "specificity. Remaining proteins are complete-linkage clustered using",
    "Euclidean distance. Both panels share colorRamp2(-2, 0, 4) from dark blue",
    "through white to dark red and one displayed legend."
  ),
  paste(
    "For Edge and Illustrator compatibility, the two heatmap bodies are",
    "embedded at four-times device raster resolution in SVG/PDF, while titles,",
    "sample labels, annotation bars, and legends remain vector elements with",
    "editable Arial 10 pt text. The 300 dpi PNG is rendered directly."
  ),
  paste(
    "Additional maximum-compatibility files flatten the complete 200 x 120 mm",
    "figure into one embedded 300 dpi image. The flattened SVG has a single",
    "embedded image, and the flattened PDF uses the PDF 1.4 standard. These",
    "files prioritize universal opening over editability."
  ),
  "",
  "No differential-expression test, p-value, log2FC, or DEP call was changed."
)
writeLines(method_lines, file.path(output_dir, "METHODS_total_heatmap.md"))

figure_manifest <- data.frame(
  File = c(
    svg_file, pdf_file, png_file,
    svg_compat_file, pdf_compat_file,
    flat_svg_file, flat_pdf_file
  ),
  Format = c(
    "SVG", "PDF", "PNG",
    "SVG Edge/Illustrator compatibility copy",
    "PDF Edge/Illustrator compatibility copy",
    "SVG maximum-compatibility flattened",
    "PDF 1.4 maximum-compatibility flattened"
  ),
  Width_inches = figure_width_in,
  Height_inches = figure_height_in,
  DPI = c(NA, NA, 300, NA, NA, 300, 300),
  Bytes = file.info(c(
    svg_file, pdf_file, png_file,
    svg_compat_file, pdf_compat_file,
    flat_svg_file, flat_pdf_file
  ))$size,
  MD5 = unname(tools::md5sum(c(
    svg_file, pdf_file, png_file,
    svg_compat_file, pdf_compat_file,
    flat_svg_file, flat_pdf_file
  ))),
  stringsAsFactors = FALSE
)
write_csv(figure_manifest, file.path(output_dir, "figure_manifest.csv"))

message("Total abundance heatmap complete: ", output_dir)
message(
  "Left proteins: ", length(left_ids),
  "; right proteins: ", length(right_ids),
  "; structural cells filled: ", structural_missing_n
)
print(summary_table)
