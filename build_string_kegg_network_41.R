#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(httr)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(igraph)
  library(ggraph)
  library(ggplot2)
  library(patchwork)
  library(svglite)
})

options(stringsAsFactors = FALSE, timeout = 180)

input_file <- "S:/ZZY/20260622/Venn_TDP43_directional/highlighted_Nuc_and_Cyto_or_Mem.csv"
output_dir <- "C:/Users/admin/Desktop/STRING_KEGG_41"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

string_base <- "https://version-12-0.string-db.org/api"
string_species <- 10090
# Low-confidence STRING cutoff is used to retain a readable network among the
# submitted 41 proteins; edge alpha/width still encode the continuous score.
string_required_score <- 150
caller_identity <- "codex_proteomics_reanalysis"
kegg_base <- "https://rest.kegg.jp"

figure_width_cm <- 12.5
figure_height_cm <- 4.8
png_dpi <- 600

input <- read_csv(input_file, show_col_types = FALSE)
required_input <- c("Accession", "Gene", "Description", "Region")
missing_input <- setdiff(required_input, names(input))
if (length(missing_input)) {
  stop("Input is missing columns: ", paste(missing_input, collapse = ", "))
}
if (nrow(input) != 41L) stop("Expected 41 proteins, found ", nrow(input), ".")
if (anyDuplicated(input$Accession)) stop("Duplicated UniProt Accessions in input.")
if (any(is.na(input$Gene) | !nzchar(trimws(input$Gene)))) {
  stop("Blank gene symbols in input.")
}

input <- input |>
  mutate(
    Gene = str_to_upper(str_trim(Gene)),
    display_label = if_else(Gene == "TARDBP", "TDP-43", Gene)
  )

request_text <- function(method = c("GET", "POST"), url, body = NULL) {
  method <- match.arg(method)
  response <- if (method == "GET") {
    RETRY("GET", url, times = 4, pause_min = 1, pause_cap = 8,
          terminate_on = c(400, 401, 403, 404))
  } else {
    RETRY("POST", url, body = body, encode = "form", times = 4,
          pause_min = 1, pause_cap = 8,
          terminate_on = c(400, 401, 403, 404))
  }
  stop_for_status(response)
  content(response, as = "text", encoding = "UTF-8")
}

write_raw_text <- function(x, filename) {
  writeLines(enc2utf8(x), file.path(output_dir, filename), useBytes = TRUE)
}

cached_text <- function(filename, fetch_function) {
  path <- file.path(output_dir, filename)
  if (file.exists(path) && file.info(path)$size > 0) {
    return(paste(readLines(path, warn = FALSE, encoding = "UTF-8"),
                 collapse = "\n"))
  }
  value <- fetch_function()
  write_raw_text(value, filename)
  value
}

# STRING v12: map the submitted mouse UniProt accessions and then retrieve the
# functional association network among submitted proteins only.
string_mapping_text <- cached_text(
  "STRING_v12_mapping_raw.tsv",
  function() request_text(
    "POST",
    paste0(string_base, "/tsv/get_string_ids"),
    body = list(
      identifiers = paste(input$Accession, collapse = "\r"),
      species = string_species,
      echo_query = 1,
      limit = 1,
      caller_identity = caller_identity
    )
  )
)
string_mapping_raw <- read_tsv(I(string_mapping_text), show_col_types = FALSE)

string_mapping <- input |>
  left_join(
    string_mapping_raw |>
      transmute(
        Accession = queryItem,
        stringId,
        STRING_taxon = ncbiTaxonId,
        STRING_preferred_name = preferredName,
        STRING_annotation = annotation
      ),
    by = "Accession"
  ) |>
  mutate(
    STRING_mapping_status = if_else(is.na(stringId), "unmapped", "mapped"),
    network_node_id = if_else(is.na(stringId), paste0("UNMAPPED_", Accession), stringId)
  )
write_csv(string_mapping, file.path(output_dir, "STRING_v12_identifier_mapping.csv"))

mapped_string_ids <- unique(na.omit(string_mapping$stringId))
if (!length(mapped_string_ids)) stop("No submitted proteins mapped to STRING.")
string_network_text <- cached_text(
  paste0("STRING_v12_network_score", string_required_score, "_raw.tsv"),
  function() {
    Sys.sleep(1.2)
    request_text(
      "POST",
      paste0(string_base, "/tsv/network"),
      body = list(
        identifiers = paste(mapped_string_ids, collapse = "\r"),
        species = string_species,
        required_score = string_required_score,
        network_type = "functional",
        add_nodes = 0,
        caller_identity = caller_identity
      )
    )
  }
)
string_edges_raw <- if (nzchar(trimws(string_network_text))) {
  read_tsv(I(string_network_text), show_col_types = FALSE)
} else {
  tibble()
}

if (!nrow(string_edges_raw)) {
  string_edges <- tibble(
    from = character(), to = character(), score = numeric(),
    preferredName_A = character(), preferredName_B = character()
  )
} else {
  string_edges <- string_edges_raw |>
    transmute(
      from = stringId_A,
      to = stringId_B,
      preferredName_A,
      preferredName_B,
      score = as.numeric(score),
      nscore = as.numeric(nscore),
      fscore = as.numeric(fscore),
      pscore = as.numeric(pscore),
      ascore = as.numeric(ascore),
      escore = as.numeric(escore),
      dscore = as.numeric(dscore),
      tscore = as.numeric(tscore)
    ) |>
    mutate(pair_key = if_else(from < to, paste(from, to, sep = "__"),
                              paste(to, from, sep = "__"))) |>
    arrange(desc(score)) |>
    distinct(pair_key, .keep_all = TRUE) |>
    select(-pair_key)
}

# KEGG human-gene mapping by exact match to any official symbol/alias in the
# KEGG hsa gene list. Disease annotations are human-centric in KEGG DISEASE.
kegg_hsa_text <- cached_text(
  "KEGG_hsa_gene_list_raw.tsv",
  function() request_text("GET", paste0(kegg_base, "/list/hsa"))
)
kegg_hsa <- read_tsv(
  I(kegg_hsa_text),
  col_names = c("KEGG_hsa_gene", "gene_type", "position", "annotation"),
  show_col_types = FALSE,
  quote = ""
) |>
  mutate(
    symbol_block = str_extract(annotation, "^[^;]+"),
    primary_symbol = str_trim(str_extract(symbol_block, "^[^,]+"))
  )

kegg_aliases <- kegg_hsa |>
  select(KEGG_hsa_gene, gene_type, position, annotation, primary_symbol, symbol_block) |>
  separate_longer_delim(symbol_block, delim = ",") |>
  transmute(
    KEGG_hsa_gene,
    gene_type,
    position,
    annotation,
    primary_symbol = str_to_upper(str_trim(primary_symbol)),
    alias = str_to_upper(str_trim(symbol_block))
  ) |>
  filter(nzchar(alias))

kegg_mapping_candidates <- input |>
  select(Accession, Gene) |>
  left_join(kegg_aliases, by = c("Gene" = "alias")) |>
  mutate(primary_match = !is.na(primary_symbol) & Gene == primary_symbol) |>
  arrange(Accession, desc(primary_match), KEGG_hsa_gene)
write_csv(kegg_mapping_candidates,
          file.path(output_dir, "KEGG_human_gene_mapping_candidates.csv"))

# Prefer an exact match to the KEGG primary gene symbol whenever one exists.
# This prevents ambiguous aliases such as SF1 and STN1 from borrowing disease
# links from a different human gene that happens to share the same alias.
kegg_mapping_selected <- kegg_mapping_candidates |>
  group_by(Accession, Gene) |>
  mutate(has_primary_match = any(primary_match %in% TRUE, na.rm = TRUE)) |>
  filter(is.na(KEGG_hsa_gene) | !has_primary_match | primary_match) |>
  ungroup() |>
  select(-has_primary_match)
write_csv(kegg_mapping_selected,
          file.path(output_dir, "KEGG_human_gene_mapping_selected.csv"))

kegg_gene_mapping <- kegg_mapping_selected |>
  group_by(Accession, Gene) |>
  summarise(
    KEGG_hsa_gene_ids = paste(unique(na.omit(KEGG_hsa_gene)), collapse = ";"),
    human_primary_symbols = paste(unique(na.omit(primary_symbol)), collapse = ";"),
    KEGG_mapping_n = n_distinct(KEGG_hsa_gene, na.rm = TRUE),
    KEGG_mapping_status = case_when(
      KEGG_mapping_n == 0 ~ "unmapped",
      KEGG_mapping_n == 1 ~ "mapped_unique",
      TRUE ~ "mapped_multiple"
    ),
    .groups = "drop"
  )
write_csv(kegg_gene_mapping, file.path(output_dir, "KEGG_human_gene_mapping.csv"))

kegg_links_text <- cached_text(
  "KEGG_hsa_to_disease_links_raw.tsv",
  function() request_text("GET", paste0(kegg_base, "/link/disease/hsa"))
)
kegg_links <- read_tsv(
  I(kegg_links_text),
  col_names = c("KEGG_hsa_gene", "KEGG_disease_raw"),
  show_col_types = FALSE
) |>
  mutate(KEGG_disease_id = str_remove(KEGG_disease_raw, "^ds:")) |>
  select(-KEGG_disease_raw)

relevant_gene_disease <- kegg_mapping_selected |>
  filter(!is.na(KEGG_hsa_gene)) |>
  select(Accession, Gene, KEGG_hsa_gene) |>
  distinct() |>
  left_join(kegg_links, by = "KEGG_hsa_gene")

relevant_disease_ids <- sort(unique(na.omit(relevant_gene_disease$KEGG_disease_id)))

parse_kegg_entry <- function(block) {
  lines <- str_split(block, "\n", simplify = FALSE)[[1]]
  fields <- list()
  current <- NA_character_
  for (line in lines) {
    if (!nzchar(line)) next
    key <- str_trim(str_sub(line, 1, 12))
    value <- str_trim(str_sub(line, 13))
    if (nzchar(key)) current <- key
    if (!is.na(current) && nzchar(value)) {
      fields[[current]] <- c(fields[[current]], value)
    }
  }
  field_text <- function(name) paste(fields[[name]] %||% character(), collapse = " | ")
  entry <- str_extract(field_text("ENTRY"), "H[0-9]{5}")
  tibble(
    KEGG_disease_id = entry,
    disease_name = str_remove(field_text("NAME"), ";$"),
    disease_category = field_text("CATEGORY"),
    disease_brite = field_text("BRITE"),
    disease_pathway = field_text("DIS_PATHWAY")
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

disease_raw_path <- file.path(output_dir, "KEGG_relevant_disease_entries_raw.txt")
if (file.exists(disease_raw_path) && file.info(disease_raw_path)$size > 0) {
  disease_raw_text <- paste(
    readLines(disease_raw_path, warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
  )
  disease_blocks <- str_split(disease_raw_text, "///", simplify = FALSE)[[1]]
} else {
  disease_blocks <- character()
  if (length(relevant_disease_ids)) {
    disease_batches <- split(relevant_disease_ids,
                             ceiling(seq_along(relevant_disease_ids) / 10))
    for (batch in disease_batches) {
      batch_text <- request_text(
        "GET", paste0(kegg_base, "/get/", paste(batch, collapse = "+"))
      )
      disease_blocks <- c(
        disease_blocks,
        str_split(batch_text, "///", simplify = FALSE)[[1]]
      )
      Sys.sleep(0.45)
    }
  }
  write_raw_text(paste(disease_blocks, collapse = "\n///\n"),
                 "KEGG_relevant_disease_entries_raw.txt")
}
disease_blocks <- disease_blocks[nzchar(str_trim(disease_blocks))]

kegg_disease_info <- if (length(disease_blocks)) {
  bind_rows(lapply(disease_blocks, parse_kegg_entry))
} else {
  tibble(
    KEGG_disease_id = character(), disease_name = character(),
    disease_category = character(), disease_brite = character(),
    disease_pathway = character()
  )
}

cns_pattern <- regex(
  paste(
    c(
      "diseases? of the nervous system",
      "nervous system disease",
      "neurodegenerative disease",
      "neurologic(al)? disease",
      "motor neuron disease",
      "mental,? behavioural or neurodevelopmental"
    ),
    collapse = "|"
  ),
  ignore_case = TRUE
)
kegg_disease_info <- kegg_disease_info |>
  mutate(
    CNS_disease = str_detect(
      paste(disease_category, disease_brite, sep = " | "), cns_pattern
    ),
    CNS_classification_basis = if_else(
      CNS_disease,
      paste(disease_category, disease_brite, sep = " | "),
      NA_character_
    )
  )
write_csv(kegg_disease_info, file.path(output_dir, "KEGG_disease_entries.csv"))

kegg_disease_evidence <- relevant_gene_disease |>
  filter(!is.na(KEGG_disease_id)) |>
  left_join(kegg_disease_info, by = "KEGG_disease_id") |>
  arrange(Gene, desc(CNS_disease), KEGG_disease_id)
write_csv(kegg_disease_evidence,
          file.path(output_dir, "KEGG_gene_disease_evidence_long.csv"))

disease_summary <- kegg_disease_evidence |>
  group_by(Accession, Gene) |>
  summarise(
    KEGG_disease_n = n_distinct(KEGG_disease_id),
    KEGG_CNS_disease_n = n_distinct(KEGG_disease_id[CNS_disease %in% TRUE]),
    KEGG_disease_ids = paste(unique(KEGG_disease_id), collapse = ";"),
    KEGG_disease_names = paste(unique(disease_name), collapse = "; "),
    KEGG_disease_categories = paste(unique(disease_category), collapse = "; "),
    KEGG_CNS_disease_ids = paste(unique(KEGG_disease_id[CNS_disease %in% TRUE]),
                                 collapse = ";"),
    KEGG_CNS_disease_names = paste(unique(disease_name[CNS_disease %in% TRUE]),
                                   collapse = "; "),
    .groups = "drop"
  )

node_annotations <- string_mapping |>
  left_join(kegg_gene_mapping, by = c("Accession", "Gene")) |>
  left_join(disease_summary, by = c("Accession", "Gene")) |>
  mutate(
    KEGG_disease_n = replace_na(KEGG_disease_n, 0L),
    KEGG_CNS_disease_n = replace_na(KEGG_CNS_disease_n, 0L),
    disease_class = case_when(
      KEGG_CNS_disease_n > 0 ~ "CNS disease-associated",
      KEGG_disease_n > 0 ~ "Disease-associated",
      TRUE ~ "Unassociated with disease in KEGG"
    ),
    disease_class = factor(
      disease_class,
      levels = c(
        "CNS disease-associated",
        "Disease-associated",
        "Unassociated with disease in KEGG"
      )
    )
  )
write_csv(node_annotations, file.path(output_dir, "STRING_KEGG_node_annotations.csv"))

id_to_gene <- node_annotations |>
  select(network_node_id, Gene) |>
  distinct()
string_edges_annotated <- string_edges |>
  left_join(id_to_gene, by = c("from" = "network_node_id")) |>
  rename(Gene_A = Gene) |>
  left_join(id_to_gene, by = c("to" = "network_node_id")) |>
  rename(Gene_B = Gene)
write_csv(string_edges_annotated,
          file.path(
            output_dir,
            paste0("STRING_v12_network_edges_score", string_required_score, ".csv")
          ))

vertices <- node_annotations |>
  transmute(
    name = network_node_id,
    Accession,
    Gene,
    display_label,
    disease_class,
    KEGG_disease_n,
    KEGG_CNS_disease_n,
    STRING_mapping_status
  )
edges_for_graph <- string_edges |>
  filter(from %in% vertices$name, to %in% vertices$name) |>
  select(from, to, score)

graph <- graph_from_data_frame(edges_for_graph, directed = FALSE, vertices = vertices)
set.seed(20260720)
layout_matrix <- layout_with_fr(
  graph,
  weights = if (ecount(graph)) E(graph)$score else NULL,
  niter = 6000,
  grid = "nogrid"
)
layout_matrix[, 1] <- layout_matrix[, 1] * 1.55

node_colors <- c(
  "CNS disease-associated" = "#7B4FA1",
  "Disease-associated" = "#DCE8EF",
  "Unassociated with disease in KEGG" = "#BDBDBD"
)

network_plot <- ggraph(
  graph, layout = "manual", x = layout_matrix[, 1], y = layout_matrix[, 2]
) +
  geom_edge_link(
    aes(edge_width = score, edge_alpha = score),
    colour = "#65727F", lineend = "round", show.legend = FALSE
  ) +
  scale_edge_width(range = c(0.14, 0.76)) +
  scale_edge_alpha(range = c(0.12, 0.55)) +
  geom_node_point(
    aes(fill = disease_class), shape = 21, size = 3.55,
    stroke = 0.28, colour = "#969696", show.legend = FALSE
  ) +
  scale_fill_manual(values = node_colors, drop = FALSE) +
  geom_node_text(
    aes(label = display_label),
    repel = TRUE, family = "Arial", size = 1.68, colour = "black",
    box.padding = grid::unit(0.10, "lines"),
    point.padding = grid::unit(0.76, "lines"),
    force = 7, force_pull = 0.08,
    max.time = 10, max.iter = 200000, seed = 20260720,
    min.segment.length = 0,
    segment.colour = "#B7BDC3", segment.size = 0.12,
    max.overlaps = Inf
  ) +
  coord_equal(clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(1, 1, 1, 1, unit = "mm"))

legend_data <- tibble(
  disease_class = factor(names(node_colors), levels = names(node_colors)),
  label = c(
    "CNS disease-associated",
    "Disease-associated",
    "Unassociated with\ndisease in KEGG"
  ),
  y = c(3, 2, 1)
)
legend_plot <- ggplot(legend_data, aes(x = 0.18, y = y)) +
  geom_point(
    aes(fill = disease_class), shape = 21, size = 5.3,
    stroke = 0.28, colour = "#969696", show.legend = FALSE
  ) +
  geom_text(
    aes(x = 0.62, label = label), hjust = 0, vjust = 0.5,
    family = "Arial", size = 2.35, lineheight = 0.95
  ) +
  scale_fill_manual(values = node_colors, drop = FALSE) +
  coord_cartesian(xlim = c(-0.15, 3.35), ylim = c(0.45, 3.55), clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(1, 1, 1, 0, unit = "mm"))

combined_plot <- network_plot + legend_plot +
  plot_layout(widths = c(2.85, 1.05))

output_base <- file.path(output_dir, "STRING_KEGG_network_41proteins_12p5x4p8cm")
svg_file <- paste0(output_base, ".svg")
pdf_file <- paste0(output_base, ".pdf")
png_file <- paste0(output_base, ".png")

ggsave(
  svg_file, combined_plot, device = svglite::svglite,
  width = figure_width_cm, height = figure_height_cm, units = "cm",
  bg = "white", system_fonts = list(sans = "Arial"),
  fix_text_size = FALSE, limitsize = FALSE
)
ggsave(
  pdf_file, combined_plot, device = grDevices::cairo_pdf,
  width = figure_width_cm, height = figure_height_cm, units = "cm",
  bg = "white", family = "Arial", limitsize = FALSE
)
ggsave(
  png_file, combined_plot,
  width = figure_width_cm, height = figure_height_cm, units = "cm",
  dpi = png_dpi, bg = "white", limitsize = FALSE
)

# Remove only the unused svglite glyphgroup CSS rule; keep real text as <text>.
svg_text <- paste(readLines(svg_file, warn = FALSE, encoding = "UTF-8"),
                  collapse = "\n")
svg_has_real_glyphgroup <- grepl("<g class='glyphgroup'", svg_text, fixed = TRUE) ||
  grepl('<g class="glyphgroup"', svg_text, fixed = TRUE)
if (!svg_has_real_glyphgroup) {
  svg_text <- gsub(
    "\n[[:space:]]*\\.svglite g\\.glyphgroup path \\{\n[[:space:]]*fill: inherit;\n[[:space:]]*stroke: none;\n[[:space:]]*\\}",
    "", svg_text, perl = TRUE
  )
  writeLines(svg_text, svg_file, useBytes = TRUE)
}
svg_text <- paste(readLines(svg_file, warn = FALSE, encoding = "UTF-8"),
                  collapse = "\n")

class_counts <- node_annotations |>
  count(disease_class, name = "node_n", .drop = FALSE)
write_csv(class_counts, file.path(output_dir, "node_disease_class_counts.csv"))

kegg_disease_info_text <- cached_text(
  "KEGG_disease_database_info.txt",
  function() request_text("GET", paste0(kegg_base, "/info/disease"))
)

validation <- tibble(
  input_file = normalizePath(input_file, winslash = "/"),
  input_md5 = unname(tools::md5sum(input_file)),
  input_proteins = nrow(input),
  unique_accessions = n_distinct(input$Accession),
  STRING_version = "12.0",
  STRING_species = string_species,
  STRING_required_score = string_required_score,
  STRING_network_type = "functional",
  STRING_mapped_nodes = sum(node_annotations$STRING_mapping_status == "mapped"),
  STRING_unmapped_nodes = sum(node_annotations$STRING_mapping_status == "unmapped"),
  plotted_nodes = vcount(graph),
  plotted_edges = ecount(graph),
  isolated_nodes = sum(degree(graph) == 0),
  KEGG_human_gene_mapped = sum(node_annotations$KEGG_mapping_n > 0),
  KEGG_human_gene_unmapped = sum(node_annotations$KEGG_mapping_n == 0),
  CNS_disease_associated = sum(node_annotations$disease_class == "CNS disease-associated"),
  disease_associated = sum(node_annotations$disease_class == "Disease-associated"),
  unassociated_with_disease_in_KEGG = sum(
    node_annotations$disease_class == "Unassociated with disease in KEGG"
  ),
  TDP43_class = as.character(
    node_annotations$disease_class[node_annotations$Gene == "TARDBP"]
  ),
  TDP43_CNS_disease_names = node_annotations$KEGG_CNS_disease_names[
    node_annotations$Gene == "TARDBP"
  ],
  figure_width_cm = figure_width_cm,
  figure_height_cm = figure_height_cm,
  png_dpi = png_dpi,
  svg_has_text = grepl("<text", svg_text, fixed = TRUE),
  svg_has_real_glyphgroup = grepl(
    "<g class='glyphgroup'", svg_text, fixed = TRUE
  ) || grepl('<g class="glyphgroup"', svg_text, fixed = TRUE),
  svg_has_symbol = grepl("<symbol", svg_text, fixed = TRUE),
  classification_priority = paste0(
    "any KEGG CNS disease -> CNS; else any KEGG disease -> disease-associated; ",
    "else unassociated"
  ),
  CNS_definition = paste0(
    "KEGG DISEASE CATEGORY/BRITE contains nervous-system, neurodegenerative, ",
    "neurological, motor-neuron, or mental/behavioural/neurodevelopmental class"
  ),
  query_date = as.character(Sys.Date())
)
write_csv(validation, file.path(output_dir, "network_validation.csv"))

methods <- c(
  "# STRING/KEGG network for 41 proteins",
  "",
  paste0("- Input: ", normalizePath(input_file, winslash = "/")),
  "- STRING: version 12.0 functional network, Mus musculus (taxon 10090).",
  paste0("- STRING edge threshold: combined score >= ", string_required_score, "/1000."),
  "- No additional STRING nodes were added; all 41 submitted proteins remain as vertices, including isolates.",
  "- KEGG disease annotation: exact mapping to human KEGG genes, prioritizing the KEGG primary gene symbol over aliases, followed by direct KEGG DISEASE links.",
  "- CNS classification uses KEGG DISEASE CATEGORY and BRITE nervous-system classes.",
  "- Classification priority: CNS disease-associated, then other disease-associated, then unassociated.",
  "- Unassociated means no direct KEGG DISEASE link was found under this mapping and query date; it does not prove absence of disease biology.",
  paste0("- Figure size: ", figure_width_cm, " x ", figure_height_cm, " cm; Arial; PNG ", png_dpi, " dpi."),
  paste0("- Query date: ", Sys.Date(), ".")
)
writeLines(methods, file.path(output_dir, "METHODS_STRING_KEGG_network.md"),
           useBytes = TRUE)

stopifnot(nrow(input) == 41L)
stopifnot(vcount(graph) == 41L)
stopifnot(nrow(node_annotations) == 41L)
stopifnot(sum(class_counts$node_n) == 41L)
stopifnot(file.exists(svg_file), file.exists(pdf_file), file.exists(png_file))
stopifnot(validation$svg_has_text)
stopifnot(!validation$svg_has_real_glyphgroup, !validation$svg_has_symbol)
stopifnot(validation$TDP43_class == "CNS disease-associated")

message("STRING/KEGG network complete: ", output_dir)
print(class_counts)
print(validation |>
        select(plotted_nodes, plotted_edges, isolated_nodes,
               STRING_mapped_nodes, KEGG_human_gene_mapped,
               TDP43_class, figure_width_cm, figure_height_cm))
