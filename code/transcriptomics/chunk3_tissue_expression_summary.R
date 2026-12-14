#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(matrixStats)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(name, default = NULL) {
  key <- paste0("--", name)
  hit <- which(args == key)
  if (!length(hit)) {
    return(default)
  }
  if (hit[length(hit)] == length(args)) {
    stop("Missing value for ", key)
  }
  args[hit[length(hit)] + 1]
}

project_root <- normalizePath(get_arg("project-root", "."), mustWork = TRUE)
tissue_class <- get_arg("tissue-class", "Liver")
tissue_name <- get_arg("tissue-name", "")
count_matrix_rel <- get_arg(
  "count-matrix",
  "cGTEx/CountData/Count.8742samples_27607genes.txt"
)
qc_rel <- get_arg(
  "qc-table",
  "qc/sample_alignment_qc.tsv"
)
bridge_rel <- get_arg(
  "bridge-primary",
  "bridge/gene_bridge_primary.tsv"
)
output_dir_arg <- get_arg("output-dir", "")

slugify <- function(x) {
  x <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  x <- gsub("^_+|_+$", "", x)
  ifelse(nzchar(x), x, "tissue")
}

output_prefix <- get_arg("output-prefix", "")
if (!nzchar(output_prefix)) {
  output_prefix <- slugify(ifelse(nzchar(tissue_name), tissue_name, tissue_class))
}

detection_cpm <- as.numeric(get_arg("detection-cpm", "0.1"))
high_cpm <- as.numeric(get_arg("high-cpm", "2"))
high_prevalence <- as.numeric(get_arg("high-prevalence", "0.75"))
absent_prevalence <- as.numeric(get_arg("absent-prevalence", "0.2"))
min_samples <- as.integer(get_arg("min-samples", "6"))

count_matrix <- file.path(project_root, count_matrix_rel)
qc_path <- file.path(project_root, qc_rel)
bridge_path <- file.path(project_root, bridge_rel)

if (!nzchar(output_dir_arg)) {
  stamp <- format(Sys.time(), "%Y%m%d_%H%M")
  output_dir <- file.path(
    project_root,
    "results",
    paste0("chunk3_expression_summary_", stamp, "_", output_prefix)
  )
} else if (grepl("^/", output_dir_arg)) {
  output_dir <- output_dir_arg
} else {
  output_dir <- file.path(project_root, output_dir_arg)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sha256_file <- function(path) {
  strsplit(system2("sha256sum", shQuote(path), stdout = TRUE)[1], " ")[[1]][1]
}

json_escape <- function(x) {
  x <- gsub("\\\\", "\\\\\\\\", as.character(x))
  gsub('"', '\\"', x)
}

json_value <- function(x) {
  if (is.numeric(x) || is.integer(x)) {
    return(as.character(x))
  }
  if (is.logical(x)) {
    return(tolower(as.character(x)))
  }
  paste0('"', json_escape(x), '"')
}

write_simple_json <- function(path, items) {
  lines <- c("{")
  keys <- names(items)
  for (i in seq_along(items)) {
    comma <- if (i < length(items)) "," else ""
    lines <- c(lines, paste0("  \"", json_escape(keys[i]), "\": ", json_value(items[[i]]), comma))
  }
  lines <- c(lines, "}")
  writeLines(lines, path)
}

read_selected_counts <- function(path, selected_samples) {
  con <- file(path, "r")
  on.exit(close(con))
  header_line <- readLines(con, n = 1)
  if (!length(header_line)) {
    stop("Count matrix is empty: ", path)
  }
  genes <- strsplit(header_line, "\t", fixed = TRUE)[[1]]
  sample_index <- setNames(seq_along(selected_samples), selected_samples)
  counts <- matrix(
    0,
    nrow = length(genes),
    ncol = length(selected_samples),
    dimnames = list(genes, selected_samples)
  )
  found <- rep(FALSE, length(selected_samples))
  names(found) <- selected_samples

  repeat {
    lines <- readLines(con, n = 128)
    if (!length(lines)) {
      break
    }
    for (line in lines) {
      first_tab <- regexpr("\t", line, fixed = TRUE)
      if (first_tab < 2) {
        next
      }
      sample_id <- substr(line, 1, first_tab - 1)
      if (!sample_id %in% names(sample_index)) {
        next
      }
      idx <- as.integer(sample_index[sample_id])
      values <- strsplit(substr(line, first_tab + 1, nchar(line)), "\t", fixed = TRUE)[[1]]
      if (length(values) != length(genes)) {
        stop(
          "Count length mismatch for sample ", sample_id,
          ": expected ", length(genes), ", got ", length(values)
        )
      }
      counts[, idx] <- as.numeric(values)
      found[idx] <- TRUE
    }
  }
  missing_samples <- names(found)[!found]
  if (length(missing_samples)) {
    stop("Selected samples missing from count matrix: ", paste(missing_samples, collapse = ","))
  }
  counts
}

classify_expression <- function(median_cpm, prevalence) {
  out <- rep("uncertain", length(median_cpm))
  out[median_cpm < detection_cpm & prevalence < absent_prevalence] <- "absent"
  out[median_cpm >= high_cpm & prevalence >= high_prevalence] <- "high_confidence"
  out
}

split_semicolon <- function(value) {
  if (is.na(value) || !nzchar(value)) {
    return(character())
  }
  parts <- unique(trimws(strsplit(value, ";", fixed = TRUE)[[1]]))
  parts[nzchar(parts)]
}

join_semicolon_values <- function(values) {
  parts <- unique(unlist(lapply(as.character(values), split_semicolon)))
  parts <- sort(parts[nzchar(parts)])
  paste(parts, collapse = ";")
}

qc <- fread(qc_path, sep = "\t", data.table = FALSE, showProgress = FALSE)
bridge <- fread(bridge_path, sep = "\t", data.table = FALSE, showProgress = FALSE)

required_qc_cols <- c("Sample", "Tissue_class", "Tissue_name", "pass_default_qc")
missing_qc_cols <- setdiff(required_qc_cols, names(qc))
if (length(missing_qc_cols)) {
  stop("QC table missing required columns: ", paste(missing_qc_cols, collapse = ","))
}
if (!"ensbtag" %in% names(bridge)) {
  stop("Bridge primary table missing ensbtag column")
}

pass_default <- qc$pass_default_qc
if (!is.logical(pass_default)) {
  pass_default <- tolower(as.character(pass_default)) == "true"
}
selected <- qc[pass_default & qc$Tissue_class == tissue_class, , drop = FALSE]
if (nzchar(tissue_name)) {
  selected <- selected[selected$Tissue_name == tissue_name, , drop = FALSE]
}
selected <- selected[order(selected$Sample), , drop = FALSE]
selected_samples <- selected$Sample
if (length(selected_samples) < min_samples) {
  stop(
    "Only ", length(selected_samples), " default-QC samples for tissue ",
    tissue_class, "; minimum is ", min_samples
  )
}

counts <- read_selected_counts(count_matrix, selected_samples)
dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")
cpm_matrix <- cpm(dge, log = FALSE, normalized.lib.sizes = TRUE)
logcpm_matrix <- cpm(dge, log = TRUE, prior.count = 1, normalized.lib.sizes = TRUE)

detected <- cpm_matrix > detection_cpm
gene_summary <- data.frame(
  ensbtag = rownames(counts),
  tissue_class = tissue_class,
  tissue_name_filter = ifelse(nzchar(tissue_name), tissue_name, "ALL"),
  output_prefix = output_prefix,
  n_samples = ncol(counts),
  raw_count_sum = rowSums(counts),
  median_raw_count = rowMedians(counts),
  median_cpm = rowMedians(cpm_matrix),
  mean_cpm = rowMeans(cpm_matrix),
  median_logcpm = rowMedians(logcpm_matrix),
  mean_logcpm = rowMeans(logcpm_matrix),
  detected_samples_cpm_gt_floor = rowSums(detected),
  detection_prevalence_cpm_gt_floor = rowMeans(detected),
  stringsAsFactors = FALSE
)
gene_summary$expression_class <- classify_expression(
  gene_summary$median_cpm,
  gene_summary$detection_prevalence_cpm_gt_floor
)

gene_bridge <- merge(gene_summary, bridge, by = "ensbtag", all.x = TRUE, sort = FALSE)
gene_bridge$mapping_status[is.na(gene_bridge$mapping_status)] <- "unresolved"
gene_bridge$all_icow_gene_ids[is.na(gene_bridge$all_icow_gene_ids)] <- ""

icow_rows <- list()
row_i <- 0L
for (i in seq_len(nrow(gene_bridge))) {
  status <- gene_bridge$mapping_status[i]
  if (status %in% c("unresolved", "ambiguous_multi_gene")) {
    next
  }
  ids <- split_semicolon(gene_bridge$all_icow_gene_ids[i])
  if (!length(ids)) {
    id <- gene_bridge$primary_icow_gene_id[i]
    if (!is.na(id) && nzchar(id)) {
      ids <- id
    }
  }
  if (!length(ids)) {
    next
  }
  for (icow_gene_id in ids) {
    row_i <- row_i + 1L
    icow_rows[[row_i]] <- data.frame(
      icow_gene_id = icow_gene_id,
      ensbtag = gene_bridge$ensbtag[i],
      tissue_class = gene_bridge$tissue_class[i],
      n_samples = gene_bridge$n_samples[i],
      mapping_status = status,
      entrez_gene_ids = gene_bridge$entrez_gene_ids[i],
      match_methods = gene_bridge$match_methods[i],
      median_cpm = gene_bridge$median_cpm[i],
      mean_cpm = gene_bridge$mean_cpm[i],
      median_logcpm = gene_bridge$median_logcpm[i],
      mean_logcpm = gene_bridge$mean_logcpm[i],
      detection_prevalence_cpm_gt_floor = gene_bridge$detection_prevalence_cpm_gt_floor[i],
      detected_samples_cpm_gt_floor = gene_bridge$detected_samples_cpm_gt_floor[i],
      expression_class = gene_bridge$expression_class[i],
      stringsAsFactors = FALSE
    )
  }
}
icow_expression <- if (length(icow_rows)) {
  rbindlist(icow_rows, use.names = TRUE, fill = TRUE)
} else {
  data.table()
}

icow_expression_collapsed <- if (nrow(icow_expression)) {
  icow_expression[, .(
    ensbtag_sources = join_semicolon_values(ensbtag),
    n_ensbtag_sources = uniqueN(ensbtag),
    tissue_class = tissue_class[1],
    n_samples = n_samples[1],
    mapping_statuses = join_semicolon_values(mapping_status),
    entrez_gene_ids = join_semicolon_values(entrez_gene_ids),
    match_methods = join_semicolon_values(match_methods),
    median_cpm = max(median_cpm, na.rm = TRUE),
    mean_cpm = max(mean_cpm, na.rm = TRUE),
    median_logcpm = max(median_logcpm, na.rm = TRUE),
    mean_logcpm = max(mean_logcpm, na.rm = TRUE),
    detection_prevalence_cpm_gt_floor = max(detection_prevalence_cpm_gt_floor, na.rm = TRUE),
    detected_samples_cpm_gt_floor = max(detected_samples_cpm_gt_floor, na.rm = TRUE),
    source_resolution = ifelse(
      uniqueN(ensbtag) > 1,
      "max_across_multiple_ensbtag_sources",
      "single_ensbtag_source"
    )
  ), by = icow_gene_id]
} else {
  data.table()
}
if (nrow(icow_expression_collapsed)) {
  icow_expression_collapsed$expression_class <- classify_expression(
    icow_expression_collapsed$median_cpm,
    icow_expression_collapsed$detection_prevalence_cpm_gt_floor
  )
}

normalization <- data.frame(
  Sample = colnames(counts),
  library_size = as.numeric(dge$samples$lib.size),
  tmm_norm_factor = as.numeric(dge$samples$norm.factors),
  normalized_library_size = as.numeric(dge$samples$lib.size * dge$samples$norm.factors),
  stringsAsFactors = FALSE
)

sample_cols <- intersect(
  c(
    "Sample", "Bioproject", "Subspecies", "breed class", "Tissue_name",
    "Tissue_class", "Tissue_categories", "Clean data", "Clean reads",
    "Mapping rate", "LibraryLayout", "Sex", "Age", "count_library_size",
    "detected_genes"
  ),
  names(selected)
)
fwrite(selected[, sample_cols, drop = FALSE], file.path(output_dir, paste0(output_prefix, "_default_qc_samples.tsv")), sep = "\t")
fwrite(normalization, file.path(output_dir, paste0(output_prefix, "_tmm_normalization_factors.tsv")), sep = "\t")
fwrite(gene_summary, file.path(output_dir, paste0(output_prefix, "_gene_expression_summary.tsv")), sep = "\t")
fwrite(gene_bridge, file.path(output_dir, paste0(output_prefix, "_gene_expression_with_bridge.tsv")), sep = "\t")
fwrite(icow_expression, file.path(output_dir, paste0(output_prefix, "_icow_gene_expression.tsv")), sep = "\t")
fwrite(
  icow_expression_collapsed,
  file.path(output_dir, paste0(output_prefix, "_icow_gene_expression_collapsed.tsv")),
  sep = "\t"
)
fwrite(
  gene_bridge[gene_bridge$mapping_status == "unresolved", , drop = FALSE],
  file.path(output_dir, paste0(output_prefix, "_unmapped_gene_expression.tsv")),
  sep = "\t"
)
fwrite(
  gene_bridge[gene_bridge$mapping_status == "ambiguous_multi_gene", , drop = FALSE],
  file.path(output_dir, paste0(output_prefix, "_ambiguous_gene_expression.tsv")),
  sep = "\t"
)

class_counts <- table(gene_summary$expression_class)
icow_class_counts <- if (nrow(icow_expression)) {
  table(icow_expression$expression_class)
} else {
  integer()
}
icow_collapsed_class_counts <- if (nrow(icow_expression_collapsed)) {
  table(icow_expression_collapsed$expression_class)
} else {
  integer()
}
summary_items <- list(
  created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  host = Sys.info()[["nodename"]],
  project_root = project_root,
  tissue_class = tissue_class,
  tissue_name_filter = ifelse(nzchar(tissue_name), tissue_name, "ALL"),
  output_prefix = output_prefix,
  count_matrix = count_matrix_rel,
  count_matrix_sha256 = sha256_file(count_matrix),
  qc_table = qc_rel,
  qc_table_sha256 = sha256_file(qc_path),
  bridge_primary = bridge_rel,
  bridge_primary_sha256 = sha256_file(bridge_path),
  normalization = "edgeR calcNormFactors method=TMM; CPM/logCPM normalized.lib.sizes=TRUE",
  detection_cpm = detection_cpm,
  high_cpm = high_cpm,
  high_prevalence = high_prevalence,
  absent_prevalence = absent_prevalence,
  n_default_qc_samples = ncol(counts),
  n_genes = nrow(gene_summary),
  n_icow_expression_evidence_rows = nrow(icow_expression),
  n_icow_expression_collapsed_rows = nrow(icow_expression_collapsed),
  n_unique_icow_genes = ifelse(nrow(icow_expression), length(unique(icow_expression$icow_gene_id)), 0),
  n_icow_genes_with_multiple_ensbtag_sources = ifelse(
    nrow(icow_expression_collapsed),
    sum(icow_expression_collapsed$n_ensbtag_sources > 1),
    0
  ),
  gene_high_confidence = as.integer(class_counts["high_confidence"]),
  gene_uncertain = as.integer(class_counts["uncertain"]),
  gene_absent = as.integer(class_counts["absent"]),
  icow_high_confidence = as.integer(icow_class_counts["high_confidence"]),
  icow_uncertain = as.integer(icow_class_counts["uncertain"]),
  icow_absent = as.integer(icow_class_counts["absent"]),
  icow_collapsed_high_confidence = as.integer(icow_collapsed_class_counts["high_confidence"]),
  icow_collapsed_uncertain = as.integer(icow_collapsed_class_counts["uncertain"]),
  icow_collapsed_absent = as.integer(icow_collapsed_class_counts["absent"])
)
for (key in names(summary_items)) {
  if (is.na(summary_items[[key]])) {
    summary_items[[key]] <- 0
  }
}
write_simple_json(file.path(output_dir, "expression_summary.json"), summary_items)

readme <- c(
  paste0("# Chunk 3 ", tissue_class, " Expression Summary"),
  "",
  paste0("Created: ", summary_items$created_at, " on ", summary_items$host),
  "",
  "## Purpose",
  "",
  "This run summarizes tissue-level gene expression from the cGTEx raw count matrix after Chunk 1 sample QC and Chunk 2 gene mapping. It does not evaluate GPRs or define reaction cores.",
  "",
  "## Defaults",
  "",
  paste0("- Tissue: ", tissue_class, ifelse(nzchar(tissue_name), paste0(" / ", tissue_name), ""), "."),
  "- Samples: Chunk 1 default-QC samples only.",
  "- Normalization: edgeR TMM, then CPM/logCPM with normalized library sizes.",
  paste0("- Detection floor: CPM > ", detection_cpm, "."),
  paste0("- High-confidence gene evidence: median CPM >= ", high_cpm, " and prevalence >= ", high_prevalence, "."),
  paste0("- Absent gene evidence: median CPM < ", detection_cpm, " and prevalence < ", absent_prevalence, "."),
  "- Other genes are retained as uncertain.",
  "- iCow expression values are propagated through the non-ambiguous Chunk 2 mapping; ambiguous and unresolved genes are kept in side tables.",
  "",
  "## Outputs",
  "",
  paste0("- `", output_prefix, "_default_qc_samples.tsv`"),
  paste0("- `", output_prefix, "_tmm_normalization_factors.tsv`"),
  paste0("- `", output_prefix, "_gene_expression_summary.tsv`"),
  paste0("- `", output_prefix, "_gene_expression_with_bridge.tsv`"),
  paste0("- `", output_prefix, "_icow_gene_expression.tsv` (uncollapsed evidence rows)"),
  paste0("- `", output_prefix, "_icow_gene_expression_collapsed.tsv` (one row per iCow gene; max across multiple ENSBTAG sources)"),
  paste0("- `", output_prefix, "_unmapped_gene_expression.tsv`"),
  paste0("- `", output_prefix, "_ambiguous_gene_expression.tsv`"),
  "- `expression_summary.json`",
  "",
  "## Main Counts",
  "",
  paste0("- Default-QC ", tissue_class, " samples: ", summary_items$n_default_qc_samples),
  paste0("- cGTEx genes summarized: ", summary_items$n_genes),
  paste0("- iCow expression evidence rows: ", summary_items$n_icow_expression_evidence_rows),
  paste0("- collapsed iCow expression rows: ", summary_items$n_icow_expression_collapsed_rows),
  paste0("- unique iCow genes with expression evidence: ", summary_items$n_unique_icow_genes),
  paste0("- iCow genes with multiple ENSBTAG sources: ", summary_items$n_icow_genes_with_multiple_ensbtag_sources)
)
writeLines(readme, file.path(output_dir, "README.md"))

cat(output_dir, "\n")
