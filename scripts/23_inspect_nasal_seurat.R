#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(jsonlite)
})

project_root <- normalizePath(
  "F:/DATA/TCGA_SC_ST_PROJECT/IBD_CRS_QDP",
  winslash = "/",
  mustWork = TRUE
)
if (startsWith(tolower(project_root), "d:/")) {
  stop("Refusing to write outside the frozen F-drive project root")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: 23_inspect_nasal_seurat.R <epithelial|immune> <rds_path>")
}
compartment <- args[[1]]
if (!compartment %in% c("epithelial", "immune")) {
  stop("Compartment must be epithelial or immune")
}
rds_path <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
if (!startsWith(tolower(rds_path), paste0(tolower(project_root), "/"))) {
  stop("RDS input must be inside the frozen project root")
}

object <- readRDS(rds_path)
metadata <- object[[]]
candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")
assays <- Assays(object)
gene_presence <- lapply(assays, function(assay_name) {
  features <- rownames(object[[assay_name]])
  as.list(setNames(candidate_genes %in% features, candidate_genes))
})
names(gene_presence) <- assays

relevant_pattern <- paste(
  c(
    "sample", "patient", "donor", "orig.ident", "condition", "disease",
    "status", "group", "cell", "cluster", "type", "tissue", "site",
    "library"
  ),
  collapse = "|"
)
relevant_columns <- names(metadata)[
  grepl(relevant_pattern, names(metadata), ignore.case = TRUE)
]

level_rows <- list()
for (column in relevant_columns) {
  values <- as.character(metadata[[column]])
  counts <- sort(table(values, useNA = "ifany"), decreasing = TRUE)
  if (length(counts) > 250L) {
    next
  }
  level_rows[[column]] <- data.frame(
    compartment = compartment,
    metadata_column = column,
    value = names(counts),
    n_cells = as.integer(counts),
    stringsAsFactors = FALSE
  )
}
level_frame <- if (length(level_rows)) {
  do.call(rbind, level_rows)
} else {
  data.frame(
    compartment = character(),
    metadata_column = character(),
    value = character(),
    n_cells = integer()
  )
}

results_dir <- file.path(project_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
level_path <- file.path(
  results_dir, paste0("nasal_", compartment, "_metadata_levels.tsv")
)
write.table(
  level_frame,
  file = level_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

audit <- list(
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  compartment = compartment,
  input_relpath = substring(
    rds_path,
    nchar(project_root) + 2L
  ),
  input_bytes = as.numeric(file.info(rds_path)$size),
  object_class = class(object),
  object_version = as.character(object@version),
  n_features_default_assay = nrow(object),
  n_cells = ncol(object),
  assays = assays,
  default_assay = DefaultAssay(object),
  reductions = Reductions(object),
  metadata_columns = names(metadata),
  relevant_metadata_columns = relevant_columns,
  gene_presence_by_assay = gene_presence,
  identities_n_levels = nlevels(Idents(object)),
  identities_top_counts = as.list(
    head(sort(table(Idents(object)), decreasing = TRUE), 30L)
  ),
  source_claim = paste(
    "Official Liao et al. Immunity 2025 nasal atlas Seurat object;",
    "audit only, no biological claim."
  )
)
json_path <- file.path(
  results_dir, paste0("nasal_", compartment, "_object_audit.json")
)
write_json(audit, json_path, pretty = TRUE, auto_unbox = TRUE, na = "null")
cat("WROTE", json_path, "\n")
cat("WROTE", level_path, "\n")
