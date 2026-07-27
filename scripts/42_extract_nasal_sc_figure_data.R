#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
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

source_dir <- file.path(project_root, "data", "orthogonal", "nasal_sc")
output_dir <- file.path(project_root, "results", "figure_sources")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")
display_cap_per_celltype_group <- 250L

specifications <- list(
  epithelial = list(
    path = file.path(source_dir, "Inhouse_scRNA_EpitheliumCells.rds"),
    celltype_column = "Sub_cluster",
    major_column = "Majortype"
  ),
  immune = list(
    path = file.path(source_dir, "Inhouse_scRNA_ImmuneCells.rds"),
    celltype_column = "Clusters_name",
    major_column = "Majortype"
  )
)

all_dot_rows <- list()
all_composition_rows <- list()
qc <- list(
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  display_cap_per_celltype_group = display_cap_per_celltype_group,
  candidate_genes = candidate_genes,
  compartments = list()
)

for (compartment in names(specifications)) {
  specification <- specifications[[compartment]]
  input_path <- normalizePath(
    specification$path,
    winslash = "/",
    mustWork = TRUE
  )
  if (!startsWith(tolower(input_path), paste0(tolower(project_root), "/"))) {
    stop("Single-cell input must remain inside the frozen project root")
  }

  message("Reading ", compartment, " object: ", input_path)
  object <- readRDS(input_path)
  metadata <- object[[]]
  required_columns <- c(
    "Sample_name",
    "subtype",
    specification$celltype_column,
    specification$major_column
  )
  missing_columns <- setdiff(required_columns, colnames(metadata))
  if (length(missing_columns)) {
    stop(
      "Missing metadata columns in ",
      compartment,
      ": ",
      paste(missing_columns, collapse = ", ")
    )
  }
  if (!"umap" %in% Reductions(object)) {
    stop("No UMAP reduction in ", compartment, " object")
  }

  umap <- Embeddings(object[["umap"]])
  if (!identical(rownames(umap), rownames(metadata))) {
    metadata <- metadata[rownames(umap), , drop = FALSE]
  }
  if (!identical(rownames(umap), rownames(metadata))) {
    stop("UMAP and metadata row names do not align for ", compartment)
  }

  display_frame <- data.frame(
    compartment = compartment,
    cell_id = rownames(metadata),
    UMAP_1 = as.numeric(umap[, 1]),
    UMAP_2 = as.numeric(umap[, 2]),
    sample = as.character(metadata$Sample_name),
    disease_group = as.character(metadata$subtype),
    celltype = as.character(metadata[[specification$celltype_column]]),
    major_type = as.character(metadata[[specification$major_column]]),
    stringsAsFactors = FALSE
  )
  if (anyNA(display_frame[, c("UMAP_1", "UMAP_2", "celltype")])) {
    stop("Missing UMAP coordinate or cell-type label in ", compartment)
  }

  set.seed(if (compartment == "epithelial") 2026072601L else 2026072602L)
  strata <- interaction(
    display_frame$celltype,
    display_frame$disease_group,
    drop = TRUE,
    lex.order = TRUE
  )
  keep_indices <- unlist(
    lapply(
      split(seq_len(nrow(display_frame)), strata),
      function(indices) {
        if (length(indices) <= display_cap_per_celltype_group) {
          return(indices)
        }
        sample(indices, display_cap_per_celltype_group, replace = FALSE)
      }
    ),
    use.names = FALSE
  )
  keep_indices <- sort(unique(keep_indices))
  display_subset <- display_frame[keep_indices, , drop = FALSE]
  umap_output_path <- file.path(
    output_dir,
    paste0("nasal_sc_", compartment, "_umap_display.tsv.gz")
  )
  umap_connection <- gzfile(umap_output_path, open = "wt")
  write.table(
    display_subset,
    file = umap_connection,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  close(umap_connection)

  DefaultAssay(object) <- "RNA"
  expression <- GetAssayData(
    object,
    assay = "RNA",
    layer = "data"
  )
  missing_genes <- setdiff(candidate_genes, rownames(expression))
  if (length(missing_genes)) {
    stop(
      "Candidate genes absent from RNA data in ",
      compartment,
      ": ",
      paste(missing_genes, collapse = ", ")
    )
  }
  candidate_expression <- expression[
    candidate_genes,
    rownames(metadata),
    drop = FALSE
  ]
  celltype_values <- as.character(
    metadata[[specification$celltype_column]]
  )
  for (celltype in sort(unique(celltype_values))) {
    indices <- which(celltype_values == celltype)
    values <- candidate_expression[, indices, drop = FALSE]
    mean_log1p <- Matrix::rowMeans(values)
    mean_linear <- Matrix::rowMeans(expm1(values))
    percent_expressing <- Matrix::rowMeans(values > 0) * 100
    all_dot_rows[[length(all_dot_rows) + 1L]] <- data.frame(
      compartment = compartment,
      celltype = celltype,
      gene = candidate_genes,
      n_cells = length(indices),
      mean_log1p_normalized = as.numeric(mean_log1p),
      mean_linear_normalized = as.numeric(mean_linear),
      percent_expressing = as.numeric(percent_expressing),
      stringsAsFactors = FALSE
    )
  }

  composition_counts <- as.data.frame(
    table(
      sample = as.character(metadata$Sample_name),
      disease_group = as.character(metadata$subtype),
      celltype = celltype_values
    ),
    stringsAsFactors = FALSE
  )
  composition_counts <- composition_counts[
    composition_counts$Freq > 0,
    ,
    drop = FALSE
  ]
  names(composition_counts)[names(composition_counts) == "Freq"] <- "n_cells"
  composition_totals <- aggregate(
    n_cells ~ sample + disease_group,
    data = composition_counts,
    FUN = sum
  )
  composition_counts <- merge(
    composition_counts,
    composition_totals,
    by = c("sample", "disease_group"),
    suffixes = c("", "_sample_total"),
    sort = FALSE
  )
  composition_counts$proportion <- (
    composition_counts$n_cells /
      composition_counts$n_cells_sample_total
  )
  composition_counts$compartment <- compartment
  all_composition_rows[[length(all_composition_rows) + 1L]] <-
    composition_counts[
      ,
      c(
        "compartment",
        "sample",
        "disease_group",
        "celltype",
        "n_cells",
        "n_cells_sample_total",
        "proportion"
      )
    ]

  qc$compartments[[compartment]] <- list(
    input_relpath = substring(input_path, nchar(project_root) + 2L),
    input_bytes = as.numeric(file.info(input_path)$size),
    n_cells_full = ncol(object),
    n_cells_umap_display = nrow(display_subset),
    n_celltypes = length(unique(celltype_values)),
    n_samples = length(unique(as.character(metadata$Sample_name))),
    n_disease_groups = length(unique(as.character(metadata$subtype))),
    reduction = "umap",
    display_downsampling = paste(
      "Deterministic cap of",
      display_cap_per_celltype_group,
      "cells per cell-type by disease-group stratum;",
      "all inferential analyses used full donor-level pseudobulk data."
    )
  )

  rm(
    object,
    metadata,
    umap,
    expression,
    candidate_expression,
    display_frame,
    display_subset
  )
  invisible(gc())
  message("Completed ", compartment)
}

dot_frame <- do.call(rbind, all_dot_rows)
composition_frame <- do.call(rbind, all_composition_rows)

write.table(
  dot_frame,
  file = file.path(output_dir, "nasal_sc_candidate_dotplot.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  composition_frame,
  file = file.path(output_dir, "nasal_sc_celltype_composition.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write_json(
  qc,
  path = file.path(output_dir, "nasal_sc_figure_data_qc.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

cat("WROTE figure-ready single-cell display data to", output_dir, "\n")
