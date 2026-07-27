#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
  library(data.table)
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
  stop(
    paste(
      "Usage: 24_analyze_nasal_candidate_expression.R",
      "<epithelial|immune> <rds_path>"
    )
  )
}
compartment <- args[[1]]
if (!compartment %in% c("epithelial", "immune")) {
  stop("Compartment must be epithelial or immune")
}
rds_path <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
if (!startsWith(tolower(rds_path), paste0(tolower(project_root), "/"))) {
  stop("RDS input must be inside the frozen project root")
}

candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")
min_cells_per_pseudobulk <- 20L
min_samples_per_group <- 3L

object <- readRDS(rds_path)
metadata <- object[[]]
required_columns <- c("Sample_name", "subtype")
missing_columns <- setdiff(required_columns, names(metadata))
if (length(missing_columns)) {
  stop(
    "Required metadata columns absent: ",
    paste(missing_columns, collapse = ", ")
  )
}
celltype_column <- intersect(
  c("Sub_cluster", "cellchat_cluster", "Majortype"),
  names(metadata)
)[1]
if (is.na(celltype_column)) {
  stop("No supported cell-type annotation column found")
}

counts <- tryCatch(
  GetAssayData(object, assay = "RNA", layer = "counts"),
  error = function(e) GetAssayData(object, assay = "RNA", slot = "counts")
)
if (!identical(colnames(counts), rownames(metadata))) {
  metadata <- metadata[colnames(counts), , drop = FALSE]
}
present_genes <- intersect(candidate_genes, rownames(counts))
if (!length(present_genes)) {
  stop("None of the frozen candidate genes is present in the RNA assay")
}

meta <- data.table(
  cell = rownames(metadata),
  sample = as.character(metadata$Sample_name),
  subtype = as.character(metadata$subtype),
  celltype = as.character(metadata[[celltype_column]])
)
meta <- meta[
  !is.na(sample) & nzchar(sample) &
    !is.na(subtype) & nzchar(subtype) &
    !is.na(celltype) & nzchar(celltype)
]

sample_group_check <- unique(meta[, .(sample, subtype)])
ambiguous_samples <- sample_group_check[, .N, by = sample][N > 1L, sample]
if (length(ambiguous_samples)) {
  stop(
    "Sample_name maps to more than one subtype: ",
    paste(ambiguous_samples, collapse = ", ")
  )
}

available_groups <- sort(unique(meta$subtype))
contrast_registry <- data.table(
  contrast = c(
    "CRSwNP_Eth_vs_Control",
    "CRSsNP_Eth_vs_Control",
    "CRSwNP_NP_vs_Control",
    "CRSwNP_Eth_vs_CRSsNP_Eth"
  ),
  test_group = c(
    "CRSwNP_Eth",
    "CRSsNP_Eth",
    "CRSwNP_NP",
    "CRSwNP_Eth"
  ),
  reference_group = c(
    "Control",
    "Control",
    "Control",
    "CRSsNP_Eth"
  ),
  same_anatomical_site = c(TRUE, TRUE, FALSE, TRUE),
  interpretation = c(
    "ethmoid_mucosa_disease_vs_control",
    "ethmoid_mucosa_disease_vs_control",
    "polyp_vs_ethmoid_control_site_confounded",
    "ethmoid_mucosa_subtype_comparison"
  )
)
contrast_registry[
  , available := test_group %in% available_groups &
    reference_group %in% available_groups
]

pb_matrices <- list()
pb_meta_rows <- list()
celltypes <- sort(unique(meta$celltype))
for (celltype_value in celltypes) {
  selected <- which(meta$celltype == celltype_value)
  selected_cells <- meta$cell[selected]
  sample_values <- meta$sample[selected]
  sample_factor <- factor(sample_values, levels = unique(sample_values))
  membership <- sparseMatrix(
    i = seq_along(sample_values),
    j = as.integer(sample_factor),
    x = 1,
    dims = c(length(sample_values), nlevels(sample_factor)),
    dimnames = list(selected_cells, levels(sample_factor))
  )
  cell_counts <- as.integer(colSums(membership))
  names(cell_counts) <- colnames(membership)
  eligible_samples <- names(cell_counts)[
    cell_counts >= min_cells_per_pseudobulk
  ]
  if (!length(eligible_samples)) {
    next
  }
  membership <- membership[, eligible_samples, drop = FALSE]
  pseudobulk <- counts[, selected_cells, drop = FALSE] %*% membership
  pseudobulk <- as(
    pseudobulk[, eligible_samples, drop = FALSE],
    "dgCMatrix"
  )
  pb_matrices[[celltype_value]] <- pseudobulk
  group_map <- sample_group_check[
    match(eligible_samples, sample_group_check$sample)
  ]
  pb_meta_rows[[celltype_value]] <- data.table(
    celltype = celltype_value,
    sample = eligible_samples,
    subtype = group_map$subtype,
    n_cells = cell_counts[eligible_samples]
  )
}
if (!length(pb_matrices)) {
  stop("No eligible sample-by-cell-type pseudobulks were generated")
}
pb_meta <- rbindlist(pb_meta_rows, use.names = TRUE)

descriptive_rows <- list()
test_rows <- list()
test_failures <- list()
for (celltype_value in names(pb_matrices)) {
  pseudobulk <- pb_matrices[[celltype_value]]
  this_meta <- pb_meta[celltype == celltype_value]
  stopifnot(identical(colnames(pseudobulk), this_meta$sample))

  dge_all <- DGEList(counts = pseudobulk)
  dge_all <- calcNormFactors(dge_all)
  log_cpm <- cpm(dge_all, log = TRUE, prior.count = 0.5)
  for (gene in present_genes) {
    descriptive_rows[[length(descriptive_rows) + 1L]] <- data.table(
      compartment = compartment,
      celltype = celltype_value,
      sample = this_meta$sample,
      subtype = this_meta$subtype,
      n_cells = this_meta$n_cells,
      gene = gene,
      raw_count = as.numeric(pseudobulk[gene, ]),
      log2_cpm = as.numeric(log_cpm[gene, ])
    )
  }

  for (registry_index in seq_len(nrow(contrast_registry[available == TRUE]))) {
    registry_row <- contrast_registry[available == TRUE][registry_index]
    selected_columns <- which(
      this_meta$subtype %in%
        c(registry_row$reference_group, registry_row$test_group)
    )
    pair_meta <- this_meta[selected_columns]
    group_counts <- table(pair_meta$subtype)
    if (
      !all(
        c(registry_row$reference_group, registry_row$test_group) %in%
          names(group_counts)
      ) ||
        any(
          group_counts[
            c(registry_row$reference_group, registry_row$test_group)
          ] < min_samples_per_group
        )
    ) {
      next
    }

    pair_counts <- pseudobulk[, selected_columns, drop = FALSE]
    group <- factor(
      pair_meta$subtype,
      levels = c(registry_row$reference_group, registry_row$test_group)
    )
    result <- tryCatch(
      {
        dge <- DGEList(counts = pair_counts, group = group)
        dge <- calcNormFactors(dge)
        keep <- filterByExpr(dge, group = group)
        if (sum(keep) < 200L) {
          stop("Fewer than 200 expressed genes remain after filtering")
        }
        dge <- dge[keep, , keep.lib.sizes = FALSE]
        dge <- estimateDisp(dge, design = model.matrix(~group), robust = TRUE)
        test <- exactTest(
          dge,
          pair = c(registry_row$reference_group, registry_row$test_group)
        )
        table <- topTags(test, n = Inf, sort.by = "none")$table
        table$gene <- rownames(table)
        as.data.table(table)[gene %in% present_genes]
      },
      error = function(e) {
        test_failures[[length(test_failures) + 1L]] <<- data.table(
          compartment = compartment,
          celltype = celltype_value,
          contrast = registry_row$contrast,
          error = conditionMessage(e)
        )
        NULL
      }
    )
    if (is.null(result) || !nrow(result)) {
      next
    }
    tested_genes <- result$gene
    missing_test_genes <- setdiff(present_genes, tested_genes)
    test_rows[[length(test_rows) + 1L]] <- data.table(
      compartment = compartment,
      celltype = celltype_value,
      contrast = registry_row$contrast,
      test_group = registry_row$test_group,
      reference_group = registry_row$reference_group,
      same_anatomical_site = registry_row$same_anatomical_site,
      interpretation = registry_row$interpretation,
      n_test_samples = as.integer(group_counts[registry_row$test_group]),
      n_reference_samples = as.integer(
        group_counts[registry_row$reference_group]
      ),
      gene = result$gene,
      log2_fold_change = result$logFC,
      average_log2_cpm = result$logCPM,
      p_value = result$PValue,
      candidate_passed_expression_filter = TRUE,
      evidence_status = "Verified_numeric_donor_level_pseudobulk",
      causal_status = "NOT_ESTABLISHED"
    )
    if (length(missing_test_genes)) {
      test_rows[[length(test_rows) + 1L]] <- data.table(
        compartment = compartment,
        celltype = celltype_value,
        contrast = registry_row$contrast,
        test_group = registry_row$test_group,
        reference_group = registry_row$reference_group,
        same_anatomical_site = registry_row$same_anatomical_site,
        interpretation = registry_row$interpretation,
        n_test_samples = as.integer(group_counts[registry_row$test_group]),
        n_reference_samples = as.integer(
          group_counts[registry_row$reference_group]
        ),
        gene = missing_test_genes,
        log2_fold_change = NA_real_,
        average_log2_cpm = NA_real_,
        p_value = NA_real_,
        candidate_passed_expression_filter = FALSE,
        evidence_status = "Not_testable_low_expression",
        causal_status = "NOT_ESTABLISHED"
      )
    }
  }
}

descriptive <- rbindlist(descriptive_rows, use.names = TRUE)
descriptive[
  , detected := raw_count > 0
]
group_summary <- descriptive[
  ,
  .(
    n_samples = uniqueN(sample),
    total_cells = sum(n_cells),
    mean_log2_cpm = mean(log2_cpm),
    median_log2_cpm = median(log2_cpm),
    sd_log2_cpm = if (.N > 1L) sd(log2_cpm) else NA_real_,
    proportion_samples_detected = mean(detected)
  ),
  by = .(compartment, celltype, subtype, gene)
]
tests <- if (length(test_rows)) {
  rbindlist(test_rows, use.names = TRUE, fill = TRUE)
} else {
  data.table()
}
if (nrow(tests)) {
  tests[
    , q_value_bh_all_candidate_tests := p.adjust(p_value, method = "BH")
  ]
  tests[
    , q_value_bh_within_contrast := p.adjust(p_value, method = "BH"),
    by = .(compartment, contrast)
  ]
  tests[
    , direction := fifelse(
      is.na(log2_fold_change),
      NA_character_,
      fifelse(log2_fold_change > 0, "up_in_test_group", "down_in_test_group")
    )
  ]
}
failures <- if (length(test_failures)) {
  rbindlist(test_failures, use.names = TRUE)
} else {
  data.table(
    compartment = character(),
    celltype = character(),
    contrast = character(),
    error = character()
  )
}

results_dir <- file.path(project_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
descriptive_path <- file.path(
  results_dir,
  paste0("nasal_", compartment, "_candidate_pseudobulk.tsv")
)
summary_path <- file.path(
  results_dir,
  paste0("nasal_", compartment, "_candidate_localization.tsv")
)
tests_path <- file.path(
  results_dir,
  paste0("nasal_", compartment, "_candidate_pseudobulk_tests.tsv")
)
failures_path <- file.path(
  results_dir,
  paste0("nasal_", compartment, "_pseudobulk_failures.tsv")
)
fwrite(descriptive, descriptive_path, sep = "\t", na = "NA")
fwrite(group_summary, summary_path, sep = "\t", na = "NA")
fwrite(tests, tests_path, sep = "\t", na = "NA")
fwrite(failures, failures_path, sep = "\t", na = "NA")

summary <- list(
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  compartment = compartment,
  input_relpath = substring(rds_path, nchar(project_root) + 2L),
  sample_column = "Sample_name",
  subtype_column = "subtype",
  celltype_column = celltype_column,
  n_cells_input = ncol(object),
  n_samples_input = uniqueN(meta$sample),
  n_celltypes_input = uniqueN(meta$celltype),
  min_cells_per_pseudobulk = min_cells_per_pseudobulk,
  min_samples_per_group = min_samples_per_group,
  candidate_genes_frozen = candidate_genes,
  candidate_genes_present = present_genes,
  available_subtypes = available_groups,
  contrast_registry = contrast_registry,
  n_eligible_pseudobulks = nrow(pb_meta),
  n_candidate_test_rows = nrow(tests),
  n_global_fdr_lt_0_05 = if (nrow(tests)) {
    sum(tests$q_value_bh_all_candidate_tests < 0.05, na.rm = TRUE)
  } else {
    0L
  },
  n_same_site_global_fdr_lt_0_05 = if (nrow(tests)) {
    sum(
      tests$same_anatomical_site &
        tests$q_value_bh_all_candidate_tests < 0.05,
      na.rm = TRUE
    )
  } else {
    0L
  },
  inference_unit = paste(
    "Sample-by-cell-type pseudobulk; cells are not treated as",
    "independent biological replicates."
  ),
  multiplicity = paste(
    "BH across all tested frozen-gene x cell-type x contrast rows,",
    "plus within-contrast BH for descriptive sensitivity."
  ),
  anatomy_warning = paste(
    "CRSwNP_NP versus Control is site-confounded (polyp versus ethmoid",
    "control); same-site ethmoid comparisons are primary."
  ),
  claim_boundary = paste(
    "Expression localization or disease association is orthogonal",
    "support, not proof of causal gene or gut-to-nose mechanism."
  ),
  output_files = list(
    pseudobulk = substring(
      descriptive_path,
      nchar(project_root) + 2L
    ),
    localization = substring(
      summary_path,
      nchar(project_root) + 2L
    ),
    tests = substring(tests_path, nchar(project_root) + 2L),
    failures = substring(failures_path, nchar(project_root) + 2L)
  )
)
json_path <- file.path(
  results_dir,
  paste0("nasal_", compartment, "_candidate_expression_summary.json")
)
write_json(summary, json_path, pretty = TRUE, auto_unbox = TRUE, na = "null")

cat("WROTE", descriptive_path, "\n")
cat("WROTE", summary_path, "\n")
cat("WROTE", tests_path, "\n")
cat("WROTE", failures_path, "\n")
cat("WROTE", json_path, "\n")
