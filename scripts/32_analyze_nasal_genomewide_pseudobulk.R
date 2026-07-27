#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(jsonlite)
  library(Matrix)
  library(Seurat)
  library(SeuratObject)
})

project_root <- normalizePath(
  "F:/DATA/TCGA_SC_ST_PROJECT/IBD_CRS_QDP",
  winslash = "/",
  mustWork = TRUE
)
expected_root <- normalizePath(
  "F:/DATA/TCGA_SC_ST_PROJECT/IBD_CRS_QDP",
  winslash = "/",
  mustWork = TRUE
)
if (
  project_root != expected_root ||
    startsWith(tolower(project_root), "d:/")
) {
  stop("Refusing to read or write outside the frozen F-drive project root")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop(
    paste(
      "Usage: 32_analyze_nasal_genomewide_pseudobulk.R",
      "<epithelial|immune> <rds_path>"
    )
  )
}
compartment <- args[[1L]]
if (!compartment %in% c("epithelial", "immune")) {
  stop("Compartment must be epithelial or immune")
}
rds_path <- normalizePath(args[[2L]], winslash = "/", mustWork = TRUE)
if (!startsWith(tolower(rds_path), paste0(tolower(project_root), "/"))) {
  stop("RDS input must be inside the frozen project root")
}

min_cells_per_pseudobulk <- 20L
min_samples_per_group <- 3L
candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")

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
  evidence_role = c(
    "primary_same_site_disease",
    "primary_same_site_disease",
    "secondary_site_confounded",
    "primary_same_site_subtype"
  ),
  interpretation = c(
    "ethmoid_mucosa_disease_vs_control",
    "ethmoid_mucosa_disease_vs_control",
    "polyp_vs_ethmoid_control_site_confounded",
    "ethmoid_mucosa_subtype_comparison"
  )
)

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
)[1L]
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
contrast_registry[
  ,
  available := test_group %in% available_groups &
    reference_group %in% available_groups
]

test_rows <- list()
eligible_rows <- list()
failure_rows <- list()
candidate_reproduction_rows <- list()

celltypes <- sort(unique(meta$celltype))
for (celltype_value in celltypes) {
  selected_meta <- meta[celltype == celltype_value]
  selected_cells <- selected_meta$cell
  sample_factor <- factor(
    selected_meta$sample,
    levels = unique(selected_meta$sample)
  )
  membership <- sparseMatrix(
    i = seq_len(nrow(selected_meta)),
    j = as.integer(sample_factor),
    x = 1,
    dims = c(nrow(selected_meta), nlevels(sample_factor)),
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
  group_map <- sample_group_check[
    match(eligible_samples, sample_group_check$sample)
  ]
  pb_meta <- data.table(
    sample = eligible_samples,
    subtype = group_map$subtype,
    n_cells = cell_counts[eligible_samples]
  )
  eligible_rows[[length(eligible_rows) + 1L]] <- data.table(
    compartment = compartment,
    celltype = celltype_value,
    sample = pb_meta$sample,
    subtype = pb_meta$subtype,
    n_cells = pb_meta$n_cells
  )

  for (
    registry_index in
      seq_len(nrow(contrast_registry[available == TRUE]))
  ) {
    registry_row <- contrast_registry[available == TRUE][registry_index]
    selected_columns <- which(
      pb_meta$subtype %in%
        c(registry_row$reference_group, registry_row$test_group)
    )
    pair_meta <- pb_meta[selected_columns]
    group_counts <- table(pair_meta$subtype)
    required_groups <- c(
      registry_row$reference_group,
      registry_row$test_group
    )
    if (
      !all(required_groups %in% names(group_counts)) ||
        any(group_counts[required_groups] < min_samples_per_group)
    ) {
      next
    }

    pair_counts <- pseudobulk[, selected_columns, drop = FALSE]
    group <- factor(
      pair_meta$subtype,
      levels = c(
        registry_row$reference_group,
        registry_row$test_group
      )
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
        design <- model.matrix(~group)
        dge <- estimateDisp(dge, design = design, robust = TRUE)
        test <- exactTest(
          dge,
          pair = c(
            registry_row$reference_group,
            registry_row$test_group
          )
        )
        table <- as.data.table(
          topTags(test, n = Inf, sort.by = "none")$table,
          keep.rownames = "gene"
        )
        list(
          table = table,
          n_expressed_genes = sum(keep)
        )
      },
      error = function(e) {
        failure_rows[[length(failure_rows) + 1L]] <<- data.table(
          compartment = compartment,
          celltype = celltype_value,
          contrast = registry_row$contrast,
          error = conditionMessage(e)
        )
        NULL
      }
    )
    if (is.null(result)) {
      next
    }

    table <- result$table
    test_rows[[length(test_rows) + 1L]] <- data.table(
      compartment = compartment,
      celltype = celltype_value,
      contrast = registry_row$contrast,
      test_group = registry_row$test_group,
      reference_group = registry_row$reference_group,
      same_anatomical_site = registry_row$same_anatomical_site,
      evidence_role = registry_row$evidence_role,
      interpretation = registry_row$interpretation,
      n_test_samples = as.integer(
        group_counts[registry_row$test_group]
      ),
      n_reference_samples = as.integer(
        group_counts[registry_row$reference_group]
      ),
      n_expressed_genes = result$n_expressed_genes,
      gene = table$gene,
      log2_fold_change = table$logFC,
      average_log2_cpm = table$logCPM,
      p_value = table$PValue,
      q_value_bh_within_celltype_contrast = table$FDR
    )
    candidate_subset <- table[gene %in% candidate_genes]
    if (nrow(candidate_subset)) {
      candidate_reproduction_rows[[
        length(candidate_reproduction_rows) + 1L
      ]] <- data.table(
        compartment = compartment,
        celltype = celltype_value,
        contrast = registry_row$contrast,
        gene = candidate_subset$gene,
        log2_fold_change_genomewide = candidate_subset$logFC,
        p_value_genomewide = candidate_subset$PValue
      )
    }
  }
  rm(pseudobulk, membership)
  invisible(gc(verbose = FALSE))
}

tests <- if (length(test_rows)) {
  rbindlist(test_rows, use.names = TRUE, fill = TRUE)
} else {
  data.table()
}
eligible <- if (length(eligible_rows)) {
  rbindlist(eligible_rows, use.names = TRUE, fill = TRUE)
} else {
  data.table()
}
failures <- if (length(failure_rows)) {
  rbindlist(failure_rows, use.names = TRUE, fill = TRUE)
} else {
  data.table(
    compartment = character(),
    celltype = character(),
    contrast = character(),
    error = character()
  )
}
candidate_reproduction <- if (length(candidate_reproduction_rows)) {
  rbindlist(
    candidate_reproduction_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

if (!nrow(tests)) {
  stop("No genome-wide pseudobulk test was completed")
}
tests[
  ,
  signed_log10_p := sign(log2_fold_change) *
    -log10(pmax(p_value, .Machine$double.xmin))
]

results_dir <- file.path(project_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
tests_path <- file.path(
  results_dir,
  paste0(
    "nasal_", compartment,
    "_genomewide_pseudobulk_de.tsv.gz"
  )
)
eligible_path <- file.path(
  results_dir,
  paste0(
    "nasal_", compartment,
    "_genomewide_pseudobulk_registry.tsv"
  )
)
failures_path <- file.path(
  results_dir,
  paste0(
    "nasal_", compartment,
    "_genomewide_pseudobulk_failures.tsv"
  )
)
candidate_reproduction_path <- file.path(
  results_dir,
  paste0(
    "nasal_", compartment,
    "_genomewide_candidate_reproduction.tsv"
  )
)
fwrite(
  tests,
  tests_path,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)
fwrite(
  eligible,
  eligible_path,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  failures,
  failures_path,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  candidate_reproduction,
  candidate_reproduction_path,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

completed_registry <- unique(
  tests[
    ,
    .(
      compartment,
      celltype,
      contrast,
      test_group,
      reference_group,
      same_anatomical_site,
      evidence_role,
      n_test_samples,
      n_reference_samples,
      n_expressed_genes
    )
  ]
)
summary_path <- file.path(
  results_dir,
  paste0(
    "nasal_", compartment,
    "_genomewide_pseudobulk_test_registry.tsv"
  )
)
fwrite(
  completed_registry,
  summary_path,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

old_candidate_path <- file.path(
  results_dir,
  paste0(
    "nasal_", compartment,
    "_candidate_pseudobulk_tests.tsv"
  )
)
reproduction_summary <- list(
  comparison_available = file.exists(old_candidate_path),
  n_compared = 0L,
  max_absolute_log2fc_difference = NA_real_,
  max_absolute_p_value_difference = NA_real_,
  all_match_tolerance_1e_10 = NA
)
if (file.exists(old_candidate_path) && nrow(candidate_reproduction)) {
  old_candidate <- fread(old_candidate_path)
  compared <- merge(
    old_candidate[
      !is.na(p_value),
      .(
        compartment,
        celltype,
        contrast,
        gene,
        log2_fold_change_candidate = log2_fold_change,
        p_value_candidate = p_value
      )
    ],
    candidate_reproduction,
    by = c("compartment", "celltype", "contrast", "gene"),
    all = FALSE
  )
  if (nrow(compared)) {
    max_logfc_difference <- max(
      abs(
        compared$log2_fold_change_candidate -
          compared$log2_fold_change_genomewide
      )
    )
    max_p_difference <- max(
      abs(
        compared$p_value_candidate -
          compared$p_value_genomewide
      )
    )
    reproduction_summary <- list(
      comparison_available = TRUE,
      n_compared = nrow(compared),
      max_absolute_log2fc_difference = max_logfc_difference,
      max_absolute_p_value_difference = max_p_difference,
      all_match_tolerance_1e_10 =
        max_logfc_difference <= 1e-10 &&
        max_p_difference <= 1e-10
    )
    if (!reproduction_summary$all_match_tolerance_1e_10) {
      stop("Genome-wide analysis failed to reproduce candidate-only tests")
    }
  }
}

qc <- list(
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  compartment = compartment,
  input_relpath = substring(
    rds_path,
    nchar(project_root) + 2L
  ),
  sample_column = "Sample_name",
  subtype_column = "subtype",
  celltype_column = celltype_column,
  n_cells_input = ncol(object),
  n_samples_input = uniqueN(meta$sample),
  n_celltypes_input = uniqueN(meta$celltype),
  min_cells_per_pseudobulk = min_cells_per_pseudobulk,
  min_samples_per_group = min_samples_per_group,
  n_eligible_sample_by_celltype_pseudobulks = nrow(eligible),
  n_completed_celltype_contrasts = nrow(completed_registry),
  n_all_gene_result_rows = nrow(tests),
  n_within_test_fdr_lt_0_05 = sum(
    tests$q_value_bh_within_celltype_contrast < 0.05,
    na.rm = TRUE
  ),
  n_failures = nrow(failures),
  candidate_only_reproduction = reproduction_summary,
  inference_unit = paste(
    "Sample-by-cell-type pseudobulk; cells are not treated as",
    "independent biological replicates."
  ),
  multiplicity = paste(
    "Gene-level BH is calculated within each cell-type-by-contrast",
    "test; cross-organ signature tests apply a separate frozen family."
  ),
  anatomy_warning = paste(
    "CRSwNP_NP versus Control is site-confounded; same-site ethmoid",
    "comparisons are primary."
  ),
  output_files = list(
    all_gene_de = substring(tests_path, nchar(project_root) + 2L),
    pseudobulk_registry = substring(
      eligible_path,
      nchar(project_root) + 2L
    ),
    test_registry = substring(
      summary_path,
      nchar(project_root) + 2L
    ),
    failures = substring(
      failures_path,
      nchar(project_root) + 2L
    ),
    candidate_reproduction = substring(
      candidate_reproduction_path,
      nchar(project_root) + 2L
    )
  )
)
write_json(
  qc,
  file.path(
    results_dir,
    paste0(
      "nasal_", compartment,
      "_genomewide_pseudobulk_qc.json"
    )
  ),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

cat(
  "Genome-wide nasal pseudobulk complete for", compartment, ":",
  nrow(completed_registry), "celltype-contrasts;",
  nrow(tests), "gene-test rows;",
  nrow(failures), "failures\n"
)
