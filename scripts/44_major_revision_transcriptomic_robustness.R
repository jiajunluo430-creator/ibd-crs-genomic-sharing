#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(data.table)
  library(edgeR)
  library(jsonlite)
  library(limma)
  library(Matrix)
  library(org.Hs.eg.db)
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
n_resamples <- if (length(args)) as.integer(args[[1L]]) else 1000L
if (
  length(n_resamples) != 1L ||
    is.na(n_resamples) ||
    n_resamples < 1L
) {
  stop("The optional first argument must be a positive resample count")
}

set.seed(20260726)
result_dir <- file.path(project_root, "results")
table_dir <- file.path(project_root, "tables")
nasal_bulk_dir <- file.path(
  project_root,
  "data",
  "orthogonal",
  "nasal_bulk"
)
nasal_sc_dir <- file.path(
  project_root,
  "data",
  "orthogonal",
  "nasal_sc"
)
control_dir <- file.path(
  project_root,
  "data",
  "orthogonal",
  "inflammatory_control"
)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  file.path(
    project_root,
    "data",
    "orthogonal",
    "ibdverse",
    "S-BSST2944_DGE.zip"
  ),
  file.path(
    result_dir,
    "ibdverse_consensus_signature_membership.tsv"
  ),
  file.path(
    nasal_bulk_dir,
    "GSE36830_series_matrix.txt.gz"
  ),
  file.path(nasal_bulk_dir, "GPL570.annot.gz"),
  file.path(
    nasal_bulk_dir,
    "GSE136825_genecounts_20190903.txt.gz"
  ),
  file.path(result_dir, "GSE36830_sample_metadata.tsv"),
  file.path(result_dir, "GSE136825_sample_metadata.tsv"),
  file.path(
    nasal_sc_dir,
    "Inhouse_scRNA_EpitheliumCells.rds"
  ),
  file.path(
    nasal_sc_dir,
    "Inhouse_scRNA_ImmuneCells.rds"
  ),
  file.path(
    control_dir,
    "GSE13355_series_matrix.txt.gz"
  )
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop(
    "Required inputs are missing: ",
    paste(missing_files, collapse = ", ")
  )
}

signature_q_threshold <- 0.05
signature_abs_log2fc_threshold <- 0.25
minimum_camera_genes <- 3L
candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")

read_geo_matrix <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  begin <- match("!series_matrix_table_begin", lines)
  end <- match("!series_matrix_table_end", lines)
  if (is.na(begin) || is.na(end) || end <= begin + 1L) {
    stop("Could not locate GEO matrix block in ", path)
  }
  matrix_text <- paste(
    lines[(begin + 1L):(end - 1L)],
    collapse = "\n"
  )
  table <- fread(text = matrix_text, sep = "\t", header = TRUE)
  id_column <- names(table)[1L]
  ids <- as.character(table[[id_column]])
  table[[id_column]] <- NULL
  values <- as.matrix(table)
  storage.mode(values) <- "double"
  rownames(values) <- ids
  values
}

read_geo_header_field <- function(path, field) {
  lines <- readLines(gzfile(path), warn = FALSE)
  hit <- lines[startsWith(lines, paste0(field, "\t"))]
  if (length(hit) != 1L) {
    stop("GEO header field was not unique: ", field)
  }
  values <- strsplit(hit, "\t", fixed = TRUE)[[1L]][-1L]
  sub('"$', "", sub('^"', "", values))
}

read_gpl570_map <- function() {
  annotation <- fread(
    file.path(nasal_bulk_dir, "GPL570.annot.gz"),
    skip = 27L,
    sep = "\t",
    quote = ""
  )
  if (!all(c("ID", "Gene symbol") %in% names(annotation))) {
    stop("GPL570 annotation columns were not found")
  }
  annotation[
    !is.na(`Gene symbol`) &
      nzchar(`Gene symbol`) &
      !grepl("///", `Gene symbol`, fixed = TRUE),
    .(
      probe = as.character(ID),
      gene = as.character(`Gene symbol`)
    )
  ]
}

collapse_counts_by_symbol <- function(counts, symbols) {
  keep <- !is.na(symbols) & nzchar(symbols)
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  collapsed <- rowsum(counts, group = symbols, reorder = FALSE)
  storage.mode(collapsed) <- "integer"
  collapsed
}

read_nested_gzip_tsv <- function(zip_path, member) {
  connection <- gzcon(unz(zip_path, member, open = "rb"))
  on.exit(close(connection), add = TRUE)
  lines <- readLines(connection, warn = FALSE)
  if (length(lines) < 2L) {
    stop("Nested archive member is empty: ", member)
  }
  fread(text = paste(lines, collapse = "\n"), sep = "\t")
}

classify_ibdverse_compartment <- function(cell_label) {
  epithelial_pattern <- paste0(
    "^(Enterocytes|Goblet_cells|Stem_cells|Tuft_cells|",
    "Enteroendocrine_cells|Enterochromaffin_cells)"
  )
  immune_pattern <- paste0(
    "^(B_cells|Plasma_B_cell|T_cells|ILCs$|",
    "Macrophages|Monocytes|Mast_cells|cDC1$|pDCscDC2$)"
  )
  fifelse(
    grepl(epithelial_pattern, cell_label),
    "epithelial",
    fifelse(
      grepl(immune_pattern, cell_label),
      "immune",
      NA_character_
    )
  )
}

build_relaxed_ibdverse_signatures <- function() {
  zip_path <- file.path(
    project_root,
    "data",
    "orthogonal",
    "ibdverse",
    "S-BSST2944_DGE.zip"
  )
  sources <- data.table(
    ibd_state = c("inflamed_CD", "uninflamed_CD"),
    archive_member = c(
      paste0(
        "freeze_005-cohort_Full-exclude_CD-uninflamed/",
        "differential_expression/disease_status/",
        "disease_status_merged-de_results.tsv.gz"
      ),
      paste0(
        "freeze_005-cohort_Full-exclude_CD-inflamed/",
        "differential_expression/disease_status/",
        "disease_status_merged-de_results.tsv.gz"
      )
    ),
    intended_contrast = c(
      "CD_inflamed_vs_Healthy",
      "CD_uninflamed_vs_Healthy"
    )
  )
  rows <- list()
  for (source_index in seq_len(nrow(sources))) {
    source <- sources[source_index]
    dge <- read_nested_gzip_tsv(
      zip_path,
      source$archive_member
    )
    dge[
      ,
      broad_compartment :=
        classify_ibdverse_compartment(as.character(cell_label))
    ]
    dge <- dge[
      target_variable == "disease_status" &
        reference_value == "disease_statusHealthy" &
        coef_value == "disease_statusCD" &
        !is.na(broad_compartment) &
        !is.na(gene_symbol) &
        nzchar(gene_symbol) &
        is.finite(log2fc) &
        is.finite(qvalue_bh_allcelltypes)
    ]
    significant <- dge[
      qvalue_bh_allcelltypes < signature_q_threshold &
        abs(log2fc) >= signature_abs_log2fc_threshold
    ]
    summary <- significant[
      ,
      .(
        n_up_celltypes = uniqueN(cell_label[log2fc > 0]),
        n_down_celltypes = uniqueN(cell_label[log2fc < 0]),
        median_log2fc = median(log2fc),
        min_qvalue_bh_allcelltypes =
          min(qvalue_bh_allcelltypes),
        supporting_celltypes = paste(
          sort(unique(as.character(cell_label))),
          collapse = ";"
        )
      ),
      by = .(broad_compartment, gene_symbol)
    ]
    for (direction in c("up", "down")) {
      if (direction == "up") {
        selected <- summary[
          n_up_celltypes >= 1L & n_down_celltypes == 0L
        ]
      } else {
        selected <- summary[
          n_down_celltypes >= 1L & n_up_celltypes == 0L
        ]
      }
      if (!nrow(selected)) {
        next
      }
      selected[
        ,
        `:=`(
          ibd_state = source$ibd_state,
          intended_contrast = source$intended_contrast,
          signature_direction = direction,
          expected_nasal_direction = ifelse(
            direction == "up",
            "positive",
            "negative"
          ),
          signature_name = paste(
            source$ibd_state,
            broad_compartment,
            direction,
            sep = "__"
          )
        )
      ]
      rows[[length(rows) + 1L]] <- selected
    }
  }
  result <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  setcolorder(
    result,
    c(
      "signature_name",
      "ibd_state",
      "intended_contrast",
      "broad_compartment",
      "signature_direction",
      "expected_nasal_direction",
      "gene_symbol",
      "n_up_celltypes",
      "n_down_celltypes",
      "median_log2fc",
      "min_qvalue_bh_allcelltypes",
      "supporting_celltypes"
    )
  )
  setorder(result, signature_name, gene_symbol)
  result
}

make_signature_rows <- function(
  membership,
  definition,
  prefix
) {
  result <- copy(membership)
  result[
    ,
    `:=`(
      signature_id = paste0(prefix, "__", signature_name),
      signature_definition = definition,
      source_signature_name = signature_name,
      resample_id = NA_character_,
      source_gene_count = uniqueN(gene_symbol)
    ),
    by = signature_name
  ]
  result[
    ,
    .(
      signature_id,
      signature_definition,
      source_signature_name,
      resample_id,
      ibd_state,
      intended_contrast,
      signature_compartment = broad_compartment,
      signature_direction,
      expected_nasal_direction,
      source_gene_count,
      gene_symbol
    )
  ]
}

strict_membership <- fread(
  file.path(
    result_dir,
    "ibdverse_consensus_signature_membership.tsv"
  )
)
strict_rows <- make_signature_rows(
  strict_membership,
  "strict_two_celltype_consensus",
  "strict"
)

relaxed_membership <- build_relaxed_ibdverse_signatures()
fwrite(
  relaxed_membership,
  file.path(
    result_dir,
    "ibdverse_relaxed_signature_membership.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
relaxed_summary <- relaxed_membership[
  ,
  .(
    n_genes = uniqueN(gene_symbol),
    median_abs_ibd_log2fc = median(abs(median_log2fc)),
    n_frozen_locus_genes =
      uniqueN(gene_symbol[gene_symbol %in% candidate_genes]),
    frozen_locus_genes = paste(
      sort(
        unique(
          gene_symbol[gene_symbol %in% candidate_genes]
        )
      ),
      collapse = ";"
    )
  ),
  by = .(
    signature_name,
    ibd_state,
    intended_contrast,
    broad_compartment,
    signature_direction,
    expected_nasal_direction
  )
]
fwrite(
  relaxed_summary,
  file.path(
    result_dir,
    "ibdverse_relaxed_signature_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
relaxed_rows <- make_signature_rows(
  relaxed_membership,
  "relaxed_one_celltype_sensitivity",
  "relaxed"
)

# Non-gut active inflammation control: paired lesional (PP) versus
# nonlesional (PN) psoriasis skin from GSE13355.
gpl570_map <- read_gpl570_map()
psoriasis_path <- file.path(
  control_dir,
  "GSE13355_series_matrix.txt.gz"
)
psoriasis_probe <- read_geo_matrix(psoriasis_path)
psoriasis_accessions <- read_geo_header_field(
  psoriasis_path,
  "!Sample_geo_accession"
)
psoriasis_titles <- read_geo_header_field(
  psoriasis_path,
  "!Sample_title"
)
if (
  length(psoriasis_accessions) != ncol(psoriasis_probe) ||
    length(psoriasis_titles) != ncol(psoriasis_probe)
) {
  stop("GSE13355 sample header and matrix dimensions differ")
}
psoriasis_meta <- data.table(
  sample = psoriasis_accessions,
  title = psoriasis_titles
)
psoriasis_meta[
  ,
  group := sub(
    "^.*_(NN|PN|PP)_sample$",
    "\\1",
    title
  )
]
psoriasis_meta[
  ,
  subject := sub(
    "^Individual_([^_]+)_(NN|PN|PP)_sample$",
    "\\1",
    title
  )
]
if (!setequal(colnames(psoriasis_probe), psoriasis_meta$sample)) {
  stop("GSE13355 accession mapping is incomplete")
}
psoriasis_meta <- psoriasis_meta[
  match(colnames(psoriasis_probe), sample)
]
probe_symbols <- gpl570_map$gene[
  match(rownames(psoriasis_probe), gpl570_map$probe)
]
mapped <- !is.na(probe_symbols) & nzchar(probe_symbols)
psoriasis_gene <- avereps(
  psoriasis_probe[mapped, , drop = FALSE],
  ID = probe_symbols[mapped]
)
if (
  quantile(psoriasis_gene, 0.99, na.rm = TRUE) > 100
) {
  psoriasis_gene <- log2(psoriasis_gene + 1)
}
paired_columns <- which(psoriasis_meta$group %in% c("PN", "PP"))
paired_meta <- psoriasis_meta[paired_columns]
paired_table <- table(paired_meta$subject, paired_meta$group)
complete_subjects <- rownames(paired_table)[
  paired_table[, "PN"] == 1L & paired_table[, "PP"] == 1L
]
paired_columns <- paired_columns[
  psoriasis_meta$subject[paired_columns] %in% complete_subjects
]
paired_meta <- psoriasis_meta[paired_columns]
paired_group <- factor(paired_meta$group, levels = c("PN", "PP"))
paired_subject <- factor(paired_meta$subject)
psoriasis_design <- model.matrix(~paired_subject + paired_group)
psoriasis_fit <- lmFit(
  psoriasis_gene[, paired_columns, drop = FALSE],
  psoriasis_design
)
psoriasis_fit <- eBayes(
  psoriasis_fit,
  trend = TRUE,
  robust = TRUE
)
psoriasis_de <- as.data.table(
  topTable(
    psoriasis_fit,
    coef = "paired_groupPP",
    number = Inf,
    sort.by = "none"
  ),
  keep.rownames = "gene_symbol"
)
setnames(
  psoriasis_de,
  c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
  c(
    "log2_fold_change",
    "mean_expression",
    "moderated_t",
    "p_value",
    "q_value_bh",
    "log_odds_de"
  ),
  skip_absent = TRUE
)
psoriasis_de[
  ,
  direction := fifelse(
    log2_fold_change > 0,
    "up",
    fifelse(log2_fold_change < 0, "down", "zero")
  )
]
psoriasis_de[, abs_log2_fold_change := abs(log2_fold_change)]
setorder(psoriasis_de, p_value, -abs_log2_fold_change)
fwrite(
  psoriasis_de,
  file.path(
    result_dir,
    "psoriasis_GSE13355_PP_vs_PN_paired_de.tsv.gz"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

strict_sizes <- strict_rows[
  ibd_state == "inflamed_CD" &
    signature_compartment == "epithelial",
  .(target_size = unique(source_gene_count)),
  by = signature_direction
]
if (!all(c("up", "down") %in% strict_sizes$signature_direction)) {
  stop("Strict active epithelial signature sizes are unavailable")
}
psoriasis_selected_rows <- list()
for (direction_value in c("up", "down")) {
  target_size <- strict_sizes[
    signature_direction == direction_value,
    target_size
  ]
  eligible <- psoriasis_de[
    direction == direction_value &
      q_value_bh < 0.05 &
      abs(log2_fold_change) >= 0.25
  ]
  setorder(
    eligible,
    q_value_bh,
    p_value,
    -abs_log2_fold_change
  )
  if (nrow(eligible) < target_size) {
    stop(
      "GSE13355 has fewer than ",
      target_size,
      " FDR/effect-filtered genes in direction ",
      direction_value
    )
  }
  selected <- eligible[seq_len(target_size)]
  selected[
    ,
    `:=`(
      signature_id = paste0(
        "psoriasis_matched__",
        direction_value
      ),
      signature_definition =
        "non_gut_psoriasis_size_matched_control",
      source_signature_name =
        "GSE13355_PP_vs_PN_paired",
      resample_id = NA_character_,
      ibd_state = "psoriasis_active",
      intended_contrast = "Psoriasis_PP_vs_PN_paired",
      signature_compartment = "generic_inflammation",
      signature_direction = direction_value,
      expected_nasal_direction = ifelse(
        direction_value == "up",
        "positive",
        "negative"
      ),
      source_gene_count = target_size
    )
  ]
  psoriasis_selected_rows[[
    length(psoriasis_selected_rows) + 1L
  ]] <- selected
}
psoriasis_selected <- rbindlist(
  psoriasis_selected_rows,
  use.names = TRUE,
  fill = TRUE
)
fwrite(
  psoriasis_selected[
    ,
    .(
      signature_id,
      signature_direction,
      gene_symbol,
      log2_fold_change,
      moderated_t,
      p_value,
      q_value_bh,
      source_gene_count
    )
  ],
  file.path(
    result_dir,
    "non_gut_psoriasis_signature_membership.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
psoriasis_rows <- psoriasis_selected[
  ,
  .(
    signature_id,
    signature_definition,
    source_signature_name,
    resample_id,
    ibd_state,
    intended_contrast,
    signature_compartment,
    signature_direction,
    expected_nasal_direction,
    source_gene_count,
    gene_symbol
  )
]

# Draw active-CD signatures down to the corresponding strict uninflamed
# signature sizes. Sampling is fixed and shared across all nasal datasets.
active_strict <- strict_rows[ibd_state == "inflamed_CD"]
uninflamed_sizes <- strict_rows[
  ibd_state == "uninflamed_CD",
  .(target_size = unique(source_gene_count)),
  by = .(signature_compartment, signature_direction)
]
resampled_rows <- list()
for (
  signature_value in
    unique(active_strict$source_signature_name)
) {
  source <- active_strict[
    source_signature_name == signature_value
  ]
  compartment_value <- unique(source$signature_compartment)
  direction_value <- unique(source$signature_direction)
  target_size <- uninflamed_sizes[
    signature_compartment == compartment_value &
      signature_direction == direction_value,
    target_size
  ]
  if (
    length(target_size) != 1L ||
      target_size > uniqueN(source$gene_symbol)
  ) {
    stop(
      "Invalid size-matching target for ",
      signature_value
    )
  }
  source_genes <- sort(unique(source$gene_symbol))
  for (resample_index in seq_len(n_resamples)) {
    resample_label <- sprintf("r%04d", resample_index)
    selected_genes <- sample(
      source_genes,
      size = target_size,
      replace = FALSE
    )
    resampled_rows[[length(resampled_rows) + 1L]] <-
      data.table(
        signature_id = paste(
          "matched",
          compartment_value,
          direction_value,
          resample_label,
          sep = "__"
        ),
        signature_definition =
          "size_matched_active_resample",
        source_signature_name = signature_value,
        resample_id = resample_label,
        ibd_state = "inflamed_CD_size_matched",
        intended_contrast = "CD_inflamed_vs_Healthy",
        signature_compartment = compartment_value,
        signature_direction = direction_value,
        expected_nasal_direction = ifelse(
          direction_value == "up",
          "positive",
          "negative"
        ),
        source_gene_count = target_size,
        gene_symbol = selected_genes
      )
  }
}
resampled_signature_rows <- rbindlist(
  resampled_rows,
  use.names = TRUE,
  fill = TRUE
)

main_signature_rows <- rbindlist(
  list(strict_rows, relaxed_rows, psoriasis_rows),
  use.names = TRUE,
  fill = TRUE
)
all_signature_rows <- rbindlist(
  list(main_signature_rows, resampled_signature_rows),
  use.names = TRUE,
  fill = TRUE
)
signature_metadata <- unique(
  all_signature_rows[
    ,
    .(
      signature_id,
      signature_definition,
      source_signature_name,
      resample_id,
      ibd_state,
      intended_contrast,
      signature_compartment,
      signature_direction,
      expected_nasal_direction,
      source_gene_count
    )
  ]
)

gene_set_result_rows <- list()
gene_set_failure_rows <- list()

run_gene_set_tests <- function(
  y,
  design,
  contrast_coefficient,
  signature_rows,
  modality,
  data_compartment,
  dataset,
  contrast,
  celltype,
  test_group,
  reference_group,
  n_test_samples,
  n_reference_samples
) {
  gene_sets <- split(
    signature_rows$gene_symbol,
    signature_rows$signature_id
  )
  gene_sets <- lapply(gene_sets, unique)
  identifiers <- if (inherits(y, "EList")) {
    rownames(y$E)
  } else {
    rownames(y)
  }
  indices <- ids2indices(
    gene_sets,
    identifiers = identifiers,
    remove.empty = TRUE
  )
  indices <- indices[
    lengths(indices) >= minimum_camera_genes
  ]
  if (!length(indices)) {
    return(invisible(NULL))
  }

  append_context <- function(result, method) {
    if (is.null(result) || !nrow(result)) {
      return(invisible(NULL))
    }
    result <- as.data.table(
      result,
      keep.rownames = "signature_id"
    )
    if (method == "camera_competitive") {
      setnames(
        result,
        c(
          "NGenes",
          "Correlation",
          "Direction",
          "PValue",
          "FDR"
        ),
        c(
          "n_genes_tested",
          "estimated_intergene_correlation",
          "gene_set_direction",
          "p_value",
          "within_call_fdr"
        ),
        skip_absent = TRUE
      )
    } else {
      setnames(
        result,
        c("NGenes", "Direction", "PValue", "FDR"),
        c(
          "n_genes_tested",
          "gene_set_direction",
          "p_value",
          "within_call_fdr"
        ),
        skip_absent = TRUE
      )
      result[, estimated_intergene_correlation := NA_real_]
    }
    result[
      ,
      `:=`(
        gene_set_method = method,
        modality = modality,
        data_compartment = data_compartment,
        dataset = dataset,
        celltype = celltype,
        contrast = contrast,
        test_group = test_group,
        reference_group = reference_group,
        same_anatomical_site = TRUE,
        n_test_samples = n_test_samples,
        n_reference_samples = n_reference_samples
      )
    ]
    gene_set_result_rows[[
      length(gene_set_result_rows) + 1L
    ]] <<- result
    invisible(NULL)
  }

  main_ids <- unique(
    signature_rows[
      signature_definition !=
        "size_matched_active_resample",
      signature_id
    ]
  )
  camera_indices <- indices[
    names(indices) %in% main_ids
  ]
  if (length(camera_indices)) {
    camera_result <- tryCatch(
      camera(
        y,
        index = camera_indices,
        design = design,
        contrast = contrast_coefficient,
        inter.gene.cor = NA,
        allow.neg.cor = TRUE,
        sort = FALSE
      ),
      error = function(e) {
        gene_set_failure_rows[[
          length(gene_set_failure_rows) + 1L
        ]] <<- data.table(
          gene_set_method = "camera_competitive",
          modality = modality,
          data_compartment = data_compartment,
          dataset = dataset,
          celltype = celltype,
          contrast = contrast,
          error = conditionMessage(e)
        )
        NULL
      }
    )
    append_context(camera_result, "camera_competitive")
  }

  fry_result <- tryCatch(
    fry(
      y,
      index = indices,
      design = design,
      contrast = contrast_coefficient,
      sort = "none"
    ),
    error = function(e) {
      gene_set_failure_rows[[
        length(gene_set_failure_rows) + 1L
      ]] <<- data.table(
        gene_set_method = "fry_self_contained_rotation",
        modality = modality,
        data_compartment = data_compartment,
        dataset = dataset,
        celltype = celltype,
        contrast = contrast,
        error = conditionMessage(e)
      )
      NULL
    }
  )
  append_context(fry_result, "fry_self_contained_rotation")
  invisible(NULL)
}

run_camera_expression_contrast <- function(
  expression,
  group,
  reference_group,
  test_group,
  signature_rows,
  modality,
  data_compartment,
  dataset,
  contrast,
  celltype
) {
  selected <- which(group %in% c(reference_group, test_group))
  selected_group <- factor(
    group[selected],
    levels = c(reference_group, test_group)
  )
  counts <- table(selected_group)
  if (
    !all(c(reference_group, test_group) %in% names(counts)) ||
      any(counts[c(reference_group, test_group)] < 3L)
  ) {
    return(invisible(NULL))
  }
  design <- model.matrix(~selected_group)
  run_gene_set_tests(
    expression[, selected, drop = FALSE],
    design,
    ncol(design),
    signature_rows,
    modality,
    data_compartment,
    dataset,
    contrast,
    celltype,
    test_group,
    reference_group,
    as.integer(counts[test_group]),
    as.integer(counts[reference_group])
  )
}

run_camera_count_contrast <- function(
  counts,
  group,
  reference_group,
  test_group,
  signature_rows,
  modality,
  data_compartment,
  dataset,
  contrast,
  celltype
) {
  selected <- which(group %in% c(reference_group, test_group))
  selected_group <- factor(
    group[selected],
    levels = c(reference_group, test_group)
  )
  group_counts <- table(selected_group)
  if (
    !all(
      c(reference_group, test_group) %in%
        names(group_counts)
    ) ||
      any(
        group_counts[c(reference_group, test_group)] < 3L
      )
  ) {
    return(invisible(NULL))
  }
  dge <- DGEList(
    counts = counts[, selected, drop = FALSE],
    group = selected_group
  )
  keep <- filterByExpr(dge, group = selected_group)
  if (sum(keep) < 200L) {
    return(invisible(NULL))
  }
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~selected_group)
  voom_object <- voom(dge, design = design, plot = FALSE)
  run_gene_set_tests(
    voom_object,
    design,
    ncol(design),
    signature_rows,
    modality,
    data_compartment,
    dataset,
    contrast,
    celltype,
    test_group,
    reference_group,
    as.integer(group_counts[test_group]),
    as.integer(group_counts[reference_group])
  )
}

# Nasal bulk, same-site contrasts only.
gse36830 <- read_geo_matrix(
  file.path(
    nasal_bulk_dir,
    "GSE36830_series_matrix.txt.gz"
  )
)
if (any(!is.finite(gse36830)) || any(gse36830 <= 0)) {
  stop("GSE36830 contains non-positive or non-finite values")
}
gse36830 <- log2(gse36830)
probe_map <- gpl570_map$gene[
  match(rownames(gse36830), gpl570_map$probe)
]
mapped <- !is.na(probe_map) & nzchar(probe_map)
gse36830_gene <- avereps(
  gse36830[mapped, , drop = FALSE],
  ID = probe_map[mapped]
)
meta36830 <- fread(
  file.path(result_dir, "GSE36830_sample_metadata.tsv")
)
meta36830[, sample := as.character(`!Sample_geo_accession`)]
meta36830[, title := as.character(`!Sample_title`)]
meta36830[grepl("^Control UT-", title), group := "Control_UT"]
meta36830[grepl("^CRSsNP UT-", title), group := "CRSsNP_UT"]
meta36830[grepl("^CRSwNP UT-", title), group := "CRSwNP_UT"]
meta36830[grepl("^CRSwNP polyp-", title), group := "CRSwNP_polyp"]
if (
  any(is.na(meta36830$group)) ||
    !setequal(colnames(gse36830_gene), meta36830$sample)
) {
  stop("GSE36830 sample mapping is incomplete")
}
meta36830 <- meta36830[
  match(colnames(gse36830_gene), sample)
]
bulk_contrasts_36830 <- data.table(
  contrast = c(
    "CRSsNP_UT_vs_Control_UT",
    "CRSwNP_UT_vs_Control_UT",
    "CRSwNP_UT_vs_CRSsNP_UT"
  ),
  reference_group = c(
    "Control_UT",
    "Control_UT",
    "CRSsNP_UT"
  ),
  test_group = c(
    "CRSsNP_UT",
    "CRSwNP_UT",
    "CRSwNP_UT"
  )
)
for (contrast_index in seq_len(nrow(bulk_contrasts_36830))) {
  contrast_row <- bulk_contrasts_36830[contrast_index]
  run_camera_expression_contrast(
    gse36830_gene,
    meta36830$group,
    contrast_row$reference_group,
    contrast_row$test_group,
    all_signature_rows,
    "nasal_bulk",
    "bulk_tissue",
    "GSE36830",
    contrast_row$contrast,
    "bulk_tissue"
  )
}
rm(gse36830, gse36830_gene)
invisible(gc(verbose = FALSE))

raw136825 <- fread(
  file.path(
    nasal_bulk_dir,
    "GSE136825_genecounts_20190903.txt.gz"
  )
)
annotation_columns <- c(
  "Geneid",
  "Chr",
  "Start",
  "End",
  "Strand",
  "Length"
)
count_columns <- setdiff(names(raw136825), annotation_columns)
ensembl_ids <- sub("\\..*$", "", as.character(raw136825$Geneid))
symbols136825 <- mapIds(
  org.Hs.eg.db,
  keys = unique(ensembl_ids),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
row_symbols136825 <- unname(symbols136825[ensembl_ids])
counts136825 <- as.matrix(raw136825[, ..count_columns])
rownames(counts136825) <- ensembl_ids
counts136825 <- collapse_counts_by_symbol(
  counts136825,
  row_symbols136825
)
meta136825 <- fread(
  file.path(result_dir, "GSE136825_sample_metadata.tsv")
)
meta136825[, sample_id := as.character(`!Sample_description`)]
meta136825[, sample := paste0(sample_id, ".bam")]
meta136825[, source := as.character(`!Sample_source_name_ch1`)]
source_map136825 <- c(
  "Nasal Polyp Tissue" = "CRSwNP_NP",
  "Nasal Polyp Inferior Turbinate" = "CRSwNP_IT",
  "Control Inferior Turbinate" = "Control_IT"
)
meta136825[, group := unname(source_map136825[source])]
if (
  any(is.na(meta136825$group)) ||
    !setequal(colnames(counts136825), meta136825$sample)
) {
  stop("GSE136825 sample mapping is incomplete")
}
meta136825 <- meta136825[
  match(colnames(counts136825), sample)
]
run_camera_count_contrast(
  counts136825,
  meta136825$group,
  "Control_IT",
  "CRSwNP_IT",
  all_signature_rows,
  "nasal_bulk",
  "bulk_tissue",
  "GSE136825",
  "CRSwNP_IT_vs_Control_IT",
  "bulk_tissue"
)
rm(raw136825, counts136825)
invisible(gc(verbose = FALSE))

sc_contrast_registry <- data.table(
  contrast = c(
    "CRSwNP_Eth_vs_Control",
    "CRSsNP_Eth_vs_Control",
    "CRSwNP_Eth_vs_CRSsNP_Eth"
  ),
  test_group = c(
    "CRSwNP_Eth",
    "CRSsNP_Eth",
    "CRSwNP_Eth"
  ),
  reference_group = c(
    "Control",
    "Control",
    "CRSsNP_Eth"
  )
)

run_sc_compartment <- function(compartment, rds_path) {
  object <- readRDS(rds_path)
  metadata <- object[[]]
  celltype_column <- intersect(
    c("Sub_cluster", "cellchat_cluster", "Majortype"),
    names(metadata)
  )[1L]
  if (is.na(celltype_column)) {
    stop("No supported cell-type column in ", rds_path)
  }
  counts <- tryCatch(
    GetAssayData(object, assay = "RNA", layer = "counts"),
    error = function(e) {
      GetAssayData(object, assay = "RNA", slot = "counts")
    }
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
  sample_group <- unique(meta[, .(sample, subtype)])
  if (any(sample_group[, .N, by = sample]$N > 1L)) {
    stop("A single-cell sample maps to multiple subtypes")
  }
  compartment_signatures <- all_signature_rows[
    signature_compartment %in%
      c(compartment, "generic_inflammation")
  ]
  for (celltype_value in sort(unique(meta$celltype))) {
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
      dims = c(
        nrow(selected_meta),
        nlevels(sample_factor)
      ),
      dimnames = list(
        selected_cells,
        levels(sample_factor)
      )
    )
    cell_counts <- as.integer(colSums(membership))
    names(cell_counts) <- colnames(membership)
    eligible_samples <- names(cell_counts)[
      cell_counts >= 20L
    ]
    if (!length(eligible_samples)) {
      next
    }
    membership <- membership[
      ,
      eligible_samples,
      drop = FALSE
    ]
    pseudobulk <- counts[
      ,
      selected_cells,
      drop = FALSE
    ] %*% membership
    pseudobulk <- as(
      pseudobulk[, eligible_samples, drop = FALSE],
      "dgCMatrix"
    )
    group_map <- sample_group[
      match(eligible_samples, sample_group$sample)
    ]
    pb_group <- group_map$subtype
    for (
      contrast_index in
        seq_len(nrow(sc_contrast_registry))
    ) {
      contrast_row <- sc_contrast_registry[contrast_index]
      run_camera_count_contrast(
        pseudobulk,
        pb_group,
        contrast_row$reference_group,
        contrast_row$test_group,
        compartment_signatures,
        "nasal_single_cell_pseudobulk",
        compartment,
        "Liao_nasal_atlas",
        contrast_row$contrast,
        celltype_value
      )
    }
    rm(pseudobulk, membership)
    invisible(gc(verbose = FALSE))
  }
  rm(object, counts)
  invisible(gc(verbose = FALSE))
}

run_sc_compartment(
  "epithelial",
  file.path(
    nasal_sc_dir,
    "Inhouse_scRNA_EpitheliumCells.rds"
  )
)
run_sc_compartment(
  "immune",
  file.path(
    nasal_sc_dir,
    "Inhouse_scRNA_ImmuneCells.rds"
  )
)

gene_set_results <- rbindlist(
  gene_set_result_rows,
  use.names = TRUE,
  fill = TRUE
)
if (!nrow(gene_set_results)) {
  stop("No correlation-aware gene-set result was generated")
}
gene_set_results <- merge(
  gene_set_results,
  signature_metadata,
  by = "signature_id",
  all.x = TRUE,
  sort = FALSE
)
if (any(is.na(gene_set_results$signature_definition))) {
  stop("Gene-set results failed signature-metadata mapping")
}
gene_set_results[
  ,
  direction_concordant :=
    (
      signature_direction == "up" &
        gene_set_direction == "Up"
    ) |
    (
      signature_direction == "down" &
        gene_set_direction == "Down"
    )
]
gene_set_results[
  ,
  analysis_family := fifelse(
    signature_definition ==
      "size_matched_active_resample",
    paste(
      gene_set_method,
      modality,
      signature_definition,
      resample_id,
      sep = "__"
    ),
    paste(
      gene_set_method,
      modality,
      signature_definition,
      ibd_state,
      sep = "__"
    )
  )
]
gene_set_results[
  ,
  q_value_bh_analysis_family :=
    p.adjust(p_value, method = "BH"),
  by = analysis_family
]
gene_set_results[
  ,
  family_fdr_concordant :=
    direction_concordant &
      q_value_bh_analysis_family < 0.05
]
gene_set_results[
  ,
  test_unit := paste(
    gene_set_method,
    modality,
    data_compartment,
    dataset,
    celltype,
    contrast,
    signature_compartment,
    signature_direction,
    sep = "|"
  )
]
setorder(
  gene_set_results,
  gene_set_method,
  signature_definition,
  ibd_state,
  modality,
  dataset,
  celltype,
  contrast,
  signature_id
)

fwrite(
  gene_set_results,
  file.path(
    result_dir,
    "revision_correlation_aware_gene_set_results.tsv.gz"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)
main_gene_set <- gene_set_results[
  signature_definition != "size_matched_active_resample"
]
fwrite(
  main_gene_set,
  file.path(
    table_dir,
    "Table_S13_correlation_aware_transcriptomic_robustness.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

gene_set_family_summary <- main_gene_set[
  ,
  .(
    n_tests = .N,
    n_direction_concordant =
      sum(direction_concordant, na.rm = TRUE),
    n_family_fdr_concordant =
      sum(family_fdr_concordant, na.rm = TRUE),
    median_n_genes_tested =
      median(n_genes_tested, na.rm = TRUE),
    median_intergene_correlation = if (
      all(is.na(estimated_intergene_correlation))
    ) {
      NA_real_
    } else {
      median(
        estimated_intergene_correlation,
        na.rm = TRUE
      )
    },
    min_p_value = min(p_value, na.rm = TRUE),
    min_family_q = min(
      q_value_bh_analysis_family,
      na.rm = TRUE
    )
  ),
  by = .(
    gene_set_method,
    signature_definition,
    ibd_state,
    modality,
    data_compartment,
    signature_compartment
  )
]
fwrite(
  gene_set_family_summary,
  file.path(
    result_dir,
    "revision_gene_set_family_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

summarize_strict_method <- function(method_value) {
  method_results <- gene_set_results[
    gene_set_method == method_value &
      signature_definition ==
        "strict_two_celltype_consensus"
  ]
  counts <- method_results[
    ,
    .(
      n_tests = .N,
      n_pass = sum(family_fdr_concordant, na.rm = TRUE),
      pass_fraction = mean(
        family_fdr_concordant,
        na.rm = TRUE
      )
    ),
    by = .(ibd_state, modality)
  ]
  overall <- method_results[
    ,
    .(
      n_tests = .N,
      n_pass = sum(family_fdr_concordant, na.rm = TRUE),
      pass_fraction = mean(
        family_fdr_concordant,
        na.rm = TRUE
      )
    ),
    by = ibd_state
  ]
  active <- overall[ibd_state == "inflamed_CD"]
  uninflamed <- overall[ibd_state == "uninflamed_CD"]
  exact_test <- fisher.test(
    matrix(
      c(
        active$n_pass,
        active$n_tests - active$n_pass,
        uninflamed$n_pass,
        uninflamed$n_tests - uninflamed$n_pass
      ),
      nrow = 2L,
      byrow = TRUE
    )
  )
  list(
    results = method_results,
    counts = counts,
    overall = overall,
    active = active,
    uninflamed = uninflamed,
    fisher = exact_test
  )
}

fry_strict <- summarize_strict_method(
  "fry_self_contained_rotation"
)
camera_strict <- summarize_strict_method(
  "camera_competitive"
)
strict_gene_set <- fry_strict$results
strict_counts <- fry_strict$counts
strict_overall <- fry_strict$overall
strict_active <- fry_strict$active
strict_uninflamed <- fry_strict$uninflamed
strict_fisher <- fry_strict$fisher

existing_fgsea_path <- file.path(
  result_dir,
  "cross_organ_transcriptomic_enrichment.tsv"
)
comparison_rows <- list(
  data.table(
    method = "fry_self_contained_rotation",
    comparison = "active_CD_vs_uninflamed_CD",
    active_pass = strict_active$n_pass,
    active_total = strict_active$n_tests,
    comparator_pass = strict_uninflamed$n_pass,
    comparator_total = strict_uninflamed$n_tests,
    odds_ratio = unname(strict_fisher$estimate),
    p_value = strict_fisher$p.value,
    inference = paste(
      "Primary recurrence estimand using sample-level rotations;",
      "tests remain correlated, so the paired size-matched",
      "resampling analysis is the activity-specificity check."
    )
  ),
  data.table(
    method = "camera_competitive_intergene_correlation_estimated",
    comparison = "active_CD_vs_uninflamed_CD",
    active_pass = camera_strict$active$n_pass,
    active_total = camera_strict$active$n_tests,
    comparator_pass = camera_strict$uninflamed$n_pass,
    comparator_total = camera_strict$uninflamed$n_tests,
    odds_ratio = unname(camera_strict$fisher$estimate),
    p_value = camera_strict$fisher$p.value,
    inference = paste(
      "Competitive sensitivity analysis asking whether each",
      "signature is more shifted than the transcriptome-wide",
      "background; it is not counted as an independent replication."
    )
  )
)
if (file.exists(existing_fgsea_path)) {
  existing_fgsea <- fread(existing_fgsea_path)
  existing_fgsea <- existing_fgsea[
    same_anatomical_site == TRUE &
      ibd_state %in% c("inflamed_CD", "uninflamed_CD")
  ]
  fgsea_counts <- existing_fgsea[
    ,
    .(
      n_tests = .N,
      n_pass = sum(
        family_fdr_concordant,
        na.rm = TRUE
      )
    ),
    by = ibd_state
  ]
  fgsea_active <- fgsea_counts[ibd_state == "inflamed_CD"]
  fgsea_uninflamed <- fgsea_counts[
    ibd_state == "uninflamed_CD"
  ]
  fgsea_fisher <- fisher.test(
    matrix(
      c(
        fgsea_active$n_pass,
        fgsea_active$n_tests - fgsea_active$n_pass,
        fgsea_uninflamed$n_pass,
        fgsea_uninflamed$n_tests -
          fgsea_uninflamed$n_pass
      ),
      nrow = 2L,
      byrow = TRUE
    )
  )
  comparison_rows[[length(comparison_rows) + 1L]] <-
    data.table(
      method = "legacy_fgsea_gene_permutation",
      comparison = "active_CD_vs_uninflamed_CD",
      active_pass = fgsea_active$n_pass,
      active_total = fgsea_active$n_tests,
      comparator_pass = fgsea_uninflamed$n_pass,
      comparator_total = fgsea_uninflamed$n_tests,
      odds_ratio = unname(fgsea_fisher$estimate),
      p_value = fgsea_fisher$p.value,
      inference = paste(
        "Historical screen retained for audit only;",
        "gene permutation does not model intergene correlation",
        "and small uninflamed immune sets were excluded."
      )
    )
}

resampled_gene_set <- gene_set_results[
  gene_set_method == "fry_self_contained_rotation" &
    signature_definition == "size_matched_active_resample"
]
resample_summary <- resampled_gene_set[
  ,
  .(
    n_tests = .N,
    n_pass = sum(family_fdr_concordant, na.rm = TRUE),
    pass_fraction = mean(
      family_fdr_concordant,
      na.rm = TRUE
    )
  ),
  by = .(resample_id, modality)
]
resample_overall <- resampled_gene_set[
  ,
  .(
    n_tests = .N,
    n_pass = sum(family_fdr_concordant, na.rm = TRUE),
    pass_fraction = mean(
      family_fdr_concordant,
      na.rm = TRUE
    )
  ),
  by = resample_id
]
resample_quantiles <- resample_summary[
  ,
  .(
    n_resamples = uniqueN(resample_id),
    median_n_tests = median(n_tests),
    median_n_pass = median(n_pass),
    q025_n_pass = unname(quantile(n_pass, 0.025)),
    q975_n_pass = unname(quantile(n_pass, 0.975)),
    median_pass_fraction = median(pass_fraction),
    q025_pass_fraction =
      unname(quantile(pass_fraction, 0.025)),
    q975_pass_fraction =
      unname(quantile(pass_fraction, 0.975)),
    proportion_resamples_with_any_pass = mean(n_pass > 0)
  ),
  by = modality
]
resample_quantiles <- rbindlist(
  list(
    resample_quantiles,
    resample_overall[
      ,
      .(
        modality = "all_modalities",
        n_resamples = uniqueN(resample_id),
        median_n_tests = median(n_tests),
        median_n_pass = median(n_pass),
        q025_n_pass = unname(quantile(n_pass, 0.025)),
        q975_n_pass = unname(quantile(n_pass, 0.975)),
        median_pass_fraction = median(pass_fraction),
        q025_pass_fraction =
          unname(quantile(pass_fraction, 0.025)),
        q975_pass_fraction =
          unname(quantile(pass_fraction, 0.975)),
        proportion_resamples_with_any_pass =
          mean(n_pass > 0)
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

uninflamed_match <- strict_gene_set[
  ibd_state == "uninflamed_CD",
  .(
    modality,
    data_compartment,
    dataset,
    celltype,
    contrast,
    signature_compartment,
    signature_direction,
    uninflamed_pass = family_fdr_concordant,
    uninflamed_p = p_value,
    uninflamed_q = q_value_bh_analysis_family,
    uninflamed_n_genes_tested = n_genes_tested
  )
]
paired_resample <- merge(
  resampled_gene_set,
  uninflamed_match,
  by = c(
    "modality",
    "data_compartment",
    "dataset",
    "celltype",
    "contrast",
    "signature_compartment",
    "signature_direction"
  ),
  all = FALSE
)
paired_resample[
  ,
  active_only :=
    family_fdr_concordant & !uninflamed_pass
]
paired_resample[
  ,
  uninflamed_only :=
    !family_fdr_concordant & uninflamed_pass
]
paired_comparison <- paired_resample[
  ,
  {
    active_only_count <- sum(active_only, na.rm = TRUE)
    uninflamed_only_count <- sum(
      uninflamed_only,
      na.rm = TRUE
    )
    discordant <- active_only_count +
      uninflamed_only_count
    exact_p <- if (discordant == 0L) {
      1
    } else {
      binom.test(
        active_only_count,
        discordant,
        p = 0.5
      )$p.value
    }
    list(
      n_pairs = .N,
      active_pass = sum(
        family_fdr_concordant,
        na.rm = TRUE
      ),
      uninflamed_pass = sum(
        uninflamed_pass,
        na.rm = TRUE
      ),
      active_only = active_only_count,
      uninflamed_only = uninflamed_only_count,
      exact_mcnemar_p = exact_p
    )
  },
  by = resample_id
]
paired_summary <- paired_comparison[
  ,
  .(
    n_resamples = uniqueN(resample_id),
    median_n_pairs = median(n_pairs),
    median_active_pass = median(active_pass),
    q025_active_pass =
      unname(quantile(active_pass, 0.025)),
    q975_active_pass =
      unname(quantile(active_pass, 0.975)),
    median_uninflamed_pass = median(uninflamed_pass),
    median_active_only = median(active_only),
    median_uninflamed_only = median(uninflamed_only),
    median_exact_mcnemar_p = median(exact_mcnemar_p),
    proportion_exact_mcnemar_p_lt_0_05 =
      mean(exact_mcnemar_p < 0.05)
  )
]
comparison_rows[[length(comparison_rows) + 1L]] <-
  data.table(
    method =
      "fry_size_matched_active_resampling_paired",
    comparison =
      "active_CD_subsets_vs_uninflamed_CD_same_test_units",
    active_pass = paired_summary$median_active_pass,
    active_total = paired_summary$median_n_pairs,
    comparator_pass =
      paired_summary$median_uninflamed_pass,
    comparator_total = paired_summary$median_n_pairs,
    odds_ratio = NA_real_,
    p_value = paired_summary$median_exact_mcnemar_p,
    inference = paste0(
      "Median across ",
      n_resamples,
      " fixed size-matched draws; ",
      sprintf(
        "%.3f",
        paired_summary$
          proportion_exact_mcnemar_p_lt_0_05
      ),
      " of exact paired comparisons had p<0.05."
    )
  )

comparison_table <- rbindlist(
  comparison_rows,
  use.names = TRUE,
  fill = TRUE
)
fwrite(
  comparison_table,
  file.path(
    result_dir,
    "revision_active_uninflamed_comparison.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  resample_summary,
  file.path(
    result_dir,
    "revision_size_matched_resampling_by_modality.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  paired_comparison,
  file.path(
    result_dir,
    "revision_size_matched_paired_comparison.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  rbindlist(
    list(
      resample_quantiles,
      data.table(
        modality = "paired_active_vs_uninflamed",
        n_resamples = paired_summary$n_resamples,
        median_n_tests = paired_summary$median_n_pairs,
        median_n_pass =
          paired_summary$median_active_pass,
        q025_n_pass = paired_summary$q025_active_pass,
        q975_n_pass = paired_summary$q975_active_pass,
        median_pass_fraction =
          paired_summary$median_active_pass /
            paired_summary$median_n_pairs,
        q025_pass_fraction =
          paired_summary$q025_active_pass /
            paired_summary$median_n_pairs,
        q975_pass_fraction =
          paired_summary$q975_active_pass /
            paired_summary$median_n_pairs,
        proportion_resamples_with_any_pass =
          mean(paired_comparison$active_pass > 0),
        median_uninflamed_pass =
          paired_summary$median_uninflamed_pass,
        proportion_exact_mcnemar_p_lt_0_05 =
          paired_summary$
            proportion_exact_mcnemar_p_lt_0_05
      )
    ),
    use.names = TRUE,
    fill = TRUE
  ),
  file.path(
    table_dir,
    "Table_S14_size_matched_signature_resampling.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

failure_table <- if (length(gene_set_failure_rows)) {
  rbindlist(
    gene_set_failure_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table(
    gene_set_method = character(),
    modality = character(),
    data_compartment = character(),
    dataset = character(),
    celltype = character(),
    contrast = character(),
    error = character()
  )
}
fwrite(
  failure_table,
  file.path(
    result_dir,
    "revision_gene_set_failures.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

qc <- list(
  generated_at_utc = format(
    Sys.time(),
    tz = "UTC",
    usetz = TRUE
  ),
  project_root = project_root,
  n_resamples = n_resamples,
  random_seed = 20260726L,
  gene_set_methods = list(
    limma_version = as.character(packageVersion("limma")),
    primary = paste(
      "Directional fry self-contained sample-level rotation test",
      "for recurrence of a source-defined signature"
    ),
    competitive_sensitivity = paste(
      "camera competitive test for shift beyond the",
      "transcriptome-wide background"
    ),
    camera_intergene_correlation = paste(
      "estimated separately for each set with",
      "inter.gene.cor=NA and allow.neg.cor=TRUE"
    ),
    minimum_tested_genes = minimum_camera_genes,
    multiplicity = paste(
      "BH within modality, signature definition, and disease-state",
      "families; each size-matched resample has its own family."
    )
  ),
  signature_definitions = list(
    strict = paste(
      "IBDverse q<0.05 and |log2FC|>=0.25;",
      "same direction in at least two cell types and no",
      "significant opposing cell type"
    ),
    relaxed = paste(
      "Sensitivity signature using the same thresholds but at",
      "least one concordant cell type and no significant",
      "opposing cell type"
    ),
    psoriasis_control = paste(
      "Paired GSE13355 PP versus PN genes at BH q<0.05 and",
      "|log2FC|>=0.25; top direction-specific genes matched to",
      "the strict active epithelial signature sizes"
    )
  ),
  gse13355 = list(
    source = "NCBI_GEO_GSE13355_series_matrix",
    comparison = "58 paired psoriasis PP versus PN samples",
    n_complete_pairs = length(complete_subjects),
    sha256 =
      "087043C4A620828D65F3055840BE9DE25BD31306D5CAF018AE28CE5D18DE6194"
  ),
  n_gene_set_results = nrow(gene_set_results),
  n_main_gene_set_results = nrow(main_gene_set),
  n_resampled_fry_results = nrow(resampled_gene_set),
  n_gene_set_failures = nrow(failure_table),
  strict_counts_by_modality = strict_counts,
  strict_overall = strict_overall,
  strict_fisher_p = strict_fisher$p.value,
  camera_strict_counts_by_modality =
    camera_strict$counts,
  camera_strict_overall = camera_strict$overall,
  camera_strict_fisher_p =
    camera_strict$fisher$p.value,
  resample_quantiles = resample_quantiles,
  paired_resampling_summary = paired_summary,
  output_files = list(
    gene_set_all =
      "results/revision_correlation_aware_gene_set_results.tsv.gz",
    gene_set_main =
      "tables/Table_S13_correlation_aware_transcriptomic_robustness.tsv",
    size_matched =
      "tables/Table_S14_size_matched_signature_resampling.tsv",
    comparison =
      "results/revision_active_uninflamed_comparison.tsv",
    psoriasis_de =
      "results/psoriasis_GSE13355_PP_vs_PN_paired_de.tsv.gz",
    psoriasis_signature =
      "results/non_gut_psoriasis_signature_membership.tsv",
    relaxed_signature =
      "results/ibdverse_relaxed_signature_membership.tsv"
  ),
  inference_boundary = paste(
    "The primary fry analysis produced one strict active-CD pass",
    "and the competitive camera analysis produced none; activity",
    "specificity was not supported by the formal or size-matched",
    "comparisons. The original fgsea screen is exploratory and does",
    "not establish a CD-specific gut-nose state, causal mediation,",
    "cell migration, or organ-to-organ signalling."
  )
)
write_json(
  qc,
  file.path(
    result_dir,
    "revision_transcriptomic_robustness_qc.json"
  ),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

cat(
  "Transcriptomic robustness analysis complete:",
  nrow(main_gene_set),
  "main correlation-aware tests;",
  nrow(resampled_gene_set),
  "resampled fry tests;",
  nrow(failure_table),
  "gene-set failures.\n"
)
