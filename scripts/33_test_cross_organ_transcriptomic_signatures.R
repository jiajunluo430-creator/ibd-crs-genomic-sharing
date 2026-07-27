#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(jsonlite)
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

result_dir <- file.path(project_root, "results")
ibdverse_zip <- file.path(
  project_root,
  "data",
  "orthogonal",
  "ibdverse",
  "S-BSST2944_DGE.zip"
)
if (!file.exists(ibdverse_zip)) {
  stop("IBDverse DGE archive is missing")
}

signature_q_threshold <- 0.05
signature_abs_log2fc_threshold <- 0.25
signature_min_concordant_celltypes <- 2L
fgsea_min_size <- 15L
fgsea_max_size <- 5000L
candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")

ibdverse_members <- data.table(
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
  ),
  evidence_role = c(
    "primary_active_disease_signature",
    "specificity_uninflamed_signature"
  )
)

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
    fifelse(grepl(immune_pattern, cell_label), "immune", NA_character_)
  )
}

signature_membership_rows <- list()
source_qc_rows <- list()
for (source_index in seq_len(nrow(ibdverse_members))) {
  source_row <- ibdverse_members[source_index]
  dge <- read_nested_gzip_tsv(
    ibdverse_zip,
    source_row$archive_member
  )
  required_columns <- c(
    "gene_symbol",
    "log2fc",
    "pvalue",
    "test_statistic",
    "target_variable",
    "reference_value",
    "coef_value",
    "cell_label",
    "qvalue_bh_allcelltypes"
  )
  missing_columns <- setdiff(required_columns, names(dge))
  if (length(missing_columns)) {
    stop(
      "IBDverse columns missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }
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
  gene_summary <- significant[
    ,
    .(
      n_up_celltypes = uniqueN(cell_label[log2fc > 0]),
      n_down_celltypes = uniqueN(cell_label[log2fc < 0]),
      median_log2fc = median(log2fc),
      min_qvalue_bh_allcelltypes = min(qvalue_bh_allcelltypes),
      supporting_celltypes = paste(
        sort(unique(as.character(cell_label))),
        collapse = ";"
      )
    ),
    by = .(broad_compartment, gene_symbol)
  ]
  up <- gene_summary[
    n_up_celltypes >= signature_min_concordant_celltypes &
      n_down_celltypes == 0L
  ]
  if (nrow(up)) {
    up[
      ,
      `:=`(
        ibd_state = source_row$ibd_state,
        intended_contrast = source_row$intended_contrast,
        signature_direction = "up",
        expected_nasal_direction = "positive",
        signature_name = paste(
          source_row$ibd_state,
          broad_compartment,
          "up",
          sep = "__"
        )
      )
    ]
    signature_membership_rows[[
      length(signature_membership_rows) + 1L
    ]] <- up
  }
  down <- gene_summary[
    n_down_celltypes >= signature_min_concordant_celltypes &
      n_up_celltypes == 0L
  ]
  if (nrow(down)) {
    down[
      ,
      `:=`(
        ibd_state = source_row$ibd_state,
        intended_contrast = source_row$intended_contrast,
        signature_direction = "down",
        expected_nasal_direction = "negative",
        signature_name = paste(
          source_row$ibd_state,
          broad_compartment,
          "down",
          sep = "__"
        )
      )
    ]
    signature_membership_rows[[
      length(signature_membership_rows) + 1L
    ]] <- down
  }
  source_qc_rows[[length(source_qc_rows) + 1L]] <- data.table(
    ibd_state = source_row$ibd_state,
    intended_contrast = source_row$intended_contrast,
    n_rows_input = nrow(dge),
    n_celltypes_mapped = uniqueN(dge$cell_label),
    n_significant_rows_after_effect_threshold = nrow(significant)
  )
  rm(dge, significant, gene_summary)
  invisible(gc(verbose = FALSE))
}

signature_membership <- rbindlist(
  signature_membership_rows,
  use.names = TRUE,
  fill = TRUE
)
if (!nrow(signature_membership)) {
  stop("No IBDverse consensus signature passed the frozen definition")
}
setcolorder(
  signature_membership,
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
setorder(signature_membership, signature_name, gene_symbol)

signature_summary <- signature_membership[
  ,
  .(
    n_genes = uniqueN(gene_symbol),
    median_abs_ibd_log2fc = median(abs(median_log2fc)),
    n_frozen_locus_genes = uniqueN(
      gene_symbol[gene_symbol %in% candidate_genes]
    ),
    frozen_locus_genes = paste(
      sort(unique(gene_symbol[gene_symbol %in% candidate_genes])),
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
signature_summary[
  ,
  fgsea_testable :=
    n_genes >= fgsea_min_size & n_genes <= fgsea_max_size
]

fwrite(
  signature_membership,
  file.path(
    result_dir,
    "ibdverse_consensus_signature_membership.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  signature_summary,
  file.path(
    result_dir,
    "ibdverse_consensus_signature_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

signature_paths <- split(
  signature_membership$gene_symbol,
  signature_membership$signature_name
)
signature_paths <- lapply(signature_paths, unique)
testable_names <- signature_summary[
  fgsea_testable == TRUE,
  signature_name
]
signature_paths <- signature_paths[
  intersect(names(signature_paths), testable_names)
]
if (!length(signature_paths)) {
  stop("No consensus signature has a testable size")
}

signed_z_from_p <- function(effect, p_value) {
  bounded_p <- pmin(pmax(p_value, 1e-300), 1)
  sign(effect) * qnorm(bounded_p / 2, lower.tail = FALSE)
}

collapse_rank <- function(gene, statistic) {
  table <- data.table(
    gene = as.character(gene),
    statistic = as.numeric(statistic)
  )
  table <- table[
    !is.na(gene) &
      nzchar(gene) &
      is.finite(statistic)
  ]
  table <- table[
    order(-abs(statistic)),
    .SD[1L],
    by = gene
  ]
  ranks <- table$statistic
  names(ranks) <- table$gene
  sort(ranks, decreasing = TRUE)
}

run_fgsea_group <- function(
  ranks,
  pathways,
  modality,
  compartment,
  dataset,
  contrast,
  celltype,
  same_anatomical_site,
  evidence_role,
  n_test_samples,
  n_reference_samples
) {
  if (length(ranks) < 500L || !length(pathways)) {
    return(NULL)
  }
  result <- suppressWarnings(
    fgseaMultilevel(
      pathways = pathways,
      stats = ranks,
      minSize = fgsea_min_size,
      maxSize = fgsea_max_size,
      eps = 1e-10,
      scoreType = "std",
      nproc = 1L
    )
  )
  if (!nrow(result)) {
    return(NULL)
  }
  result <- as.data.table(result)
  result[
    ,
    leadingEdge := vapply(
      leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1L)
    )
  ]
  result[
    ,
    `:=`(
      modality = modality,
      compartment = compartment,
      dataset = dataset,
      contrast = contrast,
      celltype = celltype,
      same_anatomical_site = same_anatomical_site,
      evidence_role = evidence_role,
      n_test_samples = n_test_samples,
      n_reference_samples = n_reference_samples,
      n_ranked_genes = length(ranks)
    )
  ]
  result
}

enrichment_rows <- list()
set.seed(20260726)

nasal_inputs <- data.table(
  compartment = c("epithelial", "immune"),
  path = file.path(
    result_dir,
    c(
      "nasal_epithelial_genomewide_pseudobulk_de.tsv.gz",
      "nasal_immune_genomewide_pseudobulk_de.tsv.gz"
    )
  )
)
if (any(!file.exists(nasal_inputs$path))) {
  stop("Run scripts/32_analyze_nasal_genomewide_pseudobulk.R first")
}

for (input_index in seq_len(nrow(nasal_inputs))) {
  input_row <- nasal_inputs[input_index]
  de <- fread(input_row$path)
  de[
    ,
    rank_statistic :=
      signed_z_from_p(log2_fold_change, p_value)
  ]
  group_columns <- c(
    "celltype",
    "contrast",
    "test_group",
    "reference_group",
    "same_anatomical_site",
    "evidence_role",
    "n_test_samples",
    "n_reference_samples"
  )
  groups <- unique(de[, ..group_columns])
  matching_path_names <- signature_summary[
    broad_compartment == input_row$compartment &
      fgsea_testable == TRUE,
    signature_name
  ]
  pathways <- signature_paths[matching_path_names]
  for (group_index in seq_len(nrow(groups))) {
    group_row <- groups[group_index]
    subset <- de[
      celltype == group_row$celltype &
        contrast == group_row$contrast
    ]
    ranks <- collapse_rank(subset$gene, subset$rank_statistic)
    result <- run_fgsea_group(
      ranks,
      pathways,
      "nasal_single_cell_pseudobulk",
      input_row$compartment,
      "Liao_nasal_atlas",
      group_row$contrast,
      group_row$celltype,
      as.logical(group_row$same_anatomical_site),
      group_row$evidence_role,
      as.integer(group_row$n_test_samples),
      as.integer(group_row$n_reference_samples)
    )
    if (!is.null(result)) {
      enrichment_rows[[length(enrichment_rows) + 1L]] <- result
    }
  }
  rm(de)
  invisible(gc(verbose = FALSE))
}

bulk_path <- file.path(
  result_dir,
  "nasal_bulk_all_gene_differential_expression.tsv.gz"
)
bulk_registry_path <- file.path(
  result_dir,
  "nasal_bulk_contrast_registry.tsv"
)
if (!file.exists(bulk_path) || !file.exists(bulk_registry_path)) {
  stop("Run scripts/31_analyze_nasal_bulk.R first")
}
bulk <- fread(bulk_path)
bulk_registry <- fread(bulk_registry_path)
bulk[
  ,
  rank_statistic :=
    signed_z_from_p(log2_fold_change, p_value)
]
bulk_groups <- unique(
  bulk[
    ,
    .(
      dataset,
      contrast,
      reference_group,
      test_group,
      same_anatomical_site,
      paired_design,
      evidence_role
    )
  ]
)
for (group_index in seq_len(nrow(bulk_groups))) {
  group_row <- bulk_groups[group_index]
  subset <- bulk[
    dataset == group_row$dataset &
      contrast == group_row$contrast
  ]
  ranks <- collapse_rank(subset$gene, subset$rank_statistic)
  for (compartment_value in c("epithelial", "immune")) {
    matching_path_names <- signature_summary[
      broad_compartment == compartment_value &
        fgsea_testable == TRUE,
      signature_name
    ]
    pathways <- signature_paths[matching_path_names]
    result <- run_fgsea_group(
      ranks,
      pathways,
      "nasal_bulk",
      compartment_value,
      group_row$dataset,
      group_row$contrast,
      "bulk_tissue",
      as.logical(group_row$same_anatomical_site),
      group_row$evidence_role,
      NA_integer_,
      NA_integer_
    )
    if (!is.null(result)) {
      enrichment_rows[[length(enrichment_rows) + 1L]] <- result
    }
  }
}

enrichment <- rbindlist(enrichment_rows, use.names = TRUE, fill = TRUE)
if (!nrow(enrichment)) {
  stop("No cross-organ enrichment result was generated")
}
setnames(enrichment, "pathway", "signature_name")
enrichment <- merge(
  enrichment,
  signature_summary[
    ,
    .(
      signature_name,
      ibd_state,
      intended_contrast,
      signature_direction,
      expected_nasal_direction,
      n_signature_genes = n_genes
    )
  ],
  by = "signature_name",
  all.x = TRUE,
  sort = FALSE
)
enrichment[
  ,
  direction_concordant :=
    !is.na(NES) &
      (
        (signature_direction == "up" & NES > 0) |
          (signature_direction == "down" & NES < 0)
      )
]
enrichment[
  ,
  analysis_family := fifelse(
    same_anatomical_site & ibd_state == "inflamed_CD",
    paste0(modality, "__active_same_site_primary"),
    fifelse(
      same_anatomical_site & ibd_state == "uninflamed_CD",
      paste0(modality, "__uninflamed_same_site_specificity"),
      paste0(modality, "__site_confounded_secondary")
    )
  )
]
enrichment[
  ,
  q_value_bh_all_cross_organ_tests := p.adjust(pval, method = "BH")
]
enrichment[
  ,
  q_value_bh_analysis_family := p.adjust(pval, method = "BH"),
  by = analysis_family
]
enrichment[
  ,
  family_fdr_concordant :=
    !is.na(q_value_bh_analysis_family) &
      direction_concordant &
      q_value_bh_analysis_family < 0.05
]
enrichment[
  ,
  global_fdr_concordant :=
    !is.na(q_value_bh_all_cross_organ_tests) &
      direction_concordant &
      q_value_bh_all_cross_organ_tests < 0.05
]
enrichment[
  ,
  primary_signature_pass :=
    same_anatomical_site &
      ibd_state == "inflamed_CD" &
      family_fdr_concordant
]
enrichment[
  ,
  evidence_label := fifelse(
    global_fdr_concordant,
    "Verified_global_FDR_concordant_enrichment",
    fifelse(
      primary_signature_pass,
      "Verified_primary_family_FDR_concordant_enrichment",
      fifelse(
        family_fdr_concordant,
        "Verified_secondary_family_FDR_concordant_enrichment",
        "No_FDR_concordant_enrichment"
      )
    )
  )
]

setcolorder(
  enrichment,
  c(
    "modality",
    "compartment",
    "dataset",
    "celltype",
    "contrast",
    "same_anatomical_site",
    "evidence_role",
    "analysis_family",
    "signature_name",
    "ibd_state",
    "intended_contrast",
    "signature_direction",
    "expected_nasal_direction",
    "direction_concordant",
    "ES",
    "NES",
    "pval",
    "q_value_bh_analysis_family",
    "q_value_bh_all_cross_organ_tests",
    "family_fdr_concordant",
    "global_fdr_concordant",
    "primary_signature_pass",
    "size",
    "n_signature_genes",
    "n_ranked_genes",
    "n_test_samples",
    "n_reference_samples",
    "leadingEdge",
    "evidence_label"
  )
)
enrichment[, absolute_NES_for_sorting := abs(NES)]
setorder(
  enrichment,
  q_value_bh_all_cross_organ_tests,
  q_value_bh_analysis_family,
  -absolute_NES_for_sorting
)
enrichment[, absolute_NES_for_sorting := NULL]

enrichment_path <- file.path(
  result_dir,
  "cross_organ_transcriptomic_enrichment.tsv"
)
fwrite(
  enrichment,
  enrichment_path,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

family_summary <- enrichment[
  ,
  .(
    n_tests = .N,
    n_direction_concordant = sum(direction_concordant, na.rm = TRUE),
    n_family_fdr_concordant = sum(
      family_fdr_concordant,
      na.rm = TRUE
    ),
    n_global_fdr_concordant = sum(
      global_fdr_concordant,
      na.rm = TRUE
    ),
    n_primary_signature_pass = sum(
      primary_signature_pass,
      na.rm = TRUE
    ),
    min_p_value = if (all(is.na(pval))) {
      NA_real_
    } else {
      min(pval, na.rm = TRUE)
    },
    min_family_q = if (all(is.na(q_value_bh_analysis_family))) {
      NA_real_
    } else {
      min(q_value_bh_analysis_family, na.rm = TRUE)
    },
    min_global_q = if (
      all(is.na(q_value_bh_all_cross_organ_tests))
    ) {
      NA_real_
    } else {
      min(q_value_bh_all_cross_organ_tests, na.rm = TRUE)
    }
  ),
  by = .(analysis_family)
]
fwrite(
  family_summary,
  file.path(
    result_dir,
    "cross_organ_transcriptomic_family_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

top_verified <- enrichment[
  family_fdr_concordant == TRUE,
  .(
    modality,
    compartment,
    dataset,
    celltype,
    contrast,
    same_anatomical_site,
    signature_name,
    NES,
    p_value = pval,
    family_q = q_value_bh_analysis_family,
    global_q = q_value_bh_all_cross_organ_tests,
    primary_signature_pass,
    leadingEdge
  )
]
fwrite(
  top_verified,
  file.path(
    result_dir,
    "cross_organ_transcriptomic_verified_hits.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

qc <- list(
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  project_root = project_root,
  ibdverse_archive_relpath = substring(
    ibdverse_zip,
    nchar(project_root) + 2L
  ),
  ibdverse_source_tables = ibdverse_members,
  signature_definition = list(
    qvalue_bh_allcelltypes_lt = signature_q_threshold,
    absolute_log2fc_gte = signature_abs_log2fc_threshold,
    minimum_concordant_celltypes = signature_min_concordant_celltypes,
    opposing_significant_celltypes_allowed = 0L,
    minimum_signature_size = fgsea_min_size,
    maximum_signature_size = fgsea_max_size
  ),
  source_qc = rbindlist(source_qc_rows),
  signature_summary = signature_summary,
  rank_statistic = paste(
    "sign(log2 fold change) multiplied by the two-sided",
    "normal-equivalent z score from the gene-level p value"
  ),
  enrichment_method = paste(
    "fgseaMultilevel competitive preranked enrichment;",
    "one method only, no algorithm stacking"
  ),
  multiplicity = paste(
    "BH across all tests plus a prespecified BH family defined by",
    "modality, active versus uninflamed signature role, and anatomy."
  ),
  inference_boundary = paste(
    "Concordant enrichment indicates a shared transcriptional state;",
    "it does not establish causal mediation or cell trafficking."
  ),
  n_enrichment_tests = nrow(enrichment),
  n_primary_signature_pass = sum(
    enrichment$primary_signature_pass,
    na.rm = TRUE
  ),
  n_global_fdr_concordant = sum(
    enrichment$global_fdr_concordant,
    na.rm = TRUE
  ),
  n_family_fdr_concordant = sum(
    enrichment$family_fdr_concordant,
    na.rm = TRUE
  ),
  family_summary = family_summary,
  output_files = list(
    signature_membership =
      "results/ibdverse_consensus_signature_membership.tsv",
    signature_summary =
      "results/ibdverse_consensus_signature_summary.tsv",
    enrichment =
      "results/cross_organ_transcriptomic_enrichment.tsv",
    verified_hits =
      "results/cross_organ_transcriptomic_verified_hits.tsv",
    family_summary =
      "results/cross_organ_transcriptomic_family_summary.tsv"
  )
)
write_json(
  qc,
  file.path(
    result_dir,
    "cross_organ_transcriptomic_qc.json"
  ),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "null"
)

cat(
  "Cross-organ transcriptomic analysis complete:",
  nrow(signature_summary), "IBDverse consensus signatures;",
  nrow(enrichment), "enrichment tests;",
  sum(enrichment$primary_signature_pass, na.rm = TRUE),
  "primary passes;",
  sum(enrichment$global_fdr_concordant, na.rm = TRUE),
  "global-FDR concordant hits\n"
)
