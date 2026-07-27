#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(data.table)
  library(edgeR)
  library(jsonlite)
  library(limma)
  library(org.Hs.eg.db)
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

input_dir <- file.path(project_root, "data", "orthogonal", "nasal_bulk")
result_dir <- file.path(project_root, "results")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

candidate_genes <- c("BACH2", "SH2B3", "SMAD3", "ZFP90")

required_files <- c(
  "GSE36830_series_matrix.txt.gz",
  "GPL570.annot.gz",
  "GSE136825_genecounts_20190903.txt.gz",
  "GSE179265_readcount_genename.txt.gz"
)
missing_files <- required_files[
  !file.exists(file.path(input_dir, required_files))
]
if (length(missing_files)) {
  stop("Required input files are missing: ", paste(missing_files, collapse = ", "))
}

metadata_paths <- c(
  GSE36830 = file.path(result_dir, "GSE36830_sample_metadata.tsv"),
  GSE136825 = file.path(result_dir, "GSE136825_sample_metadata.tsv"),
  GSE179265 = file.path(result_dir, "GSE179265_sample_metadata.tsv")
)
if (any(!file.exists(metadata_paths))) {
  stop("Run scripts/30_inspect_nasal_bulk.py before this analysis")
}

contrast_registry <- data.table(
  dataset = c(
    rep("GSE36830", 5L),
    rep("GSE136825", 3L),
    "GSE179265"
  ),
  contrast = c(
    "CRSsNP_UT_vs_Control_UT",
    "CRSwNP_UT_vs_Control_UT",
    "CRSwNP_UT_vs_CRSsNP_UT",
    "CRSwNP_polyp_vs_CRSwNP_UT_paired",
    "CRSwNP_polyp_vs_Control_UT",
    "CRSwNP_IT_vs_Control_IT",
    "CRSwNP_NP_vs_Control_IT",
    "CRSwNP_NP_vs_CRSwNP_IT",
    "CRSwNP_NP_all_vs_Control_UT"
  ),
  reference_group = c(
    "Control_UT",
    "Control_UT",
    "CRSsNP_UT",
    "CRSwNP_UT",
    "Control_UT",
    "Control_IT",
    "Control_IT",
    "CRSwNP_IT",
    "Control_UT"
  ),
  test_group = c(
    "CRSsNP_UT",
    "CRSwNP_UT",
    "CRSwNP_UT",
    "CRSwNP_polyp",
    "CRSwNP_polyp",
    "CRSwNP_IT",
    "CRSwNP_NP",
    "CRSwNP_NP",
    "CRSwNP_NP"
  ),
  same_anatomical_site = c(
    TRUE, TRUE, TRUE, FALSE, FALSE,
    TRUE, FALSE, FALSE, FALSE
  ),
  paired_design = c(
    FALSE, FALSE, FALSE, TRUE, FALSE,
    FALSE, FALSE, FALSE, FALSE
  ),
  evidence_role = c(
    "primary_same_site_subtype",
    "primary_same_site_subtype",
    "primary_same_site_subtype",
    "secondary_paired_tissue_state",
    "secondary_site_confounded_replication",
    "primary_same_site_independent_cohort",
    "secondary_site_confounded_replication",
    "secondary_within_disease_tissue_state_unpaired",
    "secondary_site_and_ancestry_confounded_replication"
  ),
  interpretation_boundary = c(
    rep(
      "Disease/subtype expression contrast at a matched anatomical site",
      3L
    ),
    "Paired tissue-state contrast within six explicitly numbered CRSwNP subjects",
    "Disease and anatomical site are inseparable",
    "CRSwNP and control inferior turbinate comparison",
    "Disease and anatomical site are inseparable",
    "Tissue state within CRSwNP; pairing was not assumed",
    "Disease, tissue site, and population structure are not fully separable"
  )
)
fwrite(
  contrast_registry,
  file.path(result_dir, "nasal_bulk_contrast_registry.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

read_geo_matrix <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  begin <- match("!series_matrix_table_begin", lines)
  end <- match("!series_matrix_table_end", lines)
  if (is.na(begin) || is.na(end) || end <= begin + 1L) {
    stop("Could not locate GEO series matrix data block in ", path)
  }
  matrix_text <- paste(lines[(begin + 1L):(end - 1L)], collapse = "\n")
  table <- fread(text = matrix_text, sep = "\t", header = TRUE)
  id_column <- names(table)[1L]
  ids <- as.character(table[[id_column]])
  table[[id_column]] <- NULL
  values <- as.matrix(table)
  storage.mode(values) <- "double"
  rownames(values) <- ids
  values
}

collapse_counts_by_symbol <- function(counts, symbols) {
  keep <- !is.na(symbols) & nzchar(symbols)
  counts <- counts[keep, , drop = FALSE]
  symbols <- symbols[keep]
  collapsed <- rowsum(counts, group = symbols, reorder = FALSE)
  storage.mode(collapsed) <- "integer"
  collapsed
}

make_candidate_rows <- function(
  all_gene_table,
  dataset,
  contrast,
  reference_group,
  test_group,
  expressed_genes
) {
  matched <- all_gene_table[match(candidate_genes, gene)]
  data.table(
    dataset = dataset,
    contrast = contrast,
    reference_group = reference_group,
    test_group = test_group,
    gene = candidate_genes,
    log2_fold_change = matched$log2_fold_change,
    statistic = matched$statistic,
    p_value = matched$p_value,
    q_value_all_genes_within_contrast =
      matched$q_value_all_genes_within_contrast,
    mean_expression = matched$mean_expression,
    test_status = fifelse(
      candidate_genes %in% all_gene_table$gene,
      "TESTED",
      fifelse(
        candidate_genes %in% expressed_genes,
        "MODEL_RESULT_MISSING",
        "NOT_TESTED_LOW_OR_ABSENT_EXPRESSION"
      )
    )
  )
}

all_gene_results <- list()
candidate_results <- list()
sample_expression_results <- list()
qc_rows <- list()

append_result <- function(
  result_table,
  dataset,
  contrast,
  reference_group,
  test_group,
  expressed_genes
) {
  dataset_value <- dataset
  contrast_value <- contrast
  registry_row <- contrast_registry[
    dataset == dataset_value & contrast == contrast_value
  ]
  if (nrow(registry_row) != 1L) {
    stop("Contrast registry mismatch for ", dataset, " / ", contrast)
  }
  result_table[
    , `:=`(
      dataset = dataset,
      contrast = contrast,
      reference_group = reference_group,
      test_group = test_group,
      same_anatomical_site = registry_row$same_anatomical_site,
      paired_design = registry_row$paired_design,
      evidence_role = registry_row$evidence_role
    )
  ]
  setcolorder(
    result_table,
    c(
      "dataset", "contrast", "reference_group", "test_group",
      "same_anatomical_site", "paired_design", "evidence_role",
      "gene", "log2_fold_change", "statistic", "p_value",
      "q_value_all_genes_within_contrast", "mean_expression"
    )
  )
  all_gene_results[[length(all_gene_results) + 1L]] <<- result_table
  candidate_results[[length(candidate_results) + 1L]] <<-
    make_candidate_rows(
      result_table,
      dataset,
      contrast,
      reference_group,
      test_group,
      expressed_genes
    )
}

run_limma_unpaired <- function(
  expression,
  group,
  dataset,
  contrast,
  reference_group,
  test_group
) {
  selected <- which(group %in% c(reference_group, test_group))
  pair_group <- factor(
    group[selected],
    levels = c(reference_group, test_group)
  )
  if (any(table(pair_group) < 3L)) {
    stop("Fewer than three samples in a limma comparison group")
  }
  design <- model.matrix(~pair_group)
  fit <- lmFit(expression[, selected, drop = FALSE], design)
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)
  table <- as.data.table(
    topTable(
      fit,
      coef = ncol(design),
      number = Inf,
      sort.by = "none"
    ),
    keep.rownames = "gene"
  )
  setnames(
    table,
    c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val"),
    c(
      "log2_fold_change", "mean_expression", "statistic",
      "p_value", "q_value_all_genes_within_contrast"
    ),
    skip_absent = TRUE
  )
  table <- table[
    ,
    .(
      gene,
      log2_fold_change,
      statistic,
      p_value,
      q_value_all_genes_within_contrast,
      mean_expression
    )
  ]
  append_result(
    table,
    dataset,
    contrast,
    reference_group,
    test_group,
    rownames(expression)
  )
}

run_limma_paired <- function(
  expression,
  group,
  subject,
  dataset,
  contrast,
  reference_group,
  test_group
) {
  selected <- which(group %in% c(reference_group, test_group))
  pair_group <- factor(
    group[selected],
    levels = c(reference_group, test_group)
  )
  pair_subject <- factor(subject[selected])
  subject_table <- table(pair_subject, pair_group)
  if (
    nrow(subject_table) < 3L ||
      any(subject_table[, reference_group] != 1L) ||
      any(subject_table[, test_group] != 1L)
  ) {
    stop("The explicit paired design is incomplete")
  }
  design <- model.matrix(~pair_subject + pair_group)
  coefficient <- tail(colnames(design), 1L)
  fit <- lmFit(expression[, selected, drop = FALSE], design)
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)
  table <- as.data.table(
    topTable(fit, coef = coefficient, number = Inf, sort.by = "none"),
    keep.rownames = "gene"
  )
  setnames(
    table,
    c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val"),
    c(
      "log2_fold_change", "mean_expression", "statistic",
      "p_value", "q_value_all_genes_within_contrast"
    ),
    skip_absent = TRUE
  )
  table <- table[
    ,
    .(
      gene,
      log2_fold_change,
      statistic,
      p_value,
      q_value_all_genes_within_contrast,
      mean_expression
    )
  ]
  append_result(
    table,
    dataset,
    contrast,
    reference_group,
    test_group,
    rownames(expression)
  )
}

run_edger_unpaired <- function(
  counts,
  group,
  dataset,
  contrast,
  reference_group,
  test_group
) {
  selected <- which(group %in% c(reference_group, test_group))
  pair_group <- factor(
    group[selected],
    levels = c(reference_group, test_group)
  )
  if (any(table(pair_group) < 3L)) {
    stop("Fewer than three samples in an edgeR comparison group")
  }
  dge <- DGEList(
    counts = counts[, selected, drop = FALSE],
    group = pair_group
  )
  keep <- filterByExpr(dge, group = pair_group)
  if (sum(keep) < 200L) {
    stop("Fewer than 200 expressed genes remain after edgeR filtering")
  }
  expressed_genes <- rownames(dge)[keep]
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~pair_group)
  dge <- estimateDisp(dge, design, robust = TRUE)
  fit <- glmQLFit(dge, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = ncol(design))
  table <- as.data.table(
    topTags(test, n = Inf, sort.by = "none")$table,
    keep.rownames = "gene"
  )
  setnames(
    table,
    c("logFC", "logCPM", "F", "PValue", "FDR"),
    c(
      "log2_fold_change", "mean_expression", "statistic",
      "p_value", "q_value_all_genes_within_contrast"
    ),
    skip_absent = TRUE
  )
  table <- table[
    ,
    .(
      gene,
      log2_fold_change,
      statistic,
      p_value,
      q_value_all_genes_within_contrast,
      mean_expression
    )
  ]
  append_result(
    table,
    dataset,
    contrast,
    reference_group,
    test_group,
    expressed_genes
  )
}

add_sample_expression <- function(expression, dataset, samples, groups) {
  present <- intersect(candidate_genes, rownames(expression))
  if (!length(present)) {
    return(invisible(NULL))
  }
  long <- as.data.table(
    as.table(expression[present, , drop = FALSE])
  )
  setnames(long, c("gene", "sample", "log2_expression"))
  group_map <- data.table(sample = samples, group = groups)
  long <- merge(long, group_map, by = "sample", all.x = TRUE, sort = FALSE)
  long[, dataset := dataset]
  setcolorder(
    long,
    c("dataset", "sample", "group", "gene", "log2_expression")
  )
  sample_expression_results[[length(sample_expression_results) + 1L]] <<- long
}

# GSE36830: normalized MAS5 intensity ratios, explicitly log2-transformed.
gse36830 <- read_geo_matrix(
  file.path(input_dir, "GSE36830_series_matrix.txt.gz")
)
if (any(!is.finite(gse36830)) || any(gse36830 <= 0)) {
  stop("GSE36830 contains non-positive or non-finite values")
}
gse36830 <- log2(gse36830)

gpl570 <- fread(
  file.path(input_dir, "GPL570.annot.gz"),
  skip = 27L,
  sep = "\t",
  quote = ""
)
if (!all(c("ID", "Gene symbol") %in% names(gpl570))) {
  stop("GPL570 annotation columns were not found")
}
gpl570 <- gpl570[
  !is.na(`Gene symbol`) &
    nzchar(`Gene symbol`) &
    !grepl("///", `Gene symbol`, fixed = TRUE),
  .(probe = as.character(ID), gene = as.character(`Gene symbol`))
]
probe_map <- gpl570$gene[match(rownames(gse36830), gpl570$probe)]
mapped <- !is.na(probe_map) & nzchar(probe_map)
gse36830_gene <- avereps(
  gse36830[mapped, , drop = FALSE],
  ID = probe_map[mapped]
)

meta36830 <- fread(metadata_paths[["GSE36830"]])
meta36830[, sample := as.character(`!Sample_geo_accession`)]
meta36830[, title := as.character(`!Sample_title`)]
meta36830[
  grepl("^Control UT-", title),
  group := "Control_UT"
]
meta36830[
  grepl("^CRSsNP UT-", title),
  group := "CRSsNP_UT"
]
meta36830[
  grepl("^CRSwNP UT-", title),
  group := "CRSwNP_UT"
]
meta36830[
  grepl("^CRSwNP polyp-", title),
  group := "CRSwNP_polyp"
]
meta36830[, subject_number := sub("^.*-", "", title)]
if (
  any(is.na(meta36830$group)) ||
    !setequal(colnames(gse36830_gene), meta36830$sample)
) {
  stop("GSE36830 sample mapping is incomplete")
}
meta36830 <- meta36830[match(colnames(gse36830_gene), sample)]
crswnp_subject <- fifelse(
  meta36830$group %in% c("CRSwNP_UT", "CRSwNP_polyp"),
  paste0("CRSwNP_", meta36830$subject_number),
  paste0(meta36830$group, "_", meta36830$subject_number)
)

add_sample_expression(
  gse36830_gene,
  "GSE36830",
  meta36830$sample,
  meta36830$group
)

run_limma_unpaired(
  gse36830_gene,
  meta36830$group,
  "GSE36830",
  "CRSsNP_UT_vs_Control_UT",
  "Control_UT",
  "CRSsNP_UT"
)
run_limma_unpaired(
  gse36830_gene,
  meta36830$group,
  "GSE36830",
  "CRSwNP_UT_vs_Control_UT",
  "Control_UT",
  "CRSwNP_UT"
)
run_limma_unpaired(
  gse36830_gene,
  meta36830$group,
  "GSE36830",
  "CRSwNP_UT_vs_CRSsNP_UT",
  "CRSsNP_UT",
  "CRSwNP_UT"
)
run_limma_paired(
  gse36830_gene,
  meta36830$group,
  crswnp_subject,
  "GSE36830",
  "CRSwNP_polyp_vs_CRSwNP_UT_paired",
  "CRSwNP_UT",
  "CRSwNP_polyp"
)
run_limma_unpaired(
  gse36830_gene,
  meta36830$group,
  "GSE36830",
  "CRSwNP_polyp_vs_Control_UT",
  "Control_UT",
  "CRSwNP_polyp"
)

qc_rows[[length(qc_rows) + 1L]] <- data.table(
  dataset = "GSE36830",
  platform = "Affymetrix_GPL570_MAS5_median_scaled_log2",
  n_samples = ncol(gse36830_gene),
  n_genes_testable_before_contrast_filter = nrow(gse36830_gene),
  sample_groups = paste(
    paste(names(table(meta36830$group)), as.integer(table(meta36830$group)), sep = "="),
    collapse = ";"
  )
)

# GSE136825: raw gene counts with explicit RHP identifiers in GEO metadata.
raw136825 <- fread(
  file.path(input_dir, "GSE136825_genecounts_20190903.txt.gz")
)
annotation_columns <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
count_columns <- setdiff(names(raw136825), annotation_columns)
if (!length(count_columns) || !all(grepl("\\.bam$", count_columns))) {
  stop("GSE136825 count columns were not identified")
}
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
counts136825 <- collapse_counts_by_symbol(counts136825, row_symbols136825)

meta136825 <- fread(metadata_paths[["GSE136825"]])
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
meta136825 <- meta136825[match(colnames(counts136825), sample)]

dge136825_all <- DGEList(counts = counts136825)
dge136825_all <- calcNormFactors(dge136825_all)
logcpm136825 <- cpm(dge136825_all, log = TRUE, prior.count = 0.5)
add_sample_expression(
  logcpm136825,
  "GSE136825",
  meta136825$sample_id,
  meta136825$group
)
colnames(counts136825) <- meta136825$sample_id

run_edger_unpaired(
  counts136825,
  meta136825$group,
  "GSE136825",
  "CRSwNP_IT_vs_Control_IT",
  "Control_IT",
  "CRSwNP_IT"
)
run_edger_unpaired(
  counts136825,
  meta136825$group,
  "GSE136825",
  "CRSwNP_NP_vs_Control_IT",
  "Control_IT",
  "CRSwNP_NP"
)
run_edger_unpaired(
  counts136825,
  meta136825$group,
  "GSE136825",
  "CRSwNP_NP_vs_CRSwNP_IT",
  "CRSwNP_IT",
  "CRSwNP_NP"
)

qc_rows[[length(qc_rows) + 1L]] <- data.table(
  dataset = "GSE136825",
  platform = "Illumina_HiSeq4000_raw_gene_counts_TMM_edgeR",
  n_samples = ncol(counts136825),
  n_genes_testable_before_contrast_filter = nrow(counts136825),
  sample_groups = paste(
    paste(names(table(meta136825$group)), as.integer(table(meta136825$group)), sep = "="),
    collapse = ";"
  )
)

# GSE179265: raw gene counts with explicit processed-matrix sample labels.
raw179265 <- fread(
  file.path(input_dir, "GSE179265_readcount_genename.txt.gz")
)
count_columns179265 <- c(
  paste0("Control", 1:7),
  paste0("Jpn_NP_", 1:9),
  paste0("US_NP_", 1:8)
)
if (!all(c(count_columns179265, "Gene_name") %in% names(raw179265))) {
  stop("GSE179265 count or gene-symbol columns were not identified")
}
counts179265 <- as.matrix(raw179265[, ..count_columns179265])
symbols179265 <- as.character(raw179265$Gene_name)
counts179265 <- collapse_counts_by_symbol(counts179265, symbols179265)
groups179265 <- fifelse(
  grepl("^Control", colnames(counts179265)),
  "Control_UT",
  "CRSwNP_NP"
)

dge179265_all <- DGEList(counts = counts179265)
dge179265_all <- calcNormFactors(dge179265_all)
logcpm179265 <- cpm(dge179265_all, log = TRUE, prior.count = 0.5)
add_sample_expression(
  logcpm179265,
  "GSE179265",
  colnames(counts179265),
  groups179265
)
run_edger_unpaired(
  counts179265,
  groups179265,
  "GSE179265",
  "CRSwNP_NP_all_vs_Control_UT",
  "Control_UT",
  "CRSwNP_NP"
)

qc_rows[[length(qc_rows) + 1L]] <- data.table(
  dataset = "GSE179265",
  platform = "Illumina_NovaSeq6000_raw_gene_counts_TMM_edgeR",
  n_samples = ncol(counts179265),
  n_genes_testable_before_contrast_filter = nrow(counts179265),
  sample_groups = paste(
    paste(names(table(groups179265)), as.integer(table(groups179265)), sep = "="),
    collapse = ";"
  )
)

all_gene_table <- rbindlist(all_gene_results, use.names = TRUE, fill = TRUE)
candidate_table <- rbindlist(candidate_results, use.names = TRUE, fill = TRUE)
candidate_table <- merge(
  candidate_table,
  contrast_registry[
    ,
    .(
      dataset,
      contrast,
      same_anatomical_site,
      paired_design,
      evidence_role,
      interpretation_boundary
    )
  ],
  by = c("dataset", "contrast"),
  all.x = TRUE,
  sort = FALSE
)
candidate_table[
  !is.na(p_value),
  q_value_bh_frozen_4_gene_x_9_contrast_family :=
    p.adjust(p_value, method = "BH")
]
candidate_table[
  ,
  nominal_p_lt_0_05 := !is.na(p_value) & p_value < 0.05
]
candidate_table[
  ,
  frozen_family_fdr_lt_0_05 :=
    !is.na(q_value_bh_frozen_4_gene_x_9_contrast_family) &
      q_value_bh_frozen_4_gene_x_9_contrast_family < 0.05
]
setorder(candidate_table, dataset, contrast, gene)

fwrite(
  all_gene_table,
  file.path(result_dir, "nasal_bulk_all_gene_differential_expression.tsv.gz"),
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)
fwrite(
  candidate_table,
  file.path(result_dir, "nasal_bulk_frozen_candidate_tests.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
fwrite(
  rbindlist(sample_expression_results, use.names = TRUE),
  file.path(result_dir, "nasal_bulk_candidate_sample_expression.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)
qc_table <- rbindlist(qc_rows, use.names = TRUE)
fwrite(
  qc_table,
  file.path(result_dir, "nasal_bulk_analysis_qc.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

summary_table <- candidate_table[
  ,
  .(
    n_candidate_tests = .N,
    n_tested = sum(test_status == "TESTED"),
    n_nominal = sum(nominal_p_lt_0_05),
    n_frozen_family_fdr = sum(frozen_family_fdr_lt_0_05),
    min_p_value = if (all(is.na(p_value))) NA_real_ else min(p_value, na.rm = TRUE),
    min_frozen_family_q = if (
      all(is.na(q_value_bh_frozen_4_gene_x_9_contrast_family))
    ) {
      NA_real_
    } else {
      min(q_value_bh_frozen_4_gene_x_9_contrast_family, na.rm = TRUE)
    }
  ),
  by = .(
    dataset,
    contrast,
    same_anatomical_site,
    paired_design,
    evidence_role
  )
]
fwrite(
  summary_table,
  file.path(result_dir, "nasal_bulk_candidate_test_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

qc_json <- list(
  generated_utc = format(
    Sys.time(),
    tz = "UTC",
    usetz = TRUE
  ),
  project_root = project_root,
  frozen_candidate_genes = candidate_genes,
  multiplicity_family = paste(
    "All numeric targeted tests among four genetically nominated genes",
    "across nine prespecified contrasts; BH correction applied once"
  ),
  datasets = qc_table,
  n_prespecified_contrasts = nrow(contrast_registry),
  n_candidate_rows = nrow(candidate_table),
  n_candidate_numeric_tests = sum(!is.na(candidate_table$p_value)),
  n_candidate_fdr_significant = sum(
    candidate_table$frozen_family_fdr_lt_0_05
  ),
  n_all_gene_rows = nrow(all_gene_table),
  interpretation = list(
    same_site_primary = paste(
      "Same-anatomical-site comparisons are eligible for primary",
      "transcriptomic validation"
    ),
    site_confounded_secondary = paste(
      "Polyp-versus-control comparisons across anatomical sites are",
      "directional replication only"
    ),
    causal_boundary = paste(
      "Expression differences cannot establish mediation or causality",
      "for the genetic sharing signal"
    )
  )
)
write_json(
  qc_json,
  file.path(result_dir, "nasal_bulk_analysis_qc.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  na = "string"
)

cat(
  "Nasal bulk analysis complete:",
  nrow(all_gene_table), "all-gene rows;",
  nrow(candidate_table), "candidate rows;",
  sum(candidate_table$frozen_family_fdr_lt_0_05),
  "frozen-family FDR-significant candidate tests\n"
)
