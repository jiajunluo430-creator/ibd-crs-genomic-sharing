#!/usr/bin/env Rscript

project_root <- normalizePath(
  "F:/DATA/TCGA_SC_ST_PROJECT/IBD_CRS_QDP",
  winslash = "/",
  mustWork = TRUE
)
if (grepl("^D:/", project_root, ignore.case = TRUE)) {
  stop("Refusing to write outside the frozen F-drive project root")
}

project_library <- file.path(project_root, "R", "library")
dir.create(project_library, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(project_library, .libPaths()))

required_packages <- c("coloc", "data.table", "R.utils")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    lib = project_library,
    repos = "https://cloud.r-project.org",
    dependencies = c("Depends", "Imports", "LinkingTo"),
    type = "binary"
  )
}

suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

results_dir <- file.path(project_root, "results")
python_results <- fread(
  file.path(results_dir, "local_coloc_results.tsv"),
  sep = "\t",
  na.strings = c("", "NA")
)
prior_grid <- fread(
  file.path(results_dir, "local_coloc_prior_sensitivity.tsv"),
  sep = "\t"
)
manifest <- fread(
  file.path(project_root, "config", "harmonization_manifest.tsv"),
  sep = "\t"
)

grid_summary <- prior_grid[
  ,
  .(
    grid_strong = sum(as.logical(strong_screen)),
    grid_total = .N,
    min_grid_pp4 = min(PP.H4.abf),
    min_grid_conditional = min(PP4_over_PP3_plus_PP4)
  ),
  by = .(pair_id, region_id)
]
robust <- merge(
  python_results,
  grid_summary,
  by = c("pair_id", "region_id"),
  all.x = TRUE
)[
  classification == "STRONG_SINGLE_CAUSAL_COLOC_SCREEN" &
    grid_strong == 9 &
    grid_total == 9 &
    min_p_trait1 < 1e-5 &
    min_p_trait2 < 1e-5 &
    top_shared_direction_concordant == TRUE &
    overlaps_FUT2_plus_1Mb == FALSE
]
if (nrow(robust) == 0) {
  stop("No robust Python screens were available for independent validation")
}

pair_manifest <- fread(
  file.path(project_root, "config", "rg_pair_manifest.tsv"),
  sep = "\t"
)
robust <- merge(
  robust,
  pair_manifest[, .(pair_id, trait1_id, trait2_id)],
  by = "pair_id",
  all.x = TRUE
)

dataset_meta <- setNames(
  lapply(seq_len(nrow(manifest)), function(index) {
    list(
      n_cases = as.numeric(manifest$n_cases[index]),
      n_total = as.numeric(manifest$n_total[index])
    )
  }),
  manifest$dataset_id
)

cache <- new.env(parent = emptyenv())
read_locus <- function(dataset_id) {
  if (exists(dataset_id, envir = cache, inherits = FALSE)) {
    return(get(dataset_id, envir = cache, inherits = FALSE))
  }
  path <- file.path(
    project_root,
    "data",
    "processed",
    "locus",
    paste0(dataset_id, ".locus.tsv.gz")
  )
  if (!file.exists(path)) {
    stop("Missing locus table: ", path)
  }
  table <- fread(
    path,
    sep = "\t",
    select = c("CHR", "BP", "SNP", "A1", "A2", "BETA", "SE")
  )
  assign(dataset_id, table, envir = cache)
  table
}

complement <- c(A = "T", T = "A", C = "G", G = "C")
allele_orientation <- function(a1_left, a2_left, a1_right, a2_right) {
  same <- a1_left == a1_right & a2_left == a2_right
  swapped <- a1_left == a2_right & a2_left == a1_right
  comp_same <- complement[a1_left] == a1_right &
    complement[a2_left] == a2_right
  comp_swapped <- complement[a1_left] == a2_right &
    complement[a2_left] == a1_right
  orientation <- integer(length(a1_left))
  orientation[same | comp_same] <- 1L
  orientation[swapped | comp_swapped] <- -1L
  orientation
}

validation_rows <- vector("list", nrow(robust))
for (index in seq_len(nrow(robust))) {
  record <- robust[index]
  left <- read_locus(record$trait1_id)
  right <- read_locus(record$trait2_id)
  left_region <- left[
    CHR == record$chrom & BP >= record$start & BP <= record$end
  ]
  right_region <- right[
    CHR == record$chrom & BP >= record$start & BP <= record$end
  ]
  common <- merge(
    left_region,
    right_region,
    by = "SNP",
    suffixes = c("_1", "_2")
  )
  orientation <- allele_orientation(
    common$A1_1,
    common$A2_1,
    common$A1_2,
    common$A2_2
  )
  common <- common[orientation != 0]
  orientation <- orientation[orientation != 0]
  common[, BETA_2_ALIGNED := BETA_2 * orientation]

  meta1 <- dataset_meta[[record$trait1_id]]
  meta2 <- dataset_meta[[record$trait2_id]]
  fit <- coloc.abf(
    dataset1 = list(
      beta = common$BETA_1,
      varbeta = common$SE_1^2,
      snp = common$SNP,
      type = "cc",
      s = meta1$n_cases / meta1$n_total,
      N = meta1$n_total
    ),
    dataset2 = list(
      beta = common$BETA_2_ALIGNED,
      varbeta = common$SE_2^2,
      snp = common$SNP,
      type = "cc",
      s = meta2$n_cases / meta2$n_total,
      N = meta2$n_total
    ),
    p1 = 1e-4,
    p2 = 1e-4,
    p12 = 1e-5
  )
  r_pp4 <- unname(fit$summary[["PP.H4.abf"]])
  r_pp3 <- unname(fit$summary[["PP.H3.abf"]])
  difference <- abs(r_pp4 - record$PP.H4.abf)
  validation_rows[[index]] <- data.table(
    pair_id = record$pair_id,
    region_id = record$region_id,
    chrom = record$chrom,
    start = record$start,
    end = record$end,
    n_common_snps = nrow(common),
    python_PP.H3.abf = record$PP.H3.abf,
    r_coloc_PP.H3.abf = r_pp3,
    python_PP.H4.abf = record$PP.H4.abf,
    r_coloc_PP.H4.abf = r_pp4,
    absolute_PP4_difference = difference,
    validation_tolerance = 1e-6,
    numeric_match = difference < 1e-6,
    r_coloc_version = as.character(packageVersion("coloc")),
    r_version = R.version.string
  )
}

validation <- rbindlist(validation_rows)
output <- file.path(results_dir, "coloc_r_validation.tsv")
fwrite(validation, output, sep = "\t", quote = FALSE, na = "NA")

summary_path <- file.path(results_dir, "coloc_r_validation_summary.json")
summary_payload <- list(
  generated_at_utc = format(
    as.POSIXct(Sys.time(), tz = "UTC"),
    "%Y-%m-%dT%H:%M:%SZ"
  ),
  n_robust_regions_validated = nrow(validation),
  n_numeric_matches_tolerance_1e_6 = sum(validation$numeric_match),
  maximum_absolute_PP4_difference = max(validation$absolute_PP4_difference),
  coloc_version = as.character(packageVersion("coloc")),
  interpretation = paste(
    "Verified numeric cross-check of the Python ABF implementation against",
    "the standard R coloc.abf function. This does not remove the single-causal",
    "variant assumption or provide LD-aware fine-mapping."
  )
)
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  install.packages(
    "jsonlite",
    lib = project_library,
    repos = "https://cloud.r-project.org",
    type = "binary"
  )
}
jsonlite::write_json(
  summary_payload,
  summary_path,
  auto_unbox = TRUE,
  pretty = TRUE
)

cat("WROTE", output, "\n")
cat("WROTE", summary_path, "\n")
print(validation)
if (!all(validation$numeric_match)) {
  stop("R coloc validation did not match the Python implementation within tolerance")
}
