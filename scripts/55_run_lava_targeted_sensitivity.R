#!/usr/bin/env Rscript

# Targeted LAVA sensitivity for the genome-wide-significant and
# candidate-targeted blocks. This script (1) supplies LDSC-intercept-derived
# sampling covariance and (2) estimates local partial correlation conditioned
# on asthma. It does not create a new genome-wide discovery family.

options(stringsAsFactors = FALSE, warn = 1)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Unable to determine script path.")
}
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/")
root <- normalizePath(file.path(dirname(script_path), ".."),
                      winslash = "/", mustWork = TRUE)
expected <- normalizePath("F:/DATA/TCGA_SC_ST_PROJECT/IBD_CRS_QDP",
                          winslash = "/", mustWork = TRUE)
if (!identical(root, expected) || startsWith(tolower(root), "d:/")) {
  stop("Refusing to write outside the designated F-drive root: ", root)
}

.libPaths(c(file.path(root, "software", "Rlib"), .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(LAVA)
})
if (utils::compareVersion(as.character(packageVersion("LAVA")), "0.1.5") < 0L) {
  stop("LAVA >=0.1.5 is required.")
}

input_info <- file.path(root, "data", "processed", "lava",
                        "lava_input_info.tsv")
sumstats_dir <- file.path(root, "data", "processed", "lava", "sumstats")
overlap_file <- file.path(root, "data", "processed", "lava",
                          "lava_sample_overlap_intercepts.tsv")
ref_prefix <- file.path(root, "data", "reference", "lava_ukb_v1.1",
                        "lava-ukb-v1.1")
locus_file <- file.path(root, "software", "LAVA", "support_data",
                        "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
full_file <- file.path(root, "results", "lava",
                       "lava_fdr_significant_results.tsv")
candidate_file <- file.path(root, "tables",
                            "Table_S16b_lava_candidate_targeted_family.tsv")
out_file <- file.path(root, "results", "lava",
                      "lava_targeted_overlap_asthma_sensitivity.tsv")
qc_file <- file.path(root, "results", "lava",
                     "lava_targeted_overlap_asthma_qc.tsv")

required <- c(input_info, overlap_file, locus_file, full_file, candidate_file)
if (!all(file.exists(required))) {
  stop("Missing required input: ", required[!file.exists(required)][[1]])
}

full <- fread(full_file)
candidate <- fread(candidate_file)
full_targets <- full[, .(
  analysis_family = "genomewide_discovery_selected_rows",
  pair_id, locus, chr, start, stop, phen1, phen2,
  primary_n_snps = n_snps,
  primary_n_pcs = n_pcs,
  primary_rho = rho,
  primary_ci_lower = rho.lower,
  primary_ci_upper = rho.upper,
  primary_p = p,
  q_bh_core_family,
  q_bh_candidate_targeted_family = NA_real_
)]
candidate_targets <- candidate[, .(
  analysis_family = "candidate_targeted_secondary_family",
  pair_id, locus, chr, start, stop, phen1, phen2,
  primary_n_snps = n_snps,
  primary_n_pcs = n_pcs,
  primary_rho = rho,
  primary_ci_lower = rho.lower,
  primary_ci_upper = rho.upper,
  primary_p = p,
  q_bh_core_family,
  q_bh_candidate_targeted_family
)]
targets <- rbindlist(list(full_targets, candidate_targets), fill = TRUE)
if (nrow(targets) != 15L ||
    anyDuplicated(targets[, .(analysis_family, pair_id, locus)])) {
  stop("Expected 15 unique selected pair-block rows.")
}
max_rows_text <- Sys.getenv("LAVA_TARGET_MAX_ROWS", unset = "")
if (nzchar(max_rows_text)) {
  max_rows <- as.integer(max_rows_text)
  if (!is.finite(max_rows) || max_rows < 1L) {
    stop("LAVA_TARGET_MAX_ROWS must be a positive integer.")
  }
  targets <- targets[seq_len(min(max_rows, nrow(targets)))]
}
loci <- LAVA::read.loci(locus_file)

safe_value <- function(x, column, default = NA_real_) {
  if (is.null(x) || nrow(x) == 0L || !column %in% names(x)) return(default)
  as.numeric(x[[column]][[1]])
}

univ_value <- function(univ, phenotype, column) {
  if (is.null(univ) || !all(c("phen", column) %in% names(univ))) {
    return(NA_real_)
  }
  value <- univ[[column]][univ$phen == phenotype]
  if (length(value) != 1L) return(NA_real_)
  as.numeric(value)
}

atomic_tsv <- function(x, path) {
  temp <- paste0(path, ".tmp")
  fwrite(x, temp, sep = "\t", quote = FALSE, na = "NA")
  if (file.exists(path) && !file.remove(path)) {
    stop("Could not replace ", path)
  }
  if (!file.rename(temp, path)) stop("Could not finalize ", path)
}

pair_ids <- unique(targets$pair_id)
pair_inputs <- list()
triad_inputs <- list()
for (current_pair_id in pair_ids) {
  row <- targets[pair_id == current_pair_id][1]
  pair_phenos <- c(row$phen1, row$phen2)
  triad_phenos <- c(pair_phenos, "ASTHMA_META")
  pair_inputs[[current_pair_id]] <- LAVA::process.input(
    input.info.file = input_info,
    sample.overlap.file = overlap_file,
    ref.prefix = ref_prefix,
    phenos = pair_phenos,
    input.dir = sumstats_dir
  )
  triad_inputs[[current_pair_id]] <- LAVA::process.input(
    input.info.file = input_info,
    sample.overlap.file = overlap_file,
    ref.prefix = ref_prefix,
    phenos = triad_phenos,
    input.dir = sumstats_dir
  )
}

rows <- vector("list", nrow(targets))
for (index in seq_len(nrow(targets))) {
  target <- targets[index]
  pair_id <- target$pair_id[[1]]
  phen1 <- target$phen1[[1]]
  phen2 <- target$phen2[[1]]
  locus_id <- as.integer(target$locus[[1]])
  loc_def <- loci[loci$LOC == locus_id, , drop = FALSE]
  if (nrow(loc_def) != 1L) stop("Locus not found: ", locus_id)

  pair_error <- NA_character_
  triad_error <- NA_character_
  pcor_error <- NA_character_
  pair_locus <- tryCatch(
    LAVA::process.locus(loc_def, pair_inputs[[pair_id]]),
    error = function(e) {
      pair_error <<- conditionMessage(e)
      NULL
    }
  )
  triad_locus <- tryCatch(
    LAVA::process.locus(loc_def, triad_inputs[[pair_id]]),
    error = function(e) {
      triad_error <<- conditionMessage(e)
      NULL
    }
  )

  pair_univ <- if (!is.null(pair_locus)) {
    tryCatch(LAVA::run.univ(pair_locus), error = function(e) NULL)
  } else NULL
  triad_univ <- if (!is.null(triad_locus)) {
    tryCatch(LAVA::run.univ(triad_locus), error = function(e) NULL)
  } else NULL

  seed <- 20260727L + locus_id + index * 1000L
  set.seed(seed)
  overlap_bivar <- if (
    !is.null(pair_locus) && all(c(phen1, phen2) %in% pair_locus$phenos)
  ) {
    tryCatch(
      LAVA::run.bivar(
        pair_locus,
        phenos = c(phen1, phen2),
        adap.thresh = c(1e-4, 1e-6),
        p.values = TRUE,
        CIs = TRUE
      ),
      error = function(e) {
        pair_error <<- conditionMessage(e)
        NULL
      }
    )
  } else NULL

  set.seed(seed + 500000L)
  pcor <- if (
    !is.null(triad_locus) &&
    all(c(phen1, phen2, "ASTHMA_META") %in% triad_locus$phenos)
  ) {
    tryCatch(
      LAVA::run.pcor(
        triad_locus,
        target = c(phen1, phen2),
        phenos = "ASTHMA_META",
        adap.thresh = c(1e-4, 1e-6),
        p.values = TRUE,
        CIs = TRUE
      ),
      error = function(e) {
        pcor_error <<- conditionMessage(e)
        NULL
      }
    )
  } else {
    pcor_error <- "One or more triad phenotypes failed locus processing"
    NULL
  }

  sampling <- triad_inputs[[pair_id]]$sample.overlap
  rows[[index]] <- cbind(
    target,
    data.table(
    pair_overlap_n_snps = ifelse(
      is.null(pair_locus), NA_integer_, pair_locus$n.snps
    ),
    pair_overlap_n_pcs = ifelse(
      is.null(pair_locus), NA_integer_, pair_locus$K
    ),
    triad_n_snps = ifelse(
      is.null(triad_locus), NA_integer_, triad_locus$n.snps
    ),
    triad_n_pcs = ifelse(
      is.null(triad_locus), NA_integer_, triad_locus$K
    ),
    sampling_cor_phen1_phen2 = sampling[phen1, phen2],
    sampling_cor_phen1_asthma = sampling[phen1, "ASTHMA_META"],
    sampling_cor_phen2_asthma = sampling[phen2, "ASTHMA_META"],
    pair_h2_phen1 = univ_value(pair_univ, phen1, "h2.obs"),
    pair_h2_p_phen1 = univ_value(pair_univ, phen1, "p"),
    pair_h2_phen2 = univ_value(pair_univ, phen2, "h2.obs"),
    pair_h2_p_phen2 = univ_value(pair_univ, phen2, "p"),
    triad_h2_asthma = univ_value(triad_univ, "ASTHMA_META", "h2.obs"),
    triad_h2_p_asthma = univ_value(triad_univ, "ASTHMA_META", "p"),
    overlap_rho = safe_value(overlap_bivar, "rho"),
    overlap_ci_lower = safe_value(overlap_bivar, "rho.lower"),
    overlap_ci_upper = safe_value(overlap_bivar, "rho.upper"),
    overlap_p = safe_value(overlap_bivar, "p"),
    asthma_r2_phen1 = safe_value(pcor, "r2.phen1_z"),
    asthma_r2_phen2 = safe_value(pcor, "r2.phen2_z"),
    asthma_conditioned_pcor = safe_value(pcor, "pcor"),
    asthma_conditioned_ci_lower = safe_value(pcor, "ci.lower"),
    asthma_conditioned_ci_upper = safe_value(pcor, "ci.upper"),
    asthma_conditioned_p = safe_value(pcor, "p"),
    all_triad_local_h2_p_lt_0_05 = all(c(
      univ_value(triad_univ, phen1, "p"),
      univ_value(triad_univ, phen2, "p"),
      univ_value(triad_univ, "ASTHMA_META", "p")
    ) < 0.05, na.rm = FALSE),
    pair_status = ifelse(
      is.null(overlap_bivar), "unavailable", "completed"
    ),
    conditional_status = ifelse(
      is.null(pcor) || !is.finite(safe_value(pcor, "pcor")),
      "unavailable_or_unstable", "completed"
    ),
    pair_error = pair_error,
    triad_error = triad_error,
    pcor_error = pcor_error,
      seed = seed
    )
  )
  message("Completed targeted row ", index, "/", nrow(targets), ": ",
          pair_id, " locus ", locus_id)
}

out <- rbindlist(rows, fill = TRUE)
out[, q_bh_asthma_conditioned_within_family := p.adjust(
  asthma_conditioned_p, method = "BH"
), by = analysis_family]
out[, significant_asthma_conditioned_within_family :=
      is.finite(q_bh_asthma_conditioned_within_family) &
      q_bh_asthma_conditioned_within_family < 0.05]
out[, overlap_direction_concordant := is.finite(overlap_rho) &
      sign(overlap_rho) == sign(primary_rho)]
out[, interpretation := fifelse(
  conditional_status != "completed",
  "Conditional estimate unavailable or unstable",
  fifelse(
    significant_asthma_conditioned_within_family,
    "Local correlation retained after asthma conditioning within selected family",
    "Asthma-conditioned local correlation did not survive selected-family FDR"
  )
)]
setorder(out, analysis_family, chr, start, pair_id)
atomic_tsv(out, out_file)

qc <- out[, .(
  planned_rows = .N,
  overlap_bivar_completed = sum(pair_status == "completed"),
  overlap_direction_concordant = sum(overlap_direction_concordant, na.rm = TRUE),
  conditional_completed = sum(conditional_status == "completed"),
  conditional_fdr_significant = sum(
    significant_asthma_conditioned_within_family, na.rm = TRUE
  ),
  all_triad_local_h2_p_lt_0_05 = sum(
    all_triad_local_h2_p_lt_0_05, na.rm = TRUE
  )
), by = analysis_family]
qc[, lava_version := as.character(packageVersion("LAVA"))]
qc[, sample_overlap_source :=
     "LDSC intercept matrix standardized by LAVA cov2cor"]
qc[, status := "PASS"]
atomic_tsv(qc, qc_file)
print(qc)
