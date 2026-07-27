#!/usr/bin/env Rscript

# Genome-wide pair-specific LAVA analysis for the bounded IBD/CD/UC x
# broad-CRS/CRSwNP matrix. The script intentionally processes each cross-organ
# pair separately so SNP overlap is not reduced by unrelated phenotypes.

options(stringsAsFactors = FALSE, warn = 1)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) {
  stop("Unable to determine script path from Rscript arguments.")
}
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/")
project_root <- normalizePath(file.path(dirname(script_path), ".."),
                              winslash = "/", mustWork = TRUE)

parse_args <- function(x) {
  out <- list()
  i <- 1L
  while (i <= length(x)) {
    key <- x[[i]]
    if (!startsWith(key, "--")) stop("Unexpected argument: ", key)
    key <- sub("^--", "", key)
    if (i == length(x) || startsWith(x[[i + 1L]], "--")) {
      out[[key]] <- TRUE
      i <- i + 1L
    } else {
      out[[key]] <- x[[i + 1L]]
      i <- i + 2L
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
pair_id <- args[["pair-id"]]
if (is.null(pair_id) || !nzchar(pair_id)) {
  stop("Required argument: --pair-id <pair_id>")
}

ref_prefix <- args[["ref-prefix"]]
if (is.null(ref_prefix)) {
  ref_prefix <- file.path(
    project_root, "data", "reference", "lava_ukb_v1.1", "lava-ukb-v1.1"
  )
}
ref_prefix <- normalizePath(ref_prefix, winslash = "/", mustWork = FALSE)

local_r_lib <- file.path(project_root, "software", "Rlib")
.libPaths(c(local_r_lib, .libPaths()))
suppressPackageStartupMessages(library(LAVA))

lava_version <- as.character(utils::packageVersion("LAVA"))
if (utils::compareVersion(lava_version, "0.1.5") < 0L) {
  stop("LAVA >=0.1.5 is required for the UKB v1.1 binary LD reference; found ",
       lava_version)
}

input_info_file <- file.path(
  project_root, "data", "processed", "lava", "lava_input_info.tsv"
)
pair_file <- file.path(
  project_root, "data", "processed", "lava", "lava_core_pairs.tsv"
)
sumstats_dir <- file.path(
  project_root, "data", "processed", "lava", "sumstats"
)
locus_file <- file.path(
  project_root, "software", "LAVA", "support_data",
  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"
)
out_dir <- file.path(project_root, "results", "lava")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (p in c(input_info_file, pair_file, locus_file, sumstats_dir)) {
  if (!file.exists(p)) stop("Missing required input: ", p)
}

pairs <- utils::read.delim(pair_file, check.names = FALSE)
pair_row <- pairs[pairs$pair_id == pair_id, , drop = FALSE]
if (nrow(pair_row) != 1L) {
  stop("Pair ID must match exactly one registry row: ", pair_id)
}
phenos <- c(pair_row$phenotype_1[[1]], pair_row$phenotype_2[[1]])

expected_ref <- unlist(lapply(
  1:22,
  function(chr) paste0(ref_prefix, "_chr", chr, c(".info", ".bcor"))
))
if (!all(file.exists(expected_ref))) {
  missing <- expected_ref[!file.exists(expected_ref)]
  stop(
    "UKB v1.1 reference is incomplete. Missing ",
    length(missing), " files; first missing: ", missing[[1]]
  )
}

loci <- LAVA::read.loci(locus_file)
n_loci <- nrow(loci)
if (n_loci < 2000L) stop("Unexpectedly small standard-locus file.")

prefix <- file.path(out_dir, pair_id)
checkpoint_file <- paste0(prefix, ".checkpoint.rds")
univ_file <- paste0(prefix, ".univ.tsv")
registry_file <- paste0(prefix, ".locus_registry.tsv")
bivar_file <- paste0(prefix, ".bivar.tsv")
failure_file <- paste0(prefix, ".failures.tsv")
metadata_file <- paste0(prefix, ".metadata.tsv")

config_key <- paste(
  pair_id,
  paste(phenos, collapse = ";"),
  normalizePath(input_info_file, winslash = "/"),
  normalizePath(locus_file, winslash = "/"),
  ref_prefix,
  lava_version,
  "univ_nominal=0.05",
  "univ_strict=1e-4",
  sep = "|"
)

started_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
message("Preparing LAVA input for ", pair_id, " (", paste(phenos, collapse = " vs "), ")")
input <- LAVA::process.input(
  input.info.file = input_info_file,
  sample.overlap.file = NULL,
  ref.prefix = ref_prefix,
  phenos = phenos,
  input.dir = sumstats_dir
)

state <- list(
  config_key = config_key,
  last_i = 0L,
  univ = list(),
  registry = list(),
  bivar = list(),
  failures = list()
)
if (file.exists(checkpoint_file)) {
  saved <- readRDS(checkpoint_file)
  if (!identical(saved$config_key, config_key)) {
    stop("Checkpoint configuration does not match this run: ", checkpoint_file)
  }
  state <- saved
  message("Resuming after locus ", state$last_i, " of ", n_loci)
}

safe_bind <- function(x) {
  if (length(x) == 0L) return(data.frame())
  data.table::rbindlist(x, fill = TRUE, use.names = TRUE)
}

checkpoint <- function() {
  temp <- paste0(checkpoint_file, ".tmp")
  saveRDS(state, temp, compress = TRUE)
  if (file.exists(checkpoint_file)) {
    ok <- file.remove(checkpoint_file)
    if (!ok) stop("Could not replace checkpoint: ", checkpoint_file)
  }
  if (!file.rename(temp, checkpoint_file)) {
    stop("Could not atomically save checkpoint: ", checkpoint_file)
  }
}

atomic_tsv <- function(x, path) {
  temp <- paste0(path, ".tmp")
  data.table::fwrite(x, temp, sep = "\t", quote = FALSE, na = "NA")
  if (file.exists(path)) {
    ok <- file.remove(path)
    if (!ok) stop("Could not replace output: ", path)
  }
  if (!file.rename(temp, path)) stop("Could not finalize output: ", path)
}

start_i <- state$last_i + 1L
if (start_i <= n_loci) {
  for (i in seq.int(start_i, n_loci)) {
    loc_def <- loci[i, , drop = FALSE]
    captured <- character()
    warnings_seen <- character()
    error_seen <- NA_character_

    locus <- tryCatch(
      withCallingHandlers(
        {
          captured <- utils::capture.output(
            value <- LAVA::process.locus(loc_def, input),
            type = "output"
          )
          value
        },
        warning = function(w) {
          warnings_seen <<- c(warnings_seen, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        error_seen <<- conditionMessage(e)
        NULL
      }
    )

    loc_base <- data.frame(
      pair_id = pair_id,
      locus = loc_def$LOC,
      chr = loc_def$CHR,
      start = loc_def$START,
      stop = loc_def$STOP,
      stringsAsFactors = FALSE
    )

    if (is.null(locus)) {
      detail <- paste(
        c(error_seen[!is.na(error_seen)], warnings_seen, captured),
        collapse = " | "
      )
      state$registry[[i]] <- cbind(
        loc_base,
        process_status = "process_locus_null",
        n_snps = NA_integer_,
        n_pcs = NA_integer_,
        p_phenotype_1 = NA_real_,
        p_phenotype_2 = NA_real_,
        eligible_nominal = FALSE,
        eligible_strict_1e4 = FALSE,
        bivar_attempted = FALSE
      )
      state$failures[[length(state$failures) + 1L]] <- cbind(
        loc_base,
        stage = "process_locus",
        detail = ifelse(nzchar(detail), detail, "LAVA returned NULL")
      )
    } else {
      loc_info <- cbind(
        loc_base,
        n_snps = locus$n.snps,
        n_pcs = locus$K
      )
      univ <- tryCatch(
        LAVA::run.univ(locus),
        error = function(e) {
          error_seen <<- conditionMessage(e)
          NULL
        }
      )

      if (is.null(univ)) {
        state$registry[[i]] <- cbind(
          loc_info,
          process_status = "univariate_failed",
          p_phenotype_1 = NA_real_,
          p_phenotype_2 = NA_real_,
          eligible_nominal = FALSE,
          eligible_strict_1e4 = FALSE,
          bivar_attempted = FALSE
        )
        state$failures[[length(state$failures) + 1L]] <- cbind(
          loc_base,
          stage = "run_univ",
          detail = error_seen
        )
      } else {
        state$univ[[i]] <- cbind(loc_info, univ)
        p1 <- univ$p[match(phenos[[1]], univ$phen)]
        p2 <- univ$p[match(phenos[[2]], univ$phen)]
        both_present <- length(p1) == 1L && length(p2) == 1L &&
          is.finite(p1) && is.finite(p2)
        eligible_nominal <- both_present && p1 < 0.05 && p2 < 0.05
        eligible_strict <- both_present && p1 < 1e-4 && p2 < 1e-4
        bivar_attempted <- FALSE
        status <- if (both_present) "processed" else "phenotype_dropped"

        if (eligible_nominal) {
          bivar_attempted <- TRUE
          bivar <- tryCatch(
            LAVA::run.bivar(
              locus,
              phenos = phenos,
              adap.thresh = c(1e-4, 1e-6),
              p.values = TRUE,
              CIs = TRUE
            ),
            error = function(e) {
              error_seen <<- conditionMessage(e)
              NULL
            }
          )
          bivar_valid <- (
            !is.null(bivar) &&
            nrow(bivar) == 1L &&
            is.finite(bivar$rho[[1]]) &&
            is.finite(bivar$p[[1]])
          )
          if (!bivar_valid) {
            status <- "bivariate_failed"
            state$failures[[length(state$failures) + 1L]] <- cbind(
              loc_base,
              stage = "run_bivar",
              detail = ifelse(
                !is.na(error_seen),
                error_seen,
                ifelse(
                  is.null(bivar) || nrow(bivar) != 1L,
                  "LAVA returned no single pairwise result",
                  "LAVA returned a non-finite rho or P value"
                )
              )
            )
          } else {
            state$bivar[[i]] <- cbind(
              loc_info,
              eligible_strict_1e4 = eligible_strict,
              bivar
            )
          }
        }

        state$registry[[i]] <- cbind(
          loc_info,
          process_status = status,
          p_phenotype_1 = ifelse(length(p1) == 1L, p1, NA_real_),
          p_phenotype_2 = ifelse(length(p2) == 1L, p2, NA_real_),
          eligible_nominal = eligible_nominal,
          eligible_strict_1e4 = eligible_strict,
          bivar_attempted = bivar_attempted
        )
      }
    }

    state$last_i <- i
    if (i %% 25L == 0L || i == n_loci) checkpoint()
    if (i %% 100L == 0L || i == n_loci) {
      message("Completed ", i, "/", n_loci, " loci for ", pair_id)
    }
  }
}

univ_out <- safe_bind(state$univ)
registry_out <- safe_bind(state$registry)
bivar_out <- safe_bind(state$bivar)
failure_out <- safe_bind(state$failures)

if (nrow(univ_out) == 0L) stop("No univariate LAVA output was generated.")
if (nrow(registry_out) != n_loci) {
  stop("Locus registry is incomplete: ", nrow(registry_out), "/", n_loci)
}

if (nrow(bivar_out) > 0L) {
  bivar_out$bh_q_all_attempted_placeholder <- NA_real_
  bivar_out$bonferroni_p_all_attempted_placeholder <- NA_real_
} else {
  bivar_out <- data.frame(
    pair_id = character(), locus = integer(), chr = integer(),
    start = integer(), stop = integer(), n_snps = integer(),
    n_pcs = integer(), eligible_strict_1e4 = logical(),
    phen1 = character(), phen2 = character(), rho = numeric(),
    rho.lower = numeric(), rho.upper = numeric(), r2 = numeric(),
    r2.lower = numeric(), r2.upper = numeric(), p = numeric(),
    bh_q_all_attempted_placeholder = numeric(),
    bonferroni_p_all_attempted_placeholder = numeric()
  )
}
if (nrow(failure_out) == 0L) {
  failure_out <- data.frame(
    pair_id = character(), locus = integer(), chr = integer(),
    start = integer(), stop = integer(), stage = character(),
    detail = character()
  )
}

atomic_tsv(univ_out, univ_file)
atomic_tsv(registry_out, registry_file)
atomic_tsv(bivar_out, bivar_file)
atomic_tsv(failure_out, failure_file)

metadata <- data.frame(
  key = c(
    "pair_id", "phenotype_1", "phenotype_2", "lava_version",
    "lava_repository_commit", "reference_prefix",
    "reference_description", "locus_file", "n_loci",
    "univariate_main_filter", "univariate_strict_sensitivity",
    "sample_overlap_file", "sample_overlap_assumption",
    "shared_analysis_snps", "processed_loci", "bivariate_attempts",
    "technical_failure_rows", "started_at", "completed_at"
  ),
  value = c(
    pair_id, phenos[[1]], phenos[[2]], lava_version,
    "4738b097bf929ec8af40225c196c57d46d3d8a22", ref_prefix,
    "UK Biobank v1.1; 100000 unrelated European-ancestry participants",
    normalizePath(locus_file, winslash = "/"), n_loci,
    "both phenotype local-h2 P<0.05",
    "both phenotype local-h2 P<1e-4",
    "NULL", pair_row$sample_overlap_assumption[[1]],
    length(input$analysis.snps), nrow(registry_out), nrow(bivar_out),
    nrow(failure_out), started_at,
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  ),
  stringsAsFactors = FALSE
)
atomic_tsv(metadata, metadata_file)

message(
  "Completed ", pair_id, ": ", nrow(bivar_out),
  " nominal-filter bivariate tests; ", nrow(failure_out),
  " technical failure rows."
)
