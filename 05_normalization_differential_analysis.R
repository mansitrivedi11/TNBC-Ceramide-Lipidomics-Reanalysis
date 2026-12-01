# Normalization and differential analysis
# Project: CERS2–TNBC lipidomics
# Dataset: MetaboLights MTBLS13377
#
# Compares fresh and cryopreserved TNBC samples using raw,
# median-normalized and QC-drift-corrected ceramide signals.
# Uses the provisional QC results from Script 04.

options(stringsAsFactors = FALSE)

result_dir <- "results/05_revised"
figure_dir <- "figures/05_revised"

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

manifest_file <- "results/input_file_manifest.csv"
if (!file.exists(manifest_file)) stop("Input manifest missing. Run Script 01 first.")

manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)

if (!all(c("dataset", "path") %in% names(manifest))) {
  stop("Unexpected columns in the input manifest.")
}

get_file <- function(dataset) {
  path <- manifest$path[!is.na(manifest$dataset) & manifest$dataset == dataset]
  if (length(path) != 1 || is.na(path) || !file.exists(path)) {
    stop("Missing input file: ", dataset)
  }
  path
}

read_maf <- function(path) {
  read.delim(path, check.names = FALSE, quote = "", na.strings = c("", "NA", "NaN"))
}

# Helpers 

positive_median <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) return(NA_real_)
  median(x)
}

blank_median <- function(x) {
  x <- x[is.finite(x) & x >= 0]
  if (!length(x)) return(NA_real_)
  median(x)
}

signal_cv <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (length(x) < 6 || mean(x) <= 0) return(NA_real_)
  100 * sd(x) / mean(x)
}

signal_to_blank <- function(signal, blank) {
  if (!is.finite(signal) || !is.finite(blank)) return(NA_real_)
  if (blank == 0) return(if (signal > 0) Inf else NA_real_)
  signal / blank
}

# Estimate linear drift from the later pooled QC injections

qc_slope <- function(signal, injection) {
  keep <- is.finite(signal) & signal > 0 & is.finite(injection)
  if (sum(keep) < 6) return(NA_real_)

  fit <- lm(log2(signal[keep]) ~ injection[keep])
  unname(coef(fit)[2])
}


# Estimate the cryopreservation effect for one feature
# Fresh is the reference group, so the coefficient is Cryo/Fresh.

fit_effect <- function(values, design, adjust_run = TRUE) {

  keep <- is.finite(values)

  empty <- c(
    log2fc = NA_real_, standard_error = NA_real_,
    p_value = NA_real_, ci_lower = NA_real_,
    ci_upper = NA_real_, n_samples = sum(keep)
  )

  if (sum(keep) < 12 || length(unique(design$group[keep])) < 2) return(empty)

  dat <- design[keep, , drop = FALSE]
  dat$signal <- values[keep]

  model_formula <- if (adjust_run) {
    signal ~ group + day + run_number
  } else {
    signal ~ group + day
  }

  fit <- tryCatch(lm(model_formula, data = dat), error = function(e) NULL)
  if (is.null(fit) || df.residual(fit) <= 0) return(empty)

  coefficients <- summary(fit)$coefficients
  if (!"groupCryo" %in% rownames(coefficients)) return(empty)

  beta <- coefficients["groupCryo", "Estimate"]
  se <- coefficients["groupCryo", "Std. Error"]
  p <- coefficients["groupCryo", "Pr(>|t|)"]

  if (!all(is.finite(c(beta, se, p)))) return(empty)

  critical <- qt(0.975, df.residual(fit))

  c(
    log2fc = beta,
    standard_error = se,
    p_value = p,
    ci_lower = beta - critical * se,
    ci_upper = beta + critical * se,
    n_samples = sum(keep)
  )
}

# Analyze positive and negative ionization modes separately

analyze_mode <- function(mode, dataset) {

  cat("\nAnalyzing", mode, "ion mode\n")

  qc_file <- file.path("results/qc", paste0(mode, "_ceramide_feature_qc.csv"))
  meta_file <- file.path("results/qc", paste0(mode, "_run_metadata.csv"))

  if (!all(file.exists(c(qc_file, meta_file)))) {
    stop("Script 04 results are missing for ", mode)
  }

  feature_qc <- read.csv(qc_file, stringsAsFactors = FALSE)
  meta <- read.csv(meta_file, stringsAsFactors = FALSE)
  maf <- read_maf(get_file(dataset))

  required_meta <- c("sample", "group", "day", "run_number")
  if (!all(required_meta %in% names(meta))) stop("Incomplete metadata for ", mode)
  if (anyDuplicated(meta$sample)) stop("Duplicate sample IDs in ", mode)
  if (!all(meta$sample %in% names(maf))) stop("Sample IDs do not match the MAF for ", mode)

  required_qc <- c("feature_id", "provisional_pass")
  if (!all(required_qc %in% names(feature_qc))) stop("Incomplete QC table for ", mode)

  if (!"metabolite_identification" %in% names(maf)) {
    stop("Lipid annotations are missing from the MAF.")
  }

  intensity <- as.matrix(maf[, meta$sample, drop = FALSE])
  suppressWarnings(storage.mode(intensity) <- "numeric")

  rownames(intensity) <- paste0(mode, "_feature_", seq_len(nrow(maf)))

  lipid_names <- trimws(as.character(maf$metabolite_identification))
  lipid_names[is.na(lipid_names)] <- ""

  is_ceramide <- grepl("^Cer([[:space:]]|\\()", lipid_names, ignore.case = TRUE)

  # Feature IDs must still refer to the same MAF rows as in Script 04.

  if (!identical(rownames(intensity)[is_ceramide], as.character(feature_qc$feature_id))) {
    stop("Ceramide feature IDs do not match Script 04.")
  }

  selected <- as.character(feature_qc$feature_id[
    !is.na(feature_qc$provisional_pass) & feature_qc$provisional_pass
  ])

  if (length(selected) < 2) stop("Too few ceramide features passed QC in ", mode)


  # Prepare the experimental design

  biological <- meta[meta$group %in% c("Fresh", "Cryo"), , drop = FALSE]
  biological$group <- factor(biological$group, levels = c("Fresh", "Cryo"))
  biological$day <- factor(biological$day, levels = c(2, 4, 7, 9))

  if (nrow(biological) != 28 || anyNA(biological$day)) {
    stop("Unexpected experimental design in ", mode)
  }

  day_counts <- table(biological$day, biological$group)
  print(day_counts)

  if (any(day_counts < 2)) stop("Insufficient samples in one or more day/group combinations.")
  if (anyNA(biological$run_number)) stop("Missing injection numbers in ", mode)

  bio_ids <- biological$sample

  qc_meta <- meta[meta$group == "QC", , drop = FALSE]

  # The first five QCs were conditioning injections.
  # Only the eight later QCs are used to estimate drift.

  later_qc <- qc_meta[!qc_meta$run_number %in% 6:10, , drop = FALSE]

  if (nrow(qc_meta) != 13 || nrow(later_qc) != 8) {
    stop("Unexpected pooled QC layout in ", mode)
  }

  blanks <- meta$sample[meta$group == "Blank"]
  if (length(blanks) != 6) stop("Unexpected blank count in ", mode)


  # Extract the provisionally passing ceramide features

  raw <- intensity[selected, bio_ids, drop = FALSE]

  if (any(!is.finite(raw) | raw <= 0)) {
    stop("Nonpositive signals found among QC-passing features. Check the processed matrix.")
  }

  raw_log <- log2(raw)


  # Sample-median normalization
  #
  # Reference features must be non-ceramides, detected in all
  # biological samples, and meet the QC CV and blank thresholds.
  # This is a sensitivity analysis: stable technical measurements
  # do not necessarily imply biological invariance.

  reference <- intensity[!is_ceramide, , drop = FALSE]

  reference_bio <- reference[, bio_ids, drop = FALSE]
  reference_qc <- reference[, later_qc$sample, drop = FALSE]
  reference_blank <- reference[, blanks, drop = FALSE]

  ref_available <- rowSums(is.finite(reference_bio) & reference_bio > 0) == length(bio_ids)
  ref_cv <- apply(reference_qc, 1, signal_cv)
  ref_signal <- apply(reference_bio, 1, positive_median)
  ref_blank <- apply(reference_blank, 1, blank_median)
  ref_ratio <- mapply(signal_to_blank, ref_signal, ref_blank)

  reference_pass <- ref_available & is.finite(ref_cv) & ref_cv <= 30 &
    !is.na(ref_ratio) & ref_ratio >= 3

  n_reference <- sum(reference_pass)

  cat("QC-screened non-ceramide reference features:", n_reference, "\n")

  median_log <- NULL
  sample_offsets <- rep(NA_real_, length(bio_ids))

  if (n_reference >= 100) {

    reference_log <- log2(reference_bio[reference_pass, , drop = FALSE])
    reference_medians <- apply(reference_log, 2, median)

    sample_offsets <- reference_medians - median(reference_medians)
    median_log <- sweep(raw_log, 2, sample_offsets, "-")

  } else {
    message("Median normalization skipped: fewer than 100 reference features.")
  }


  # Save the normalization factors for each biological sample

  normalizers <- data.frame(
    sample = bio_ids,
    group = as.character(biological$group),
    day = as.character(biological$day),
    run_number = biological$run_number,
    median_log2_offset = sample_offsets,
    scale_factor = 2^(-sample_offsets)
  )

  write.csv(
    normalizers,
    file.path(result_dir, paste0(mode, "_normalization_factors.csv")),
    row.names = FALSE
  )


  # Check whether normalization factors vary with preservation,
  # incubation day or injection order.

  if (all(is.finite(sample_offsets))) {

    offset_design <- biological
    offset_design$offset <- sample_offsets

    offset_model <- lm(offset ~ group + day + run_number, data = offset_design)
    offset_check <- data.frame(
      term = rownames(summary(offset_model)$coefficients),
      summary(offset_model)$coefficients,
      row.names = NULL
    )

    write.csv(
      offset_check,
      file.path(result_dir, paste0(mode, "_reference_offset_diagnostics.csv")),
      row.names = FALSE
    )
  }


  # Estimate feature-specific drift from the later QCs

  qc_selected <- intensity[selected, later_qc$sample, drop = FALSE]
  slopes <- apply(qc_selected, 1, qc_slope, injection = later_qc$run_number)

  anchor <- median(biological$run_number)
  correction_bio <- outer(slopes, biological$run_number - anchor)

  corrected_log <- raw_log - correction_bio
  rownames(corrected_log) <- selected
  colnames(corrected_log) <- bio_ids

  corrected_log[!is.finite(correction_bio)] <- NA_real_


  # Compare QC variability before and after correction.
  # These are in-sample diagnostics, not independent validation.

  qc_correction <- outer(slopes, later_qc$run_number - anchor)
  qc_after <- 2^(log2(qc_selected) - qc_correction)

  qc_cv_before <- apply(qc_selected, 1, signal_cv)
  qc_cv_after <- apply(qc_after, 1, signal_cv)

  cv_improved <- is.finite(qc_cv_before) & is.finite(qc_cv_after) &
    qc_cv_after < qc_cv_before

  run_span <- diff(range(biological$run_number))
  correction_span <- abs(slopes) * run_span

  qc_diagnostics <- data.frame(
    feature_id = selected,
    lipid = lipid_names[match(selected, rownames(intensity))],
    qc_slope_log2_per_run = slopes,
    correction_span_log2 = correction_span,
    large_correction = is.finite(correction_span) & correction_span > 2,
    qc_cv_before = qc_cv_before,
    qc_cv_after = qc_cv_after,
    qc_cv_improved = cv_improved
  )

  write.csv(
    qc_diagnostics,
    file.path(result_dir, paste0(mode, "_drift_diagnostics.csv")),
    row.names = FALSE
  )

  cat(
    "QC features with lower CV after correction:",
    sum(cv_improved, na.rm = TRUE), "of",
    sum(is.finite(qc_cv_before) & is.finite(qc_cv_after)), "\n"
  )

  cat(
    "Features with >2 log2 units correction span:",
    sum(qc_diagnostics$large_correction, na.rm = TRUE), "\n"
  )


  # Fit the three analysis models
  #
  # Raw and median-normalized signals are adjusted for run order.
  # QC-corrected signals are not adjusted for run order again.

  analyses <- list(raw = list(signal = raw_log, adjust_run = TRUE))

  if (!is.null(median_log)) {
    analyses$median <- list(signal = median_log, adjust_run = TRUE)
  }

  analyses$qc_drift <- list(signal = corrected_log, adjust_run = FALSE)

  effect_results <- list()

  for (method in names(analyses)) {

    current <- analyses[[method]]

    fits <- t(apply(
      current$signal, 1, fit_effect,
      design = biological,
      adjust_run = current$adjust_run
    ))

    fits <- as.data.frame(fits)

    result <- data.frame(
      feature_id = rownames(current$signal),
      ion_mode = mode,
      method = method,
      fits,
      stringsAsFactors = FALSE
    )

    result$lipid <- lipid_names[match(result$feature_id, rownames(intensity))]
    result$fold_change <- 2^result$log2fc
    result$ci_lower_ratio <- 2^result$ci_lower
    result$ci_upper_ratio <- 2^result$ci_upper

    result$fdr <- p.adjust(result$p_value, method = "BH")
    result$qc_correction_span_log2 <- correction_span[
      match(result$feature_id, selected)
    ]

    effect_results[[method]] <- result

    write.csv(
      result,
      file.path(result_dir, paste0(mode, "_", method, "_effects.csv")),
      row.names = FALSE
    )
  }

  # Compare the three estimates for each individual feature.

  comparison <- data.frame(
    feature_id = selected,
    lipid = lipid_names[match(selected, rownames(intensity))],
    stringsAsFactors = FALSE
  )

  for (method in names(effect_results)) {

    result <- effect_results[[method]]
    idx <- match(comparison$feature_id, result$feature_id)

    comparison[[paste0(method, "_log2fc")]] <- result$log2fc[idx]
    comparison[[paste0(method, "_fdr")]] <- result$fdr[idx]
  }

  write.csv(
    comparison,
    file.path(result_dir, paste0(mode, "_method_comparison.csv")),
    row.names = FALSE
  )


  # Summarize each method without treating features as
  # independent, structurally confirmed lipid species.

  summary_rows <- lapply(effect_results, function(result) {

    values <- result$log2fc[is.finite(result$log2fc)]

    data.frame(
      ion_mode = mode,
      method = unique(result$method),
      features_tested = length(values),
      decreased = sum(values < 0),
      increased = sum(values > 0),
      median_log2fc = if (length(values)) median(values) else NA_real_,
      median_fold_change = if (length(values)) 2^median(values) else NA_real_,
      fdr_below_005 = sum(result$fdr < 0.05, na.rm = TRUE)
    )
  })

  summary_table <- do.call(rbind, summary_rows)


  # Plot raw versus QC-drift-corrected effects

  x <- comparison$raw_log2fc
  y <- comparison$qc_drift_log2fc
  keep <- is.finite(x) & is.finite(y)

  if (sum(keep) >= 2) {

    png(file.path(figure_dir, paste0(mode, "_raw_vs_qc_drift.png")),
        width = 1100, height = 850, res = 140)

    plot(
      x[keep], y[keep], pch = 19,
      xlab = "Raw, run-adjusted log2(Cryo/Fresh)",
      ylab = "QC-corrected log2(Cryo/Fresh)",
      main = paste(mode, "QC drift sensitivity")
    )

    abline(h = 0, v = 0, lty = 2)
    abline(a = 0, b = 1, lty = 3)
    dev.off()
  }

  # Plot raw versus sample-median-normalized effects

  if ("median_log2fc" %in% names(comparison)) {

    x <- comparison$raw_log2fc
    y <- comparison$median_log2fc
    keep <- is.finite(x) & is.finite(y)

    if (sum(keep) >= 2) {

      png(file.path(figure_dir, paste0(mode, "_raw_vs_median.png")),
          width = 1100, height = 850, res = 140)

      plot(
        x[keep], y[keep], pch = 19,
        xlab = "Raw, run-adjusted log2(Cryo/Fresh)",
        ylab = "Median-normalized log2(Cryo/Fresh)",
        main = paste(mode, "normalization sensitivity")
      )

      abline(h = 0, v = 0, lty = 2)
      abline(a = 0, b = 1, lty = 3)
      dev.off()
    }
  }

  cat("\n", mode, " results:\n", sep = "")
  print(summary_table, row.names = FALSE)

  summary_table
}


# Run both ionization modes

positive <- analyze_mode("Positive", "positive")
negative <- analyze_mode("Negative", "negative")

summary_table <- rbind(positive, negative)

write.csv(
  summary_table,
  file.path(result_dir, "05_revised_analysis_summary.csv"),
  row.names = FALSE
)

notes <- c(
  "Script 05: Normalization and differential analysis",
  "",
  "Raw model: log2 signal ~ preservation + day + injection order.",
  "Median model: sample-median-normalized signal with the same covariates.",
  "QC-drift model: linearly corrected signal ~ preservation + day.",
  "",
  "QC correction uses the eight later pooled QC injections.",
  "Improved QC CV is an in-sample diagnostic, not independent validation.",
  "Sample-median normalization uses QC-screened non-ceramide features.",
  "These reference features are not proven biologically invariant.",
  "",
  "Effect estimates represent processed LC-MS peak signals.",
  "The preprocessing status of the source MAF files needs verification.",
  "Repeated lipid annotations are not independent molecular identifications.",
  "BH FDR is calculated separately by ion mode and analysis method.",
  "",
  "The three methods are sensitivity analyses, not separate experiments.",
  "No biological samples were removed.",
  "No change in CERS2 or ELOVL1 enzyme activity is inferred."
)

writeLines(notes, file.path(result_dir, "05_revised_analysis_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(result_dir, "05_revised_session_info.txt"))

cat("\nScript 05 completed.\n")
cat("Results:", result_dir, "\n")
cat("Figures:", figure_dir, "\n")
