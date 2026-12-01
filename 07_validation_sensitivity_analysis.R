# Validation and sensitivity analysis
# Project: CERS2–TNBC lipidomics
#
# Checks how strongly the chain-length results depend on individual
# samples, incubation days, annotation selection and QC correction.
# These are robustness checks, not independent validation experiments.

options(stringsAsFactors = FALSE)
set.seed(2026)

result_dir <- "results/07"
figure_dir <- "figures/07"

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Read the chain-length results from Script 06

summary_file <- "results/06/06_overall_summary.csv"
if (!file.exists(summary_file)) stop("Script 06 summary missing. Run Script 06 first.")

chain_summary <- read.csv(summary_file, stringsAsFactors = FALSE)

required <- c("ion_mode", "strategy", "method", "relative_ratio", "p_value")
missing <- setdiff(required, names(chain_summary))
if (length(missing)) stop("Missing Script 06 columns: ", paste(missing, collapse = ", "))

if (anyDuplicated(chain_summary[c("ion_mode", "strategy", "method")])) {
  stop("Duplicate mode, strategy and method combinations in Script 06.")
}

cat("\nOriginal chain-length results:\n")
print(chain_summary[, required], row.names = FALSE)


# Fit the preservation effect using the same model as Script 06

fit_ratio <- function(data, adjust_run = TRUE, continuous_day = FALSE) {

  data <- data[is.finite(data$log2_ratio) & is.finite(data$run_number), , drop = FALSE]
  data$group <- factor(data$group, levels = c("Fresh", "Cryo"))
  data$day <- factor(data$day, levels = c(2, 4, 7, 9))

  empty <- c(log2_effect = NA_real_, ratio = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_, p_value = NA_real_)

  if (nrow(data) < 10 || any(table(data$group) < 2)) return(empty)

  if (continuous_day) data$day <- as.numeric(as.character(data$day))

  model <- if (adjust_run) {
    log2_ratio ~ group + day + run_number
  } else {
    log2_ratio ~ group + day
  }

  fit <- tryCatch(lm(model, data = data), error = function(e) NULL)
  if (is.null(fit) || df.residual(fit) <= 0) return(empty)

  coefficients <- summary(fit)$coefficients
  if (!"groupCryo" %in% rownames(coefficients)) return(empty)

  beta <- coefficients["groupCryo", "Estimate"]
  se <- coefficients["groupCryo", "Std. Error"]
  p <- coefficients["groupCryo", "Pr(>|t|)"]

  if (!all(is.finite(c(beta, se, p)))) return(empty)

  critical <- qt(0.975, df.residual(fit))

  c(
    log2_effect = beta,
    ratio = 2^beta,
    ci_lower = 2^(beta - critical * se),
    ci_upper = 2^(beta + critical * se),
    p_value = p
  )
}


# Load a sample-level ratio table and verify its structure

read_ratios <- function(mode, strategy, method) {

  filename <- paste0(mode, "_", strategy, "_", method, "_sample_ratios.csv")
  path <- file.path("results/06", filename)

  if (!file.exists(path)) stop("Missing Script 06 ratio table: ", filename)

  data <- read.csv(path, stringsAsFactors = FALSE)

  required <- c("sample", "group", "day", "run_number", "log2_ratio")
  missing <- setdiff(required, names(data))
  if (length(missing)) stop("Missing columns in ", filename, ": ", paste(missing, collapse = ", "))

  if (anyDuplicated(data$sample)) stop("Duplicate samples in ", filename)
  if (nrow(data) != 28) stop("Expected 28 biological samples in ", filename)
  if (!all(data$group %in% c("Fresh", "Cryo"))) stop("Unexpected preservation groups.")
  if (!all(data$day %in% c(2, 4, 7, 9))) stop("Unexpected incubation days.")

  data
}


# Refit the original models before beginning sensitivity analysis.
# A mismatch may indicate that Script 06 and Script 07 differ.

baseline_checks <- list()

for (i in seq_len(nrow(chain_summary))) {

  row <- chain_summary[i, ]
  ratios <- read_ratios(row$ion_mode, row$strategy, row$method)
  adjust_run <- row$method == "raw_run_adjusted"

  estimate <- fit_ratio(ratios, adjust_run)

  baseline_checks[[i]] <- data.frame(
    ion_mode = row$ion_mode,
    strategy = row$strategy,
    method = row$method,
    script06_ratio = row$relative_ratio,
    refitted_ratio = estimate["ratio"],
    absolute_difference = abs(row$relative_ratio - estimate["ratio"])
  )
}

baseline_checks <- do.call(rbind, baseline_checks)
rownames(baseline_checks) <- NULL

write.csv(baseline_checks, file.path(result_dir, "07_baseline_reproducibility.csv"), row.names = FALSE)

if (any(!is.finite(baseline_checks$absolute_difference) |
        baseline_checks$absolute_difference > 1e-5)) {
  stop("Script 06 estimates were not reproduced. Check model inputs before continuing.")
}

cat("\nScript 06 estimates reproduced successfully.\n")


# Leave-one-sample-out analysis
#
# Each of the 28 biological samples is removed once.
# This helps identify whether the estimated effect is driven
# by one particularly influential sample.

leave_one_out <- list()

for (i in seq_len(nrow(chain_summary))) {

  row <- chain_summary[i, ]
  ratios <- read_ratios(row$ion_mode, row$strategy, row$method)
  adjust_run <- row$method == "raw_run_adjusted"

  estimates <- lapply(seq_len(nrow(ratios)), function(j) {

    reduced <- ratios[-j, , drop = FALSE]
    fit <- fit_ratio(reduced, adjust_run)

    data.frame(
      ion_mode = row$ion_mode,
      strategy = row$strategy,
      method = row$method,
      excluded_sample = ratios$sample[j],
      excluded_group = ratios$group[j],
      excluded_day = ratios$day[j],
      ratio = fit["ratio"],
      p_value = fit["p_value"]
    )
  })

  leave_one_out[[i]] <- do.call(rbind, estimates)
}

loo_results <- do.call(rbind, leave_one_out)
rownames(loo_results) <- NULL

write.csv(loo_results, file.path(result_dir, "07_leave_one_sample_out.csv"), row.names = FALSE)


# Summarize how much the ratio varies when one sample is omitted

loo_groups <- split(
  loo_results,
  interaction(loo_results$ion_mode, loo_results$strategy, loo_results$method, drop = TRUE)
)

loo_summary <- do.call(rbind, lapply(loo_groups, function(data) {

  values <- data$ratio[is.finite(data$ratio)]

  data.frame(
    ion_mode = data$ion_mode[1],
    strategy = data$strategy[1],
    method = data$method[1],
    minimum_ratio = if (length(values)) min(values) else NA_real_,
    median_ratio = if (length(values)) median(values) else NA_real_,
    maximum_ratio = if (length(values)) max(values) else NA_real_,
    estimates_above_one = sum(values > 1),
    successful_refits = length(values)
  )
}))

rownames(loo_summary) <- NULL

write.csv(loo_summary, file.path(result_dir, "07_leave_one_out_summary.csv"), row.names = FALSE)


# Leave-one-day-out analysis
#
# The four incubation days are evaluated separately.
# A change in direction after removing one day would suggest
# that the estimated preservation effect is not very stable.

day_results <- list()

for (i in seq_len(nrow(chain_summary))) {

  row <- chain_summary[i, ]
  ratios <- read_ratios(row$ion_mode, row$strategy, row$method)
  adjust_run <- row$method == "raw_run_adjusted"

  estimates <- lapply(c(2, 4, 7, 9), function(day) {

    reduced <- ratios[ratios$day != day, , drop = FALSE]
    fit <- fit_ratio(reduced, adjust_run)

    data.frame(
      ion_mode = row$ion_mode,
      strategy = row$strategy,
      method = row$method,
      excluded_day = day,
      n_samples = nrow(reduced),
      ratio = fit["ratio"],
      p_value = fit["p_value"]
    )
  })

  day_results[[i]] <- do.call(rbind, estimates)
}

day_results <- do.call(rbind, day_results)
rownames(day_results) <- NULL

write.csv(day_results, file.path(result_dir, "07_leave_one_day_out.csv"), row.names = FALSE)


# Treat incubation day as a continuous variable instead of a factor.
# This is an alternative modeling assumption, not a replacement
# for the categorical-day model used in Script 06.

day_model_results <- list()

for (i in seq_len(nrow(chain_summary))) {

  row <- chain_summary[i, ]
  ratios <- read_ratios(row$ion_mode, row$strategy, row$method)

  estimate <- fit_ratio(
    ratios,
    adjust_run = row$method == "raw_run_adjusted",
    continuous_day = TRUE
  )

  day_model_results[[i]] <- data.frame(
    ion_mode = row$ion_mode,
    strategy = row$strategy,
    method = row$method,
    categorical_day_ratio = row$relative_ratio,
    continuous_day_ratio = estimate["ratio"],
    continuous_day_p = estimate["p_value"]
  )
}

day_model_results <- do.call(rbind, day_model_results)
rownames(day_model_results) <- NULL

write.csv(day_model_results, file.path(result_dir, "07_day_model_sensitivity.csv"), row.names = FALSE)


# Compare annotation choices and signal-processing methods.
# This reuses the estimates produced by Script 06 rather than
# treating the different models as independent discoveries.

method_comparison <- chain_summary[
  order(chain_summary$ion_mode, chain_summary$strategy, chain_summary$method),
  ,
  drop = FALSE
]

method_comparison$direction <- ifelse(
  method_comparison$relative_ratio > 1, "Higher long/short ratio",
  ifelse(method_comparison$relative_ratio < 1, "Lower long/short ratio", "No change")
)

write.csv(method_comparison, file.path(result_dir, "07_method_comparison.csv"), row.names = FALSE)


# Restrict the best-QC feature set to saturated N-acyl chains.
#
# Ceramides with different unsaturation patterns may respond
# differently. This tests whether the main direction remains
# when only N-acyl chains with zero double bonds are included.
#
# The sphingoid base remains d18:1;2O.

manifest_file <- "results/input_file_manifest.csv"
if (!file.exists(manifest_file)) stop("Input manifest missing.")

manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)

get_file <- function(dataset) {
  path <- manifest$path[!is.na(manifest$dataset) & manifest$dataset == dataset]
  if (length(path) != 1 || is.na(path) || !file.exists(path)) stop("Missing MAF: ", dataset)
  path
}

read_maf <- function(path) {
  read.delim(path, check.names = FALSE, quote = "", na.strings = c("", "NA", "NaN"))
}

saturated_results <- list()

for (mode in c("Positive", "Negative")) {

  dataset <- tolower(mode)

  feature_file <- file.path("results/06", paste0(mode, "_best_qc_features.csv"))
  meta_file <- file.path("results/qc", paste0(mode, "_run_metadata.csv"))
  drift_file <- file.path("results/05_revised", paste0(mode, "_drift_diagnostics.csv"))

  if (!all(file.exists(c(feature_file, meta_file, drift_file)))) {
    stop("Missing feature inventory, metadata or drift estimates for ", mode)
  }

  features <- read.csv(feature_file, stringsAsFactors = FALSE)
  meta <- read.csv(meta_file, stringsAsFactors = FALSE)
  drift <- read.csv(drift_file, stringsAsFactors = FALSE)

  required <- c("feature_id", "chain_group", "acyl_double_bonds")
  if (!all(required %in% names(features))) stop("Incomplete feature inventory for ", mode)

  saturated <- features[
    !is.na(features$acyl_double_bonds) & features$acyl_double_bonds == 0,
    ,
    drop = FALSE
  ]

  n_short <- sum(saturated$chain_group == "Short")
  n_long <- sum(saturated$chain_group == "Long")

  cat("\n", mode, " saturated features: ", n_short, " short, ", n_long, " long\n", sep = "")

  if (n_short < 2 || n_long < 2) {
    cat("Saturated-only analysis skipped for ", mode, ": insufficient features.\n", sep = "")
    next
  }

  maf <- read_maf(get_file(dataset))
  rownames(maf) <- paste0(mode, "_feature_", seq_len(nrow(maf)))

  biological <- meta[meta$group %in% c("Fresh", "Cryo"), , drop = FALSE]
  biological <- biological[order(biological$run_number), , drop = FALSE]

  biological$group <- factor(biological$group, levels = c("Fresh", "Cryo"))
  biological$day <- factor(biological$day, levels = c(2, 4, 7, 9))

  if (nrow(biological) != 28 || anyNA(biological$day)) {
    stop("Unexpected biological sample design for ", mode)
  }

  ids <- saturated$feature_id

  if (!all(ids %in% rownames(maf))) stop("Selected features are missing from the MAF.")
  if (!all(biological$sample %in% names(maf))) stop("Biological samples are missing from the MAF.")

  signal <- as.matrix(maf[ids, biological$sample, drop = FALSE])
  suppressWarnings(storage.mode(signal) <- "numeric")

  if (any(!is.finite(signal) | signal <= 0)) {
    stop("Missing or nonpositive saturated ceramide signals in ", mode)
  }

  raw_log <- log2(signal)

  slopes <- drift$qc_slope_log2_per_run[match(ids, drift$feature_id)]
  if (any(!is.finite(slopes))) stop("Missing drift estimates for saturated features.")

  anchor <- median(biological$run_number)
  correction <- outer(slopes, biological$run_number - anchor)

  corrected_log <- raw_log - correction
  dimnames(corrected_log) <- dimnames(raw_log)

  short_ids <- saturated$feature_id[saturated$chain_group == "Short"]
  long_ids <- saturated$feature_id[saturated$chain_group == "Long"]

  methods <- list(
    raw_run_adjusted = list(signal = raw_log, adjust_run = TRUE),
    qc_drift_corrected = list(signal = corrected_log, adjust_run = FALSE)
  )

  for (method in names(methods)) {

    current <- methods[[method]]

    short_mean <- colMeans(current$signal[short_ids, , drop = FALSE])
    long_mean <- colMeans(current$signal[long_ids, , drop = FALSE])

    ratios <- biological[, c("sample", "group", "day", "run_number")]
    ratios$log2_ratio <- long_mean - short_mean
    ratios$long_short_ratio <- 2^ratios$log2_ratio

    estimate <- fit_ratio(ratios, adjust_run = current$adjust_run)

    saturated_results[[length(saturated_results) + 1]] <- data.frame(
      ion_mode = mode,
      method = method,
      n_short = n_short,
      n_long = n_long,
      ratio = estimate["ratio"],
      ci_lower = estimate["ci_lower"],
      ci_upper = estimate["ci_upper"],
      p_value = estimate["p_value"]
    )

    write.csv(
      ratios,
      file.path(result_dir, paste0(mode, "_saturated_", method, "_sample_ratios.csv")),
      row.names = FALSE
    )
  }
}

if (length(saturated_results)) {
  saturated_summary <- do.call(rbind, saturated_results)
} else {
  saturated_summary <- data.frame(
    ion_mode = character(), method = character(),
    n_short = integer(), n_long = integer(),
    ratio = numeric(), ci_lower = numeric(),
    ci_upper = numeric(), p_value = numeric()
  )
}

write.csv(saturated_summary, file.path(result_dir, "07_saturated_chain_sensitivity.csv"), row.names = FALSE)


# Stratified label-permutation check
#
# Preservation labels are shuffled within each incubation day.
# The purpose is to compare the observed coefficient with a
# descriptive null distribution under exchangeability.
# This is not a substitute for independently replicated data.

permutation_results <- list()
n_permutations <- 1000

for (mode in c("Positive", "Negative")) {

  path <- file.path(
    "results/06",
    paste0(mode, "_best_qc_raw_run_adjusted_sample_ratios.csv")
  )

  if (!file.exists(path)) next

  data <- read.csv(path, stringsAsFactors = FALSE)
  data$group <- factor(data$group, levels = c("Fresh", "Cryo"))
  data$day <- factor(data$day, levels = c(2, 4, 7, 9))

  observed <- fit_ratio(data, adjust_run = TRUE)["log2_effect"]
  if (!is.finite(observed)) next

  null_effects <- rep(NA_real_, n_permutations)

  for (i in seq_len(n_permutations)) {

    shuffled <- data

    for (day in levels(data$day)) {
      idx <- which(data$day == day)
      shuffled$group[idx] <- sample(as.character(data$group[idx]))
    }

    shuffled$group <- factor(shuffled$group, levels = c("Fresh", "Cryo"))
    null_effects[i] <- fit_ratio(shuffled, adjust_run = TRUE)["log2_effect"]
  }

  valid_null <- null_effects[is.finite(null_effects)]

  permutation_p <- if (length(valid_null)) {
    (1 + sum(abs(valid_null) >= abs(observed))) / (length(valid_null) + 1)
  } else {
    NA_real_
  }

  permutation_results[[length(permutation_results) + 1]] <- data.frame(
    ion_mode = mode,
    observed_log2_effect = observed,
    permutations_requested = n_permutations,
    permutations_completed = length(valid_null),
    permutation_p = permutation_p
  )

  write.csv(
    data.frame(permutation = seq_along(null_effects), log2_effect = null_effects),
    file.path(result_dir, paste0(mode, "_permutation_effects.csv")),
    row.names = FALSE
  )
}

if (length(permutation_results)) {
  permutation_summary <- do.call(rbind, permutation_results)
  write.csv(permutation_summary, file.path(result_dir, "07_permutation_summary.csv"), row.names = FALSE)
}


# Plot the leave-one-sample-out estimates for the main best-QC analyses

for (mode in c("Positive", "Negative")) {

  data <- loo_results[
    loo_results$ion_mode == mode &
      loo_results$strategy == "best_qc" &
      loo_results$method == "raw_run_adjusted",
    ,
    drop = FALSE
  ]

  if (nrow(data) == 0) next

  original <- chain_summary$relative_ratio[
    chain_summary$ion_mode == mode &
      chain_summary$strategy == "best_qc" &
      chain_summary$method == "raw_run_adjusted"
  ]

  if (length(original) != 1 || !is.finite(original)) next

  png(file.path(figure_dir, paste0(mode, "_leave_one_out.png")),
      width = 1100, height = 750, res = 140)

  plot(
    seq_len(nrow(data)), data$ratio,
    pch = 19, xlab = "Excluded biological sample",
    ylab = "Estimated Cryo/Fresh long-to-short ratio",
    main = paste(mode, "leave-one-sample-out analysis")
  )

  abline(h = original, lty = 2)
  abline(h = 1, lty = 3)
  dev.off()
}


# Save the final interpretation notes

notes <- c(
  "Script 07: Validation and sensitivity analysis",
  "",
  "Baseline estimates are refitted from Script 06 sample-level ratios.",
  "Leave-one-sample-out analysis checks individual sample influence.",
  "Leave-one-day-out analysis checks incubation-day influence.",
  "Continuous-day modeling tests an alternative covariate assumption.",
  "Annotation strategies and signal correction are compared descriptively.",
  "Saturated-only analysis restricts N-acyl chains to zero double bonds.",
  "",
  "The permutation analysis shuffles preservation labels within day.",
  "Its interpretation requires conditional exchangeability, which is not verified.",
  "The data come from one TNBC PDX model, not independent patient donors.",
  "Repeated chromatographic features may share molecular annotations.",
  "The analyses use processed LC-MS peak signals, not absolute concentrations.",
  "Results cannot establish CERS2 or ELOVL1 enzyme inhibition.",
  "",
  "This script provides internal sensitivity checks only.",
  "Independent samples and structural lipid validation would be needed",
  "to confirm the biological interpretation."
)

writeLines(notes, file.path(result_dir, "07_analysis_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(result_dir, "07_session_info.txt"))

cat("\nScript 07 completed.\n")
cat("Results:", result_dir, "\n")
cat("Figures:", figure_dir, "\n")

cat("\nLeave-one-out summary:\n")
print(loo_summary, row.names = FALSE)

cat("\nSaturated-chain sensitivity:\n")
print(saturated_summary, row.names = FALSE)
