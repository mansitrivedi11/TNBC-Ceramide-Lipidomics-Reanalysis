# Ceramide chain-length analysis
# Project: CERS2–TNBC lipidomics
# Dataset: MetaboLights MTBLS13377
#
# Compares shorter- and longer-chain ceramide signals in fresh
# and cryopreserved CAM-PDX samples.
# The analysis uses within-sample ratios, not absolute concentrations.

options(stringsAsFactors = FALSE)

result_dir <- "results/06"
figure_dir <- "figures/06"

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Read the files prepared in Scripts 01, 04 and 05

manifest_file <- "results/input_file_manifest.csv"
if (!file.exists(manifest_file)) stop("Run Script 01 first.")

manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)

get_file <- function(dataset) {
  path <- manifest$path[!is.na(manifest$dataset) & manifest$dataset == dataset]
  if (length(path) != 1 || is.na(path) || !file.exists(path)) {
    stop("Missing source file: ", dataset)
  }
  path
}

read_maf <- function(path) {
  read.delim(path, check.names = FALSE, quote = "", na.strings = c("", "NA", "NaN"))
}

# Identify ceramides with an explicitly annotated d18:1;2O base.
# Annotations without an N-acyl-chain assignment are excluded.

parse_ceramide <- function(annotation) {

  pattern <- "^Cer\\s+18:1;2O/([0-9]+):([0-9]+)$"

  if (is.na(annotation)) return(c(acyl_carbon = NA_integer_, acyl_db = NA_integer_))

  match <- regmatches(annotation, regexec(pattern, trimws(annotation), perl = TRUE))[[1]]

  if (length(match) != 3) {
    return(c(acyl_carbon = NA_integer_, acyl_db = NA_integer_))
  }

  c(acyl_carbon = as.integer(match[2]), acyl_db = as.integer(match[3]))
}

# Fit the preservation effect using a sample-level chain ratio.
# The effect is expressed as Cryo/Fresh after adjusting for day.
# Injection order is also included for the raw signal analysis.

fit_ratio <- function(data, adjust_run = TRUE) {

  formula <- if (adjust_run) {
    log2_ratio ~ group + day + run_number
  } else {
    log2_ratio ~ group + day
  }

  fit <- lm(formula, data = data)
  coefficients <- summary(fit)$coefficients

  if (!"groupCryo" %in% rownames(coefficients)) {
    stop("Cryopreservation effect could not be estimated.")
  }

  beta <- coefficients["groupCryo", "Estimate"]
  p_value <- coefficients["groupCryo", "Pr(>|t|)"]
  interval <- confint(fit, "groupCryo", level = 0.95)

  data.frame(
    log2_ratio_difference = beta,
    relative_ratio = 2^beta,
    ci_lower = 2^interval[1],
    ci_upper = 2^interval[2],
    p_value = p_value,
    n_samples = nrow(data)
  )
}

# Analyze the two ionization modes separately

analyze_mode <- function(mode, dataset) {

  cat("\nAnalyzing", mode, "mode\n")

  qc_file <- file.path("results/qc", paste0(mode, "_ceramide_feature_qc.csv"))
  meta_file <- file.path("results/qc", paste0(mode, "_run_metadata.csv"))
  drift_file <- file.path("results/05_revised", paste0(mode, "_drift_diagnostics.csv"))

  required <- c(qc_file, meta_file, drift_file)
  if (!all(file.exists(required))) stop("Missing QC or Script 05 files for ", mode)

  qc <- read.csv(qc_file, stringsAsFactors = FALSE)
  meta <- read.csv(meta_file, stringsAsFactors = FALSE)
  drift <- read.csv(drift_file, stringsAsFactors = FALSE)
  maf <- read_maf(get_file(dataset))

  check_columns <- function(data, columns) {
    missing <- setdiff(columns, names(data))
    if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  }

  check_columns(qc, c("feature_id", "lipid", "provisional_pass", "qc_cv_later"))
  check_columns(meta, c("sample", "group", "day", "run_number"))
  check_columns(drift, c("feature_id", "qc_slope_log2_per_run"))

  if (!"metabolite_identification" %in% names(maf)) stop("Lipid annotations are missing.")
  if (anyDuplicated(qc$feature_id) || anyDuplicated(drift$feature_id)) {
    stop("Duplicate feature IDs in the QC or drift table.")
  }

  feature_ids <- paste0(mode, "_feature_", seq_len(nrow(maf)))
  rownames(maf) <- feature_ids

  # Keep the samples used in the preservation comparison.

  biological <- meta[meta$group %in% c("Fresh", "Cryo"), , drop = FALSE]
  biological$group <- factor(biological$group, levels = c("Fresh", "Cryo"))
  biological$day <- factor(biological$day, levels = c(2, 4, 7, 9))

  biological <- biological[order(biological$run_number), , drop = FALSE]
  rownames(biological) <- NULL

  if (nrow(biological) != 28 || anyNA(biological$day) ||
      anyNA(biological$run_number) || anyDuplicated(biological$sample)) {
    stop("Unexpected biological sample metadata for ", mode)
  }

  if (!all(biological$sample %in% names(maf))) stop("Sample columns do not match the MAF.")

  cat("\nSample distribution:\n")
  print(table(biological$day, biological$group))

  # Select provisionally QC-passing ceramides.

  selected <- qc[!is.na(qc$provisional_pass) & qc$provisional_pass, , drop = FALSE]
  selected <- selected[selected$feature_id %in% feature_ids, , drop = FALSE]

  if (!nrow(selected)) stop("No QC-passing features in ", mode)

  # Use the original MAF labels to keep feature IDs and annotations aligned.

  original_names <- as.character(maf[selected$feature_id, "metabolite_identification"])
  if (!identical(trimws(original_names), trimws(selected$lipid))) {
    stop("Feature annotations do not match the original MAF.")
  }

  chain_info <- t(vapply(selected$lipid, parse_ceramide, integer(2)))

  selected$acyl_carbon <- chain_info[, "acyl_carbon"]
  selected$acyl_double_bonds <- chain_info[, "acyl_db"]

  # C14–C18 are the short-chain reference group.
  # C22–C26 are the longer-chain group; C20 is excluded.

  selected$chain_group <- ifelse(
    selected$acyl_carbon %in% 14:18, "Short",
    ifelse(selected$acyl_carbon %in% 22:26, "Long", NA_character_)
  )

  selected <- selected[!is.na(selected$chain_group), , drop = FALSE]

  if (nrow(selected) < 4) stop("Too few chain-resolved ceramide features in ", mode)

  cat("Chain-resolved features:", nrow(selected), "\n")
  print(table(selected$chain_group))

  # Compare two annotation-selection approaches:
  # unique: use annotations represented by one QC-passing feature;
  # best_qc: retain the feature with the lowest later-QC CV
  # for each repeated annotation.
  #
  # Best-QC selection is not structural identification.

  annotation_counts <- table(selected$lipid)
  unique_features <- selected[annotation_counts[selected$lipid] == 1, , drop = FALSE]

  selected <- selected[
    order(is.na(selected$qc_cv_later), selected$qc_cv_later, selected$feature_id),
    ,
    drop = FALSE
  ]

  best_qc_features <- selected[!duplicated(selected$lipid), , drop = FALSE]

  strategies <- list(unique = unique_features, best_qc = best_qc_features)

  write.csv(
    best_qc_features,
    file.path(result_dir, paste0(mode, "_best_qc_features.csv")),
    row.names = FALSE
  )


  # Extract raw biological signals and the QC drift estimates.

  all_ids <- unique(selected$feature_id)
  raw <- as.matrix(maf[all_ids, biological$sample, drop = FALSE])
  suppressWarnings(storage.mode(raw) <- "numeric")

  if (any(!is.finite(raw) | raw <= 0)) {
    stop("Nonpositive or missing signals found in the selected features.")
  }

  raw_log <- log2(raw)

  slopes <- drift$qc_slope_log2_per_run[match(all_ids, drift$feature_id)]

  if (any(!is.finite(slopes))) {
    stop("Missing QC drift estimates for the selected features.")
  }

  anchor <- median(biological$run_number)

  # Apply the same linear drift formula as Script 05.

  correction <- outer(slopes, biological$run_number - anchor)
  corrected_log <- raw_log - correction

  dimnames(corrected_log) <- dimnames(raw_log)

  # Calculate one long/short ceramide ratio per biological sample.

  make_ratios <- function(signal, features) {

    short_ids <- features$feature_id[features$chain_group == "Short"]
    long_ids <- features$feature_id[features$chain_group == "Long"]

    if (length(short_ids) < 2 || length(long_ids) < 2) return(NULL)

    # The mean on the log scale is the log2 geometric mean.
    # Taking their difference gives a within-sample ratio.

    short_mean <- colMeans(signal[short_ids, , drop = FALSE])
    long_mean <- colMeans(signal[long_ids, , drop = FALSE])

    data.frame(
      sample = biological$sample,
      group = biological$group,
      day = biological$day,
      run_number = biological$run_number,
      log2_short = short_mean,
      log2_long = long_mean,
      log2_ratio = long_mean - short_mean,
      long_short_ratio = 2^(long_mean - short_mean),
      stringsAsFactors = FALSE
    )
  }


  # Fit the raw and QC-corrected models for each strategy.

  results <- list()
  count <- 1

  for (strategy in names(strategies)) {

    features <- strategies[[strategy]]

    n_short <- sum(features$chain_group == "Short")
    n_long <- sum(features$chain_group == "Long")

    if (n_short < 2 || n_long < 2) {
      cat(strategy, ": skipped because one chain group has fewer than two features.\n")
      next
    }

    write.csv(
      features,
      file.path(result_dir, paste0(mode, "_", strategy, "_feature_inventory.csv")),
      row.names = FALSE
    )

    methods <- list(
      raw_run_adjusted = list(signal = raw_log, adjust_run = TRUE),
      qc_drift_corrected = list(signal = corrected_log, adjust_run = FALSE)
    )

    for (method in names(methods)) {

      current <- methods[[method]]
      ratios <- make_ratios(current$signal, features)

      estimate <- fit_ratio(ratios, adjust_run = current$adjust_run)

      estimate$method <- method
      estimate$ion_mode <- mode
      estimate$strategy <- strategy
      estimate$n_short <- n_short
      estimate$n_long <- n_long

      results[[count]] <- estimate
      count <- count + 1

      write.csv(
        ratios,
        file.path(result_dir, paste0(mode, "_", strategy, "_", method, "_sample_ratios.csv")),
        row.names = FALSE
      )

      cat(
        strategy, "|", method,
        "| relative ratio:", round(estimate$relative_ratio, 3),
        "| p =", signif(estimate$p_value, 3), "\n"
      )
    }
  }

  if (!length(results)) {
    cat("No chain-length comparisons were estimable in ", mode, ".\n")
    return(NULL)
  }

  summary <- do.call(rbind, results)
  rownames(summary) <- NULL

  write.csv(
    summary,
    file.path(result_dir, paste0(mode, "_chain_length_summary.csv")),
    row.names = FALSE
  )


  # Plot the sample-level ratios for the best-QC raw analysis.

  plot_file <- file.path(result_dir, paste0(mode, "_best_qc_raw_run_adjusted_sample_ratios.csv"))

  if (file.exists(plot_file)) {

    plot_data <- read.csv(plot_file)
    plot_data$group <- factor(plot_data$group, levels = c("Fresh", "Cryo"))

    png(file.path(figure_dir, paste0(mode, "_chain_length_ratio.png")),
        width = 1100, height = 800, res = 140)

    boxplot(
      log2_ratio ~ group, data = plot_data,
      xlab = "Preservation condition",
      ylab = "log2(long-chain / short-chain ceramide signal)",
      main = paste(mode, "ceramide chain-length balance"),
      outline = FALSE
    )

    stripchart(
      log2_ratio ~ group, data = plot_data,
      vertical = TRUE, method = "jitter", pch = 19, add = TRUE
    )

    dev.off()
  }

  summary
}


# Run both ionization modes

positive <- analyze_mode("Positive", "positive")
negative <- analyze_mode("Negative", "negative")

available <- Filter(Negate(is.null), list(positive, negative))
if (!length(available)) stop("No chain-length comparisons could be estimated.")

overall <- do.call(rbind, available)
rownames(overall) <- NULL

overall <- overall[
  ,
  c(
    "log2_ratio_difference", "relative_ratio",
    "ci_lower", "ci_upper", "p_value", "n_samples",
    "method", "ion_mode", "strategy", "n_short", "n_long"
  )
]

write.csv(overall, file.path(result_dir, "06_overall_summary.csv"), row.names = FALSE)

# Also retain the root-level filename used by our earlier
# validation workflow.

write.csv(overall, "results/06_overall_summary.csv", row.names = FALSE)


# Record the interpretation limits

notes <- c(
  "Script 06: Ceramide chain-length analysis",
  "",
  "The analysis uses explicitly annotated d18:1;2O ceramides.",
  "Short-chain group: N-acyl C14–C18.",
  "Long-chain group: N-acyl C22–C26.",
  "C20 species are excluded from the ratio.",
  "",
  "Within-sample ratios use geometric mean LC-MS signals.",
  "Ratios are not molar lipid fractions or concentrations.",
  "Unique-annotation and best-QC selection are sensitivity analyses.",
  "The best-QC feature is not necessarily the correct molecular identity.",
  "Positive and negative ion modes are analyzed independently.",
  "",
  "Raw models adjust for incubation day and injection order.",
  "QC-corrected models adjust for incubation day only.",
  "The correction uses pooled QC estimates from Script 05.",
  "",
  "The data involve one TNBC PDX model.",
  "No CERS2 or ELOVL1 enzyme activity was measured.",
  "Results should be interpreted as exploratory associations."
)

writeLines(notes, file.path(result_dir, "06_analysis_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(result_dir, "06_session_info.txt"))

print(overall, row.names = FALSE)
