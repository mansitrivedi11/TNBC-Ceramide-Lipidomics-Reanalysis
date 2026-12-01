# LC-MS quality control
# Project: CERS2–TNBC lipidomics
# Dataset: MetaboLights MTBLS13377
#
# Checks the quality of ceramide measurements before normalization
# and differential analysis. No source features or samples are deleted.

options(stringsAsFactors = FALSE)

qc_dir <- "results/qc"
fig_dir <- "figures/qc"

dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Initial QC thresholds

min_detection <- 0.80
max_qc_cv <- 30
min_blank_ratio <- 3
min_qc_observations <- 5


# Read the input files registered in Script 01

manifest_file <- "results/input_file_manifest.csv"
if (!file.exists(manifest_file)) stop("Input manifest missing. Run Script 01 first.")

manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)

if (!all(c("dataset", "path") %in% names(manifest))) {
  stop("Unexpected columns in the input manifest.")
}

get_path <- function(dataset) {
  path <- manifest$path[!is.na(manifest$dataset) & manifest$dataset == dataset]

  if (length(path) != 1 || is.na(path) || !nzchar(path)) {
    stop("Dataset not uniquely identified: ", dataset)
  }

  if (!file.exists(path)) {
    message("Select file for: ", dataset)
    path <- file.choose()
  }

  normalizePath(path, winslash = "/", mustWork = TRUE)
}

read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, quote = "",
             na.strings = c("", "NA", "NaN"))
}


# Prepare the original sample metadata

samples <- read_tsv(get_path("samples"))

required <- c(
  "Sample Name", "Characteristics[Sample type]",
  "Factor Value[Tumour type]", "Factor Value[Time period]",
  "Factor Value[Preservation type]"
)

missing <- setdiff(required, names(samples))
if (length(missing) > 0) stop("Missing sample metadata: ", paste(missing, collapse = ", "))

sample_info <- data.frame(
  sample = as.character(samples[["Sample Name"]]),
  sample_type = as.character(samples[["Characteristics[Sample type]"]]),
  tumour = as.character(samples[["Factor Value[Tumour type]"]]),
  day = suppressWarnings(as.numeric(samples[["Factor Value[Time period]"]])),
  preservation = as.character(samples[["Factor Value[Preservation type]"]])
)

cat("\nSample types in the original metadata:\n")
print(table(sample_info$sample_type, useNA = "ifany"))


# Only use injections from the 2024 intact-lipidomics assay.
# The MetaboLights study also contains other experiments.

intact <- sample_info[
  grepl("^20241025_Lipidomics_MS1_CAM_PDX_(Pos|Neg)_", sample_info$sample),
  ,
  drop = FALSE
]

intact$mode <- ifelse(grepl("_Pos_", intact$sample), "Positive", "Negative")

cat("\nIntact-lipidomics samples:\n")
print(table(intact$mode, intact$sample_type))

expected_types <- c(
  "experimental sample",
  "pooled quality control sample",
  "experimental blank"
)

if (!all(expected_types %in% intact$sample_type)) {
  stop("Unexpected sample types in the intact-lipidomics metadata.")
}

# Functions used for feature-level QC

detection_rate <- function(x) {
  mean(is.finite(x) & x > 0)
}

positive_median <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

blank_median <- function(x) {
  x <- x[is.finite(x) & x >= 0]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

qc_cv <- function(x) {
  x <- x[is.finite(x) & x > 0]

  if (length(x) < min_qc_observations) return(NA_real_)

  avg <- mean(x)
  if (!is.finite(avg) || avg <= 0) return(NA_real_)

  100 * sd(x) / avg
}

blank_ratio <- function(signal, background) {
  if (!is.finite(signal) || !is.finite(background)) return(NA_real_)
  if (background == 0) return(if (signal > 0) Inf else NA_real_)
  signal / background
}

get_run_number <- function(ids) {
  suppressWarnings(as.integer(sub(".*_([0-9]+)$", "\\1", ids)))
}

sample_signal <- function(mat, ids) {
  x <- mat[, ids, drop = FALSE]
  x[!is.finite(x) | x < 0] <- NA_real_
  colSums(x, na.rm = TRUE)
}

# Analyze each ionization mode independently

audit_mode <- function(mode, dataset) {

  cat("\n", mode, " mode\n", sep = "")

  maf <- read_tsv(get_path(dataset))

  required <- c("metabolite_identification", "mass_to_charge", "retention_time")
  if (!all(required %in% names(maf))) stop(mode, ": required MAF columns are missing.")

  prefix <- paste0(
    "20241025_Lipidomics_MS1_CAM_PDX_",
    if (mode == "Positive") "Pos_" else "Neg_"
  )

  # Match the actual injections to their sample metadata.

  run_ids <- names(maf)[startsWith(names(maf), prefix)]
  if (length(run_ids) != 90) stop(mode, ": expected 90 injections, found ", length(run_ids))

  meta <- intact[match(run_ids, intact$sample), , drop = FALSE]
  if (anyNA(meta$sample)) stop(mode, ": sample metadata do not match the MAF.")

  meta$run_number <- get_run_number(meta$sample)

  if (anyNA(meta$run_number) || anyDuplicated(meta$run_number)) {
    stop(mode, ": invalid or duplicated injection numbers.")
  }

  meta <- meta[order(meta$run_number), , drop = FALSE]
  run_ids <- meta$sample

  # Identify metastatic TNBC samples, pooled QCs and blanks.

  meta$group <- "Other"
  meta$group[meta$sample_type == "experimental blank"] <- "Blank"
  meta$group[meta$sample_type == "pooled quality control sample"] <- "QC"

  metastatic <- !is.na(meta$sample_type) & !is.na(meta$tumour) &
    !is.na(meta$day) & meta$sample_type == "experimental sample" &
    meta$tumour == "Metastatic" & meta$day %in% c(2, 4, 7, 9)

  meta$group[metastatic & !is.na(meta$preservation) &
               meta$preservation == "Fresh Tissue"] <- "Fresh"

  meta$group[metastatic & !is.na(meta$preservation) &
               meta$preservation == "Cryopreservation"] <- "Cryo"

  fresh_ids <- meta$sample[meta$group == "Fresh"]
  cryo_ids <- meta$sample[meta$group == "Cryo"]
  qc_ids <- meta$sample[meta$group == "QC"]
  blank_ids <- meta$sample[meta$group == "Blank"]
  biological_ids <- c(fresh_ids, cryo_ids)

  counts <- c(
    Fresh = length(fresh_ids), Cryo = length(cryo_ids),
    QC = length(qc_ids), Blank = length(blank_ids)
  )

  cat("\nSample counts:\n")
  print(counts)

  if (!identical(as.integer(counts), c(16L, 12L, 13L, 6L))) {
    stop(mode, ": unexpected sample counts.")
  }

  write.csv(meta, file.path(qc_dir, paste0(mode, "_run_metadata.csv")), row.names = FALSE)

  # The first five QC injections were used for initial
  # conditioning. Later QCs are used to assess repeatability.

  initial_qc_ids <- meta$sample[
    meta$group == "QC" & meta$run_number %in% 6:10
  ]

  later_qc_ids <- setdiff(qc_ids, initial_qc_ids)

  if (length(initial_qc_ids) != 5 || length(later_qc_ids) != 8) {
    stop(mode, ": unexpected initial or later QC injections.")
  }


  # Convert the LC-MS feature table to a numeric matrix

  intensity <- as.matrix(maf[, run_ids, drop = FALSE])
  suppressWarnings(storage.mode(intensity) <- "numeric")

  rownames(intensity) <- paste0(mode, "_feature_", seq_len(nrow(maf)))

  lipid_names <- trimws(as.character(maf$metabolite_identification))
  lipid_names[is.na(lipid_names)] <- ""

  is_ceramide <- grepl("^Cer([[:space:]]|\\()", lipid_names, ignore.case = TRUE)

  cer <- intensity[is_ceramide, , drop = FALSE]
  cer_names <- lipid_names[is_ceramide]

  if (nrow(cer) == 0) stop(mode, ": no ceramide features identified.")

  cat("Total LC-MS features:", nrow(intensity), "\n")
  cat("Putative ceramide features:", nrow(cer), "\n")


  # Examine detection, QC variation and blank interference

  biological <- cer[, biological_ids, drop = FALSE]
  fresh <- cer[, fresh_ids, drop = FALSE]
  cryo <- cer[, cryo_ids, drop = FALSE]
  pooled_qc <- cer[, qc_ids, drop = FALSE]
  later_qc <- cer[, later_qc_ids, drop = FALSE]
  blanks <- cer[, blank_ids, drop = FALSE]

  detection_all <- apply(biological, 1, detection_rate)
  detection_fresh <- apply(fresh, 1, detection_rate)
  detection_cryo <- apply(cryo, 1, detection_rate)
  detection_qc <- apply(pooled_qc, 1, detection_rate)

  cv_all <- apply(pooled_qc, 1, qc_cv)
  cv_later <- apply(later_qc, 1, qc_cv)

  median_bio <- apply(biological, 1, positive_median)
  median_blank <- apply(blanks, 1, blank_median)

  signal_ratio <- mapply(blank_ratio, median_bio, median_blank)

  feature_qc <- data.frame(
    feature_id = rownames(cer),
    lipid = cer_names,
    ion_mode = mode,
    mz = as.character(maf$mass_to_charge[is_ceramide]),
    retention_time = as.character(maf$retention_time[is_ceramide]),
    detection_all = detection_all,
    detection_fresh = detection_fresh,
    detection_cryo = detection_cryo,
    detection_qc = detection_qc,
    qc_cv_all = cv_all,
    qc_cv_later = cv_later,
    median_biological_signal = median_bio,
    median_blank_signal = median_blank,
    sample_blank_ratio = signal_ratio,
    stringsAsFactors = FALSE
  )

  # Record which features meet the provisional QC criteria.
  # These flags do not remove features from the original dataset.

  feature_qc$pass_detection <- with(
    feature_qc, detection_fresh >= min_detection & detection_cryo >= min_detection
  )

  feature_qc$pass_qc_detection <- feature_qc$detection_qc >= min_detection

  feature_qc$pass_qc_cv <- with(
    feature_qc, is.finite(qc_cv_later) & qc_cv_later <= max_qc_cv
  )

  feature_qc$pass_blank <- with(
    feature_qc, !is.na(sample_blank_ratio) & sample_blank_ratio >= min_blank_ratio
  )

  feature_qc$provisional_pass <- with(
    feature_qc, pass_detection & pass_qc_detection & pass_qc_cv & pass_blank
  )

  # Repeated names can represent different features or adducts.
  # They are flagged here rather than automatically combined.

  feature_qc$repeated_annotation <- duplicated(feature_qc$lipid) |
    duplicated(feature_qc$lipid, fromLast = TRUE)

  feature_key <- paste(feature_qc$lipid, feature_qc$mz, feature_qc$retention_time, sep = "|")

  feature_qc$repeated_annotation_mz_rt <- duplicated(feature_key) |
    duplicated(feature_key, fromLast = TRUE)

  write.csv(
    feature_qc,
    file.path(qc_dir, paste0(mode, "_ceramide_feature_qc.csv")),
    row.names = FALSE
  )


  # Summarize the detected signals across injections.
  # These sums are not the instrument's chromatographic TIC.

  meta$all_feature_signal <- sample_signal(intensity, meta$sample)
  meta$ceramide_feature_signal <- sample_signal(cer, meta$sample)
  meta$ceramide_detection <- colMeans(is.finite(cer) & cer > 0)[meta$sample]

  write.csv(
    meta,
    file.path(qc_dir, paste0(mode, "_sample_signal_summary.csv")),
    row.names = FALSE
  )


  # Examine sample signals across injection order

  group_colors <- c(
    Fresh = "#2878A9", Cryo = "#D66A4C",
    QC = "#49935A", Blank = "#777777", Other = "#B9B9B9"
  )

  png(file.path(fig_dir, paste0(mode, "_injection_order.png")),
      width = 1200, height = 750, res = 140)

  plot(
    meta$run_number,
    log10(pmax(meta$all_feature_signal, 1)),
    col = group_colors[meta$group],
    pch = 19,
    xlab = "Injection number",
    ylab = "log10(sum of detected feature signals)",
    main = paste(mode, "LC-MS run-order audit")
  )

  legend("topright", legend = names(group_colors), col = group_colors,
         pch = 19, bty = "n", cex = 0.8)

  dev.off()


  # Compare ceramide signal distributions in biological samples

  bio_meta <- meta[meta$group %in% c("Fresh", "Cryo"), , drop = FALSE]

  box_data <- lapply(bio_meta$sample, function(id) {
    x <- cer[, id]
    log2(x[is.finite(x) & x > 0])
  })

  png(file.path(fig_dir, paste0(mode, "_ceramide_distributions.png")),
      width = 1450, height = 850, res = 140)

  par(mar = c(8, 5, 3, 1))

  boxplot(
    box_data,
    names = seq_along(box_data),
    col = group_colors[bio_meta$group],
    outline = FALSE,
    las = 2,
    xlab = "Biological sample index",
    ylab = "log2(positive ceramide feature signal)",
    main = paste(mode, "ceramide signal distributions")
  )

  legend("topright", legend = c("Fresh", "Cryo"),
         fill = group_colors[c("Fresh", "Cryo")], bty = "n")

  dev.off()


  # Compare QC variability with and without conditioning injections

  cv_plot <- list(
    All_QCs = feature_qc$qc_cv_all[is.finite(feature_qc$qc_cv_all)],
    Later_QCs = feature_qc$qc_cv_later[is.finite(feature_qc$qc_cv_later)]
  )

  png(file.path(fig_dir, paste0(mode, "_qc_cv_distribution.png")),
      width = 1000, height = 750, res = 140)

  boxplot(cv_plot, ylab = "QC CV (%)", main = paste(mode, "QC reproducibility"))
  abline(h = max_qc_cv, lty = 2, col = "#C44E52")

  dev.off()


  # Exploratory PCA using provisionally passing ceramide features.
  # Missing log-signals are replaced with feature medians only
  # for visualization, not for differential analysis.

  passing_ids <- feature_qc$feature_id[
    !is.na(feature_qc$provisional_pass) & feature_qc$provisional_pass
  ]

  if (length(passing_ids) >= 10) {

    pca_mat <- cer[passing_ids, biological_ids, drop = FALSE]
    pca_mat[!is.finite(pca_mat) | pca_mat <= 0] <- NA_real_
    pca_mat <- log2(pca_mat)

    for (i in seq_len(nrow(pca_mat))) {
      missing <- is.na(pca_mat[i, ])

      if (any(missing) && any(is.finite(pca_mat[i, ]))) {
        pca_mat[i, missing] <- median(pca_mat[i, ], na.rm = TRUE)
      }
    }

    feature_sd <- apply(pca_mat, 1, sd)
    pca_mat <- pca_mat[is.finite(feature_sd) & feature_sd > 0, , drop = FALSE]

    if (nrow(pca_mat) >= 2) {

      pca <- prcomp(t(pca_mat), center = TRUE, scale. = TRUE)
      scores <- as.data.frame(pca$x[, 1:2, drop = FALSE])

      scores$sample <- rownames(scores)
      scores$group <- meta$group[match(scores$sample, meta$sample)]
      scores$day <- meta$day[match(scores$sample, meta$sample)]

      write.csv(
        scores,
        file.path(qc_dir, paste0(mode, "_exploratory_pca.csv")),
        row.names = FALSE
      )

      explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)

      png(file.path(fig_dir, paste0(mode, "_exploratory_pca.png")),
          width = 1100, height = 850, res = 140)

      plot(
        scores$PC1, scores$PC2,
        col = group_colors[scores$group],
        pch = 19,
        xlab = sprintf("PC1 (%.1f%%)", explained[1]),
        ylab = sprintf("PC2 (%.1f%%)", explained[2]),
        main = paste(mode, "exploratory PCA")
      )

      legend("topright", legend = c("Fresh", "Cryo"),
             col = group_colors[c("Fresh", "Cryo")], pch = 19, bty = "n")

      dev.off()
    }

  } else {
    cat("PCA skipped: fewer than 10 features passed provisional QC.\n")
  }


  # Save a summary for this ionization mode

  summary <- data.frame(
    ion_mode = mode,
    total_features = nrow(intensity),
    ceramide_features = nrow(cer),
    fresh_samples = length(fresh_ids),
    cryo_samples = length(cryo_ids),
    pooled_qc_runs = length(qc_ids),
    later_qc_runs = length(later_qc_ids),
    blank_runs = length(blank_ids),
    detection_pass = sum(feature_qc$pass_detection, na.rm = TRUE),
    qc_detection_pass = sum(feature_qc$pass_qc_detection, na.rm = TRUE),
    qc_cv_pass = sum(feature_qc$pass_qc_cv, na.rm = TRUE),
    blank_pass = sum(feature_qc$pass_blank, na.rm = TRUE),
    provisional_pass = sum(feature_qc$provisional_pass, na.rm = TRUE),
    repeated_annotation_rows = sum(feature_qc$repeated_annotation, na.rm = TRUE)
  )

  cat("\nQC summary:\n")
  print(summary, row.names = FALSE)

  summary
}


# Run the QC analysis for both ionization modes

positive_qc <- audit_mode("Positive", "positive")
negative_qc <- audit_mode("Negative", "negative")

qc_summary <- rbind(positive_qc, negative_qc)

write.csv(qc_summary, file.path(qc_dir, "04_qc_summary.csv"), row.names = FALSE)


# Record the QC thresholds and R environment

settings <- data.frame(
  parameter = c(
    "Minimum detection in each biological group",
    "Maximum later-QC CV (%)",
    "Minimum biological/blank signal ratio",
    "Minimum positive QC observations for CV"
  ),
  value = c(min_detection, max_qc_cv, min_blank_ratio, min_qc_observations)
)

write.csv(settings, file.path(qc_dir, "04_qc_settings.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(qc_dir, "04_session_info.txt"))

cat("\nScript 04 completed.\n")
cat("No source samples or features were removed.\n")
cat("QC results:", normalizePath(qc_dir), "\n")
cat("Figures:", normalizePath(fig_dir), "\n")
