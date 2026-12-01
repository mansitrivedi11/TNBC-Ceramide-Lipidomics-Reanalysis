# Data preparation and exploratory ceramide analysis
# Project: CERS2–TNBC lipidomics
# Dataset: MetaboLights MTBLS13377

options(stringsAsFactors = FALSE)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# Locate the downloaded files

data_dir <- "Data/Raw"

find_file <- function(filename) {

  paths <- c(
    file.path(data_dir, filename),
    file.path("data/raw", filename),
    filename
  )

  available <- paths[file.exists(paths)]

  if (length(available) == 0) {
    message("Select file: ", filename)
    path <- file.choose()
  } else {
    path <- available[1]
  }

  normalizePath(path, winslash = "/", mustWork = TRUE)
}

files <- list(
  samples = find_file("s_MTBLS13377.txt"),

  positive = find_file(
    "m_MTBLS13377_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv"
  ),

  negative = find_file(
    "m_MTBLS13377_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv"
  ),

  cers2 = find_file("TableS04_Lipodomic_dataset.xlsx")
)

manifest <- data.frame(
  dataset = names(files),
  path = unlist(files, use.names = FALSE)
)

write.csv(
  manifest,
  "results/input_file_manifest.csv",
  row.names = FALSE
)


# Read the MetaboLights files

read_tsv <- function(path) {
  read.delim(
    path,
    check.names = FALSE,
    quote = "",
    na.strings = c("", "NA", "NaN")
  )
}

samples <- read_tsv(files$samples)
positive <- read_tsv(files$positive)
negative <- read_tsv(files$negative)

cat("Sample metadata:", nrow(samples), "rows\n")
cat("Positive-mode features:", nrow(positive), "\n")
cat("Negative-mode features:", nrow(negative), "\n")

stopifnot(
  nrow(positive) == 5875,
  nrow(negative) == 4355
)


# Prepare sample information

metadata <- data.frame(
  sample = samples[["Sample Name"]],

  sample_type = samples[["Characteristics[Sample type]"]],

  tumour = samples[["Factor Value[Tumour type]"]],

  day = suppressWarnings(
    as.numeric(samples[["Factor Value[Time period]"]])
  ),

  preservation = samples[["Factor Value[Preservation type]"]]
)

write.csv(
  metadata,
  "results/TNBC_sample_metadata.csv",
  row.names = FALSE
)

print(table(metadata$sample_type))


# Select metastatic CAM-PDX samples from the 2024 intact-lipidomics assay

select_samples <- function(maf, mode) {

  prefix <- paste0(
    "20241025_Lipidomics_MS1_CAM_PDX_",
    ifelse(mode == "Positive", "Pos_", "Neg_")
  )

  selected <- subset(
    metadata,
    startsWith(sample, prefix) &
      sample_type == "experimental sample" &
      tumour == "Metastatic" &
      day %in% c(2, 4, 7, 9) &
      preservation %in% c("Fresh Tissue", "Cryopreservation")
  )

  selected$condition <- ifelse(
    selected$preservation == "Fresh Tissue",
    "Fresh",
    "Cryo"
  )

  selected$condition <- factor(
    selected$condition,
    levels = c("Fresh", "Cryo")
  )

  selected$day <- factor(
    selected$day,
    levels = c(2, 4, 7, 9)
  )

  if (anyDuplicated(selected$sample)) {
    stop("Duplicate sample IDs in ", mode, " mode")
  }

  if (!all(selected$sample %in% names(maf))) {
    stop("Sample names do not match the ", mode, " MAF")
  }

  # Match the sample order in the MAF intensity table

  sample_order <- names(maf)[
    names(maf) %in% selected$sample
  ]

  selected <- selected[
    match(sample_order, selected$sample),
    ,
    drop = FALSE
  ]

  rownames(selected) <- NULL

  selected
}

metadata_pos <- select_samples(positive, "Positive")
metadata_neg <- select_samples(negative, "Negative")

cat("\nPositive-mode samples:\n")
print(table(metadata_pos$day, metadata_pos$condition))

cat("\nNegative-mode samples:\n")
print(table(metadata_neg$day, metadata_neg$condition))


# Check the sample distribution across incubation days

expected <- matrix(
  c(3, 3,
    3, 3,
    5, 3,
    5, 3),
  nrow = 4,
  byrow = TRUE
)

stopifnot(
  nrow(metadata_pos) == 28,
  nrow(metadata_neg) == 28,

  all(
    unname(table(metadata_pos$day, metadata_pos$condition)) ==
      expected
  ),

  all(
    unname(table(metadata_neg$day, metadata_neg$condition)) ==
      expected
  )
)

write.csv(
  metadata_pos,
  "results/TNBC_positive_sample_metadata.csv",
  row.names = FALSE
)

write.csv(
  metadata_neg,
  "results/TNBC_negative_sample_metadata.csv",
  row.names = FALSE
)


# Identify ceramide features

extract_ceramides <- function(maf, sample_info, mode) {

  lipid_names <- trimws(
    as.character(maf$metabolite_identification)
  )

  lipid_names[is.na(lipid_names)] <- ""

  is_ceramide <- grepl(
    "^Cer([[:space:]]|\\()",
    lipid_names,
    ignore.case = TRUE
  )

  cer <- maf[is_ceramide, , drop = FALSE]

  # Keep the original MAF row number for later QC matching

  cer$feature_id <- paste0(
    mode,
    "_feature_",
    which(is_ceramide)
  )

  cer$ion_mode <- mode

  # Extract N-acyl chains only when explicitly annotated

  annotations <- as.character(cer$metabolite_identification)

  matches <- regmatches(
    annotations,
    regexec("/([0-9]+):([0-9]+)", annotations)
  )

  cer$acyl_carbon <- vapply(
    matches,
    function(x) {
      if (length(x) == 3) as.integer(x[2]) else NA_integer_
    },
    integer(1)
  )

  cer$acyl_double_bonds <- vapply(
    matches,
    function(x) {
      if (length(x) == 3) as.integer(x[3]) else NA_integer_
    },
    integer(1)
  )

  cer$chain_group <- ifelse(
    is.na(cer$acyl_carbon),
    "Unresolved",
    ifelse(cer$acyl_carbon >= 22, "C22_plus", "Below_C22")
  )

  # Ensure that the sample intensity columns are numeric

  for (id in sample_info$sample) {
    cer[[id]] <- suppressWarnings(
      as.numeric(cer[[id]])
    )
  }

  cer
}

cer_pos <- extract_ceramides(
  positive,
  metadata_pos,
  "Positive"
)

cer_neg <- extract_ceramides(
  negative,
  metadata_neg,
  "Negative"
)

cat("\nCeramide features identified:\n")
cat("Positive:", nrow(cer_pos), "\n")
cat("Negative:", nrow(cer_neg), "\n")


# Summarize ceramide annotations

annotation_summary <- data.frame(
  ion_mode = c("Positive", "Negative"),

  total_ceramide_features = c(
    nrow(cer_pos),
    nrow(cer_neg)
  ),

  resolved_acyl_chain = c(
    sum(!is.na(cer_pos$acyl_carbon)),
    sum(!is.na(cer_neg$acyl_carbon))
  ),

  C22_plus_features = c(
    sum(cer_pos$chain_group == "C22_plus"),
    sum(cer_neg$chain_group == "C22_plus")
  )
)

write.csv(
  annotation_summary,
  "results/ceramide_annotation_summary.csv",
  row.names = FALSE
)


# Exploratory comparison of fresh and cryopreserved samples
# The final QC-filtered analysis is performed in Scripts 04–05

analyze_ceramides <- function(cer, sample_info) {

  results <- vector("list", nrow(cer))

  for (i in seq_len(nrow(cer))) {

    values <- as.numeric(
      unlist(
        cer[i, sample_info$sample, drop = FALSE],
        use.names = FALSE
      )
    )

    dat <- sample_info
    dat$intensity <- values

    dat <- dat[
      is.finite(dat$intensity) & dat$intensity > 0,
      ,
      drop = FALSE
    ]

    counts <- table(
      factor(dat$condition, levels = c("Fresh", "Cryo"))
    )

    if (
      nrow(dat) < 12 ||
      any(counts < 4) ||
      length(unique(dat$day)) < 2
    ) {
      next
    }

    dat$log2_intensity <- log2(dat$intensity)

    fit <- tryCatch(
      lm(log2_intensity ~ condition + day, data = dat),
      error = function(e) NULL
    )

    if (is.null(fit)) next

    coefficients <- summary(fit)$coefficients

    if (!"conditionCryo" %in% rownames(coefficients)) {
      next
    }

    log2fc <- coefficients["conditionCryo", "Estimate"]
    p_value <- coefficients["conditionCryo", "Pr(>|t|)"]

    if (!is.finite(log2fc) || !is.finite(p_value)) {
      next
    }

    results[[i]] <- data.frame(
      feature_id = cer$feature_id[i],
      lipid = cer$metabolite_identification[i],
      ion_mode = cer$ion_mode[i],

      mz = cer$mass_to_charge[i],
      retention_time = cer$retention_time[i],

      acyl_carbon = cer$acyl_carbon[i],
      acyl_double_bonds = cer$acyl_double_bonds[i],
      chain_group = cer$chain_group[i],

      n_fresh = as.integer(counts["Fresh"]),
      n_cryo = as.integer(counts["Cryo"]),

      log2_fold_change = log2fc,
      fold_change = 2^log2fc,
      p_value = p_value
    )
  }

  results <- Filter(Negate(is.null), results)

  if (length(results) == 0) {
    stop("No ceramide features could be analyzed")
  }

  results <- do.call(rbind, results)

  results$fdr <- p.adjust(
    results$p_value,
    method = "BH"
  )

  results <- results[
    order(results$p_value),
    ,
    drop = FALSE
  ]

  rownames(results) <- NULL

  results
}

results_pos <- analyze_ceramides(
  cer_pos,
  metadata_pos
)

results_neg <- analyze_ceramides(
  cer_neg,
  metadata_neg
)

write.csv(
  results_pos,
  "results/TNBC_positive_ceramide_exploratory.csv",
  row.names = FALSE
)

write.csv(
  results_neg,
  "results/TNBC_negative_ceramide_exploratory.csv",
  row.names = FALSE
)


# List ceramides with N-acyl chains relevant to the CERS2 comparison

target_chains <- c(16, 18, 20, 22, 24, 26)

make_inventory <- function(cer) {

  selected <- cer[
    !is.na(cer$acyl_carbon) &
      cer$acyl_carbon %in% target_chains,
    ,
    drop = FALSE
  ]

  data.frame(
    feature_id = selected$feature_id,
    lipid = selected$metabolite_identification,
    ion_mode = selected$ion_mode,

    acyl_carbon = selected$acyl_carbon,
    acyl_double_bonds = selected$acyl_double_bonds,

    mz = selected$mass_to_charge,
    retention_time = selected$retention_time
  )
}

target_inventory <- rbind(
  make_inventory(cer_pos),
  make_inventory(cer_neg)
)

write.csv(
  target_inventory,
  "results/TNBC_target_ceramide_inventory.csv",
  row.names = FALSE
)


# Record the R environment

writeLines(
  capture.output(sessionInfo()),
  "results/session_info.txt"
)


# Final checks

cat("\nScript 01 completed.\n")

cat("Positive-mode features tested:", nrow(results_pos), "\n")
cat("Negative-mode features tested:", nrow(results_neg), "\n")

cat(
  "Results saved in:",
  normalizePath("results", winslash = "/"),
  "\n"
)
