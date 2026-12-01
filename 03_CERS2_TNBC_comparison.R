# CERS2 knockout and TNBC comparison
# Project: CERS2–TNBC lipidomics
#
# Compares lipid changes in the CERS2 knockout experiments with
# the exploratory TNBC cryopreservation results from Script 02.
# Comparisons are based on effect direction, not pooled intensities.

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)


files <- c(
  deletion = "results/CERS2_deletion_signature.csv",
  gene_trap = "results/CERS2_gene_trap_signature.csv",
  clones = "results/CERS2_deletion_clone_checks.csv",
  tnbc = "results/CERS2_TNBC_feature_comparison.csv"
)

missing_files <- files[!file.exists(files)]
if (length(missing_files) > 0) stop("Missing Script 02 files: ", paste(missing_files, collapse = ", "))

deletion <- read.csv(files["deletion"], stringsAsFactors = FALSE)
gene_trap <- read.csv(files["gene_trap"], stringsAsFactors = FALSE)
clones <- read.csv(files["clones"], stringsAsFactors = FALSE)
tnbc <- read.csv(files["tnbc"], stringsAsFactors = FALSE)

check_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) stop(label, " is missing: ", paste(missing, collapse = ", "))
}

check_columns(tnbc, c("total_composition", "feature_id", "ion_mode", "log2_fold_change"), "TNBC table")
check_columns(deletion, c("lipid", "log2fc_wt", "log2fc_aavs1"), "Deletion table")
check_columns(gene_trap, c("lipid", "log2fc_wt", "log2fc_aavs1"), "Gene-trap table")
check_columns(clones, c("clone", "lipid", "ko_over_wt"), "Clone table")

cat("Matched TNBC features:", nrow(tnbc), "\n")
cat("Matched compositions:", length(unique(tnbc$total_composition)), "\n")


# Summarize repeated features within each ionization mode
# Several LC-MS features can share an annotation. Their median
# effect is a descriptive summary, not a molecular concentration.

valid <- tnbc[
  !is.na(tnbc$total_composition) &
    !is.na(tnbc$ion_mode) &
    is.finite(tnbc$log2_fold_change),
  ,
  drop = FALSE
]

if (nrow(valid) == 0) stop("No valid TNBC effects found.")

groups <- split(valid, interaction(valid$total_composition, valid$ion_mode, drop = TRUE))

summarize_features <- function(data) {
  effects <- data$log2_fold_change

  data.frame(
    total_composition = data$total_composition[1],
    ion_mode = data$ion_mode[1],
    n_features = length(effects),
    median_log2fc = median(effects),
    minimum_log2fc = min(effects),
    maximum_log2fc = max(effects),
    same_feature_direction = all(effects > 0) || all(effects < 0),
    feature_ids = paste(data$feature_id, collapse = "; "),
    stringsAsFactors = FALSE
  )
}

mode_summary <- do.call(rbind, lapply(groups, summarize_features))
rownames(mode_summary) <- NULL

write.csv(mode_summary, "results/03_TNBC_composition_by_mode.csv", row.names = FALSE)

cat("Composition-by-mode rows:", nrow(mode_summary), "\n")

# Compare positive and negative ionization modes

compositions <- unique(mode_summary$total_composition)

get_mode_effect <- function(data, mode) {
  values <- data$median_log2fc[data$ion_mode == mode]
  if (length(values) == 1 && is.finite(values)) return(values)
  NA_real_
}

composition_results <- lapply(compositions, function(lipid) {

  rows <- mode_summary[mode_summary$total_composition == lipid, , drop = FALSE]

  pos_fc <- get_mode_effect(rows, "Positive")
  neg_fc <- get_mode_effect(rows, "Negative")

  both_modes <- is.finite(pos_fc) && is.finite(neg_fc)
  ion_agreement <- if (both_modes) sign(pos_fc) == sign(neg_fc) else NA

  # Negative mode is preferred when available for consistency.
  # This does not imply that it is more reliable for every lipid.

  representative <- if (is.finite(neg_fc)) neg_fc else pos_fc

  data.frame(
    lipid = lipid,
    positive_log2fc = pos_fc,
    negative_log2fc = neg_fc,
    both_modes = both_modes,
    ion_direction_agrees = ion_agreement,
    representative_tnbc_log2fc = representative,
    n_total_features = sum(rows$n_features)
  )
})

composition_table <- do.call(rbind, composition_results)

# Add the two CERS2 knockout reference experiments

deletion_ref <- deletion[, c("lipid", "log2fc_wt", "log2fc_aavs1")]
names(deletion_ref)[2:3] <- c("deletion_log2fc_wt", "deletion_log2fc_aavs1")

trap_ref <- gene_trap[, c("lipid", "log2fc_wt", "log2fc_aavs1")]
names(trap_ref)[2:3] <- c("trap_log2fc_wt", "trap_log2fc_aavs1")

combined <- merge(composition_table, deletion_ref, by = "lipid", all.x = TRUE)
combined <- merge(combined, trap_ref, by = "lipid", all.x = TRUE)

combined$reference_agreement <- with(combined, ifelse(
  is.finite(deletion_log2fc_wt) & is.finite(trap_log2fc_wt),
  sign(deletion_log2fc_wt) == sign(trap_log2fc_wt),
  NA
))

# Check whether the two deletion clones show similar changes

if (anyDuplicated(clones[c("lipid", "clone")])) {
  stop("Duplicate lipid-clone combinations found.")
}

clone_wide <- reshape(clones, idvar = "lipid", timevar = "clone", direction = "wide")
combined <- merge(combined, clone_wide, by = "lipid", all.x = TRUE)

clone_columns <- c("ko_over_wt.A10", "ko_over_wt.B11")

if (all(clone_columns %in% names(combined))) {

  combined$clones_agree <- with(combined, ifelse(
    is.finite(ko_over_wt.A10) & is.finite(ko_over_wt.B11) &
      ko_over_wt.A10 > 0 & ko_over_wt.B11 > 0,
    sign(log2(ko_over_wt.A10)) == sign(log2(ko_over_wt.B11)),
    NA
  ))

} else {
  combined$clones_agree <- NA
}

# Compare TNBC effects with CERS2 deletion effects

combined$matches_deletion <- with(combined, ifelse(
  is.finite(representative_tnbc_log2fc) & is.finite(deletion_log2fc_wt),
  sign(representative_tnbc_log2fc) == sign(deletion_log2fc_wt),
  NA
))

# A conservative consistency screen:
# Both knockout experiments and deletion clones must agree.
# If both ion modes are present, their effect directions must agree.

eligible <- combined[
  !is.na(combined$reference_agreement) & combined$reference_agreement &
    !is.na(combined$clones_agree) & combined$clones_agree &
    (!combined$both_modes |
       (!is.na(combined$ion_direction_agrees) & combined$ion_direction_agrees)),
  ,
  drop = FALSE
]

cat("\nCross-study summary\n")
cat("All matched compositions:", nrow(combined), "\n")
cat("Present in both ion modes:", sum(combined$both_modes), "\n")
cat("Ion-mode agreements:", sum(combined$ion_direction_agrees, na.rm = TRUE), "\n")
cat("Reference experiment agreements:", sum(combined$reference_agreement, na.rm = TRUE), "\n")
cat("Compositions passing consistency checks:", nrow(eligible), "\n")

if (nrow(eligible) > 0) {
  cat(
    "Matches to CERS2 deletion:", sum(eligible$matches_deletion, na.rm = TRUE),
    "of", sum(!is.na(eligible$matches_deletion)), "\n"
  )
}


# Explore correlation across matched lipid compositions
# These are not biological replicates, so no correlation p-value
# is used to support a biological conclusion.

complete <- combined[
  is.finite(combined$representative_tnbc_log2fc) &
    is.finite(combined$deletion_log2fc_wt),
  ,
  drop = FALSE
]

if (nrow(complete) >= 4) {

  rho <- cor(
    complete$representative_tnbc_log2fc,
    complete$deletion_log2fc_wt,
    method = "spearman"
  )

  cat("\nExploratory Spearman rho:", round(rho, 3), "\n")
  cat("Compositions included:", nrow(complete), "\n")

} else {
  cat("\nToo few compositions for correlation.\n")
}

write.csv(combined, "results/03_CERS2_TNBC_composition_comparison.csv", row.names = FALSE)
write.csv(eligible, "results/03_consistency_screened_compositions.csv", row.names = FALSE)


if (nrow(complete) >= 2) {

  png("figures/03_CERS2_vs_TNBC_scatter.png", width = 1100, height = 900, res = 140)

  plot(
    complete$deletion_log2fc_wt,
    complete$representative_tnbc_log2fc,
    pch = 19,
    xlab = "CERS2 deletion: log2(KO / WT)",
    ylab = "TNBC: log2(Cryopreserved / Fresh)",
    main = "Cross-study ceramide comparison"
  )

  abline(h = 0, lty = 2)
  abline(v = 0, lty = 2)

  text(
    complete$deletion_log2fc_wt,
    complete$representative_tnbc_log2fc,
    labels = complete$lipid,
    pos = 3,
    cex = 0.65
  )

  dev.off()
}


notes <- c(
  "Script 03: Interpretation and limitations",
  "",
  "TNBC effects come from exploratory, unnormalized models.",
  "Lipid annotations are putative and may include structural isomers.",
  "Repeated LC-MS features are not independent molecular identifications.",
  "The median effect is descriptive, not a validated lipid abundance.",
  "Sample intensities were not pooled across studies.",
  "HCT116 cells and TNBC CAM-PDX samples are different biological systems.",
  "Gene-trap and deletion experiments were analyzed separately.",
  "Deletion clone effects were checked individually.",
  "Neither CERS2 nor ELOVL1 activity was measured in the TNBC samples.",
  "",
  "Matching effect directions do not establish a shared mechanism.",
  "Different directions do not rule out all context-dependent CERS2 effects."
)

writeLines(notes, "results/03_interpretation_limitations.txt")
writeLines(capture.output(sessionInfo()), "results/03_session_info.txt")

cat("Results saved in results/ and figures/.\n")
