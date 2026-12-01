# Script 02: CERS2 knockout reference analysis
# Project: CERS2–TNBC lipidomics
#
# Examines lipid changes in CERS2 knockout experiments from Spiegel et al. (2022)
# (gene-trap and deletion kept separate) and compares directionality against
# exploratory TNBC ceramide results from Script 01.

library(readxl)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

manifest_file <- "results/input_file_manifest.csv"
if (!file.exists(manifest_file)) {
  stop("Input manifest missing. Run Script 01 first.")
}

manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
if (!all(c("dataset", "path") %in% names(manifest))) {
  stop("Unexpected columns in the input manifest.")
}

cers2_file <- manifest$path[!is.na(manifest$dataset) & manifest$dataset == "cers2"]
if (length(cers2_file) != 1 || is.na(cers2_file) || !nzchar(cers2_file)) {
  stop("CERS2 workbook not uniquely identified in the manifest.")
}
if (!file.exists(cers2_file)) {
  message("Select the CERS2 reference workbook.")
  cers2_file <- file.choose()
}
cat("CERS2 reference:", cers2_file, "\n")

read_experiment <- function(sheet) {
  data <- as.data.frame(
    read_excel(cers2_file, sheet = sheet, .name_repair = "minimal"),
    check.names = FALSE
  )
  required <- c("ID", "gene", "clone", "growth_state", "method", "genotype", "cell_type")
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop("Missing columns in ", sheet, ": ", paste(missing, collapse = ", "))
  }
  data
}

gene_trap <- read_experiment("gene trap 20%")
deletion <- read_experiment("deletion 80%")

select_groups <- function(data, method, growth_state) {
  keep <- !is.na(data$cell_type) & !is.na(data$method) &
    !is.na(data$growth_state) & !is.na(data$gene) &
    data$cell_type == "HCT116" &
    data$method == method &
    data$growth_state == growth_state &
    data$gene %in% c("WT", "AAVS1_Con", "CERS2")
  
  selected <- data[keep, , drop = FALSE]
  if (nrow(selected) == 0) {
    stop("No matching samples found for ", method)
  }
  selected$group <- ifelse(selected$gene == "CERS2", "CERS2_KO",
                           ifelse(selected$gene == "WT", "WT", "AAVS1"))
  selected
}

gene_trap <- select_groups(gene_trap, "gene trap", "20%")
deletion <- select_groups(deletion, "deletion", "80%")

cat("\nGene-trap samples:\n")
print(table(gene_trap$group, gene_trap$clone, useNA = "ifany"))
cat("\nDeletion samples:\n")
print(table(deletion$group, deletion$clone, useNA = "ifany"))

check_design <- function(data, expected_clones) {
  groups <- table(data$group)
  if (!all(c("WT", "AAVS1", "CERS2_KO") %in% names(groups))) {
    stop("One or more experimental groups are missing.")
  }
  if (groups["WT"] != 3 || groups["AAVS1"] != 3) {
    stop("Unexpected number of control samples.")
  }
  
  ko_data <- data[data$group == "CERS2_KO", , drop = FALSE]
  if (anyNA(ko_data$clone)) {
    stop("Missing clone identifiers in knockout samples.")
  }
  
  ko_clones <- sort(unique(as.character(ko_data$clone)))
  if (!identical(ko_clones, sort(expected_clones))) {
    stop("Unexpected knockout clones. Found: ", paste(ko_clones, collapse = ", "))
  }
  
  clone_counts <- table(as.character(ko_data$clone))
  if (any(clone_counts[expected_clones] < 2)) {
    stop("Insufficient knockout replicates in one or more clones.")
  }
  if (anyDuplicated(data$ID)) {
    stop("Duplicate sample IDs found in the experiment.")
  }
  cat("Design verified:", length(ko_clones), "knockout clone(s)\n")
}

check_design(gene_trap, "H09")
check_design(deletion, c("A10", "B11"))

get_lipids <- function(data) {
  grep("^(Cer|SM) [0-9]+:[0-9]+;[0-9]+$", names(data), value = TRUE)
}

cat("\nGene-trap lipids:", length(get_lipids(gene_trap)), "\n")
cat("Deletion lipids:", length(get_lipids(deletion)), "\n")

# Exclude zeros and NAs rather than imputing
mean_signal <- function(x, min_n = 2) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x) & x > 0]
  if (length(x) < min_n) return(NA_real_)
  mean(x)
}

# Summarize each KO clone separately before averaging so clones with more
# measurements don't get extra weight. Also stores per-clone ratios.
calculate_signature <- function(data, experiment) {
  lipids <- get_lipids(data)
  ko_clones <- unique(na.omit(as.character(data$clone[data$group == "CERS2_KO"])))
  
  signatures <- vector("list", length(lipids))
  clone_results <- list()
  
  for (i in seq_along(lipids)) {
    lipid <- lipids[i]
    signal <- suppressWarnings(as.numeric(data[[lipid]]))
    
    wt_mean <- mean_signal(signal[data$group == "WT"])
    control_mean <- mean_signal(signal[data$group == "AAVS1"])
    
    clone_means <- vapply(ko_clones, function(clone) {
      mean_signal(signal[data$group == "CERS2_KO" & data$clone == clone])
    }, numeric(1))
    
    for (clone in ko_clones) {
      c_mean <- unname(clone_means[clone])
      c_ratio <- if (is.finite(c_mean) && is.finite(wt_mean) && wt_mean > 0) c_mean / wt_mean else NA_real_
      clone_results[[length(clone_results) + 1]] <- data.frame(
        clone = clone,
        lipid = lipid,
        ko_over_wt = c_ratio
      )
    }
    
    ko_mean <- if (all(is.finite(clone_means))) mean(clone_means) else NA_real_
    ratio_wt <- if (is.finite(ko_mean) && is.finite(wt_mean) && wt_mean > 0) ko_mean / wt_mean else NA_real_
    ratio_control <- if (is.finite(ko_mean) && is.finite(control_mean) && control_mean > 0) ko_mean / control_mean else NA_real_
    
    parts <- regmatches(lipid, regexec("^(Cer|SM) ([0-9]+):([0-9]+);([0-9]+)$", lipid))[[1]]
    if (length(parts) != 5) next
    
    signatures[[i]] <- data.frame(
      experiment = experiment,
      lipid = lipid,
      lipid_class = parts[2],
      total_carbon = as.integer(parts[3]),
      total_double_bonds = as.integer(parts[4]),
      oxygen_count = as.integer(parts[5]),
      wt_mean = wt_mean,
      aavs1_mean = control_mean,
      ko_mean = ko_mean,
      ko_over_wt = ratio_wt,
      ko_over_aavs1 = ratio_control,
      log2fc_wt = if (is.finite(ratio_wt) && ratio_wt > 0) log2(ratio_wt) else NA_real_,
      log2fc_aavs1 = if (is.finite(ratio_control) && ratio_control > 0) log2(ratio_control) else NA_real_,
      n_ko_clones = length(ko_clones)
    )
  }
  
  signatures <- Filter(Negate(is.null), signatures)
  if (length(signatures) == 0) {
    stop("No valid lipid measurements were found.")
  }
  
  signature_table <- do.call(rbind, signatures)
  clone_table <- do.call(rbind, clone_results)
  rownames(signature_table) <- NULL
  rownames(clone_table) <- NULL
  
  list(signature = signature_table, clones = clone_table)
}

trap_results <- calculate_signature(gene_trap, "gene_trap_20")
deletion_results <- calculate_signature(deletion, "deletion_80")

signature_trap <- trap_results$signature
signature_deletion <- deletion_results$signature

write.csv(signature_trap, "results/CERS2_gene_trap_signature.csv", row.names = FALSE)
write.csv(signature_deletion, "results/CERS2_deletion_signature.csv", row.names = FALSE)
write.csv(deletion_results$clones, "results/CERS2_deletion_clone_checks.csv", row.names = FALSE)

# Compare against exploratory TNBC results from Script 01
tnbc_files <- c(
  "results/TNBC_positive_ceramide_exploratory.csv",
  "results/TNBC_negative_ceramide_exploratory.csv"
)
missing_files <- tnbc_files[!file.exists(tnbc_files)]
if (length(missing_files) > 0) {
  stop("Missing TNBC results: ", paste(missing_files, collapse = ", "), ". Run Script 01 first.")
}

tnbc <- rbind(
  read.csv(tnbc_files[1], stringsAsFactors = FALSE),
  read.csv(tnbc_files[2], stringsAsFactors = FALSE)
)

required_tnbc <- c("feature_id", "lipid", "ion_mode", "log2_fold_change")
missing_columns <- setdiff(required_tnbc, names(tnbc))
if (length(missing_columns) > 0) {
  stop("Missing columns in TNBC results: ", paste(missing_columns, collapse = ", "))
}

# Collapse explicit acyl chains to total composition (e.g. Cer 18:1;2O/24:0 -> Cer 42:1;2).

get_total_composition <- function(annotation) {
  if (is.na(annotation)) return(NA_character_)
  annotation <- trimws(as.character(annotation))
  parts <- regmatches(
    annotation,
    regexec("^Cer\\s+([0-9]+):([0-9]+);2O/([0-9]+):([0-9]+)$", annotation, perl = TRUE)
  )[[1]]
  if (length(parts) != 5) return(NA_character_)
  
  carbon <- as.integer(parts[2]) + as.integer(parts[4])
  double_bonds <- as.integer(parts[3]) + as.integer(parts[5])
  paste0("Cer ", carbon, ":", double_bonds, ";2")
}

tnbc$total_composition <- vapply(tnbc$lipid, get_total_composition, character(1))
write.csv(tnbc, "results/TNBC_ceramide_total_compositions.csv", row.names = FALSE)

# Retaining repeated LC-MS features separately since molecular identities aren't resolved yet
comparison <- merge(
  tnbc,
  signature_deletion[, c("lipid", "ko_over_wt", "ko_over_aavs1", "log2fc_wt", "log2fc_aavs1")],
  by.x = "total_composition",
  by.y = "lipid",
  all = FALSE
)
if (nrow(comparison) == 0) {
  stop("No matching lipid compositions were found.")
}

comparison$same_direction_wt <- with(comparison, ifelse(
  is.finite(log2_fold_change) & is.finite(log2fc_wt),
  sign(log2_fold_change) == sign(log2fc_wt),
  NA
))
comparison$same_direction_aavs1 <- with(comparison, ifelse(
  is.finite(log2_fold_change) & is.finite(log2fc_aavs1),
  sign(log2_fold_change) == sign(log2fc_aavs1),
  NA
))

write.csv(comparison, "results/CERS2_TNBC_feature_comparison.csv", row.names = FALSE)

cat("\nCross-study matching check:\n")
cat("Matched features:", nrow(comparison), "\n")
cat("Unique compositions:", length(unique(comparison$total_composition)), "\n")

target_lipids <- c("Cer 34:1;2", "Cer 42:1;2", "Cer 42:2;2", "SM 34:1;2", "SM 42:1;2", "SM 42:2;2")

cat("\nGene-trap reference:\n")
print(signature_trap[signature_trap$lipid %in% target_lipids, c("lipid", "ko_over_wt", "ko_over_aavs1")], row.names = FALSE)

cat("\nDeletion reference:\n")
