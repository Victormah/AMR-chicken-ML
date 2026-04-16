# ============================================================================
# Integrating Machine Learning and Network Analysis to Prioritize ARGs
# Author : Tanakamol Mahawan DVM.PhD. 
# Email : m.tanakamol@gmail.com
# ----------------------------------------------------------------------------

# Purpose:
#   1) Preprocess chicken-associated metagenomic ARG data
#   2) Select indicator ARGs with repeated Boruta feature selection
#   3) Evaluate RF, SVM, and XGBoost models for ARG burden reconstruction
#   4) Build a multilayer ARG network from high-performance sources
#   5) Identify keystone ARGs and assign risk tiers (optional manual scores)

# IMPORTANT
# - This script is organized to follow the manuscript Methods/Results structure.
# - It avoids interactive-only commands (e.g. View()) and hard-coded local paths.
# - Package installation is NOT done automatically in the script, which is better
#   practice for GitHub and manuscript sharing.
# - Some downstream steps (risk tiering, Sankey plot) require curated annotation
#   tables and/or manual scores prepared outside the script.
# ============================================================================

# =============================
# 0) User configuration
# =============================
config <- list(
  counts_file = "ARG.tsv",                    # long-format ARG counts
  metadata_file = "metadata.tsv",             # sample metadata
  annotation_file = "AMRgenelist_mapped.xlsx",# ARG annotation / CARD mapping
  risk_scores_file = "risk_scores.csv",       # optional manual keystone scoring
  output_dir = "results",
  target_sources = c("Chicken", "Compost", "Feces", "Food", "Wastewater"),
  min_samples_per_source = 60,
  train_fraction = 0.80,
  n_boruta_runs = 50,
  boruta_min_frequency = 25,
  cv_folds = 5,
  cv_repeats = 50,
  network_r2_threshold = 0.80,
  clr_pseudocount = 1e-06,
  random_seed = 123
)

if (!dir.exists(config$output_dir)) dir.create(config$output_dir, recursive = TRUE)

# =============================
# 1) Package checks and loading
# =============================
required_pkgs <- c(
  "dplyr", "tidyr", "readr", "readxl", "stringr", "purrr", "tibble",
  "caret", "Boruta", "randomForest", "e1071", "xgboost", "compositions",
  "igraph", "ggraph", "ggplot2", "patchwork", "scales", "htmlwidgets",
  "networkD3"
)

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Please install these packages before running the script: ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(stringr)
  library(purrr)
  library(tibble)
  library(caret)
  library(Boruta)
  library(randomForest)
  library(e1071)
  library(xgboost)
  library(compositions)
  library(igraph)
  library(ggraph)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(htmlwidgets)
  library(networkD3)
})

set.seed(config$random_seed)

# =============================
# 2) Helper functions
# =============================

# Standardize source labels so the script matches the manuscript terminology.
standardise_source <- function(x) {
  x <- str_to_lower(str_trim(as.character(x)))
  case_when(
    x %in% c("chicken", "chicken metagenome") ~ "Chicken",
    x %in% c("compost", "compost metagenome") ~ "Compost",
    x %in% c("feces", "faeces", "feces metagenome", "faeces metagenome") ~ "Feces",
    x %in% c("food", "food metagenome") ~ "Food",
    x %in% c("wastewater", "waste", "wastewater metagenome") ~ "Wastewater",
    TRUE ~ tools::toTitleCase(x)
  )
}

# Pick the first matching column name from a list of candidates.
pick_col <- function(df, candidates, required = TRUE) {
  matched <- intersect(candidates, colnames(df))
  if (length(matched) == 0) {
    if (required) {
      stop("Required column not found. Tried: ", paste(candidates, collapse = ", "))
    } else {
      return(NA_character_)
    }
  }
  matched[1]
}

# Confidence interval summary for manuscript-style reporting.
mean_ci95 <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n == 0) return(tibble(mean = NA_real_, lower = NA_real_, upper = NA_real_))
  se <- stats::sd(x) / sqrt(n)
  ci <- 1.96 * se
  tibble(mean = mean(x), lower = mean(x) - ci, upper = mean(x) + ci)
}

rmse_vec <- function(actual, pred) sqrt(mean((actual - pred)^2))

r2_vec <- function(actual, pred) {
  ss_res <- sum((actual - pred)^2)
  ss_tot <- sum((actual - mean(actual))^2)
  if (ss_tot == 0) return(NA_real_)
  1 - ss_res / ss_tot
}

# Create pairwise gene-gene edges within each grouping variable.
create_pairwise_edges <- function(df, group_col, gene_col = "gene_original", layer_name) {
  group_sym <- rlang::sym(group_col)
  gene_sym <- rlang::sym(gene_col)

  pair_df <- df %>%
    filter(!is.na(!!group_sym), !is.na(!!gene_sym), !!gene_sym != "") %>%
    group_by(!!group_sym) %>%
    summarise(genes = list(sort(unique(!!gene_sym))), .groups = "drop") %>%
    filter(lengths(genes) >= 2) %>%
    mutate(
      pairs = purrr::map(
        genes,
        ~ as.data.frame(t(combn(.x, 2)), stringsAsFactors = FALSE) %>%
          stats::setNames(c("from", "to"))
      )
    ) %>%
    select(pairs) %>%
    tidyr::unnest(cols = c(pairs))

  pair_df %>%
    count(from, to, name = "weight") %>%
    mutate(layer = layer_name)
}

# Repeated Boruta on the training set.
run_boruta_repeated <- function(train_df, feature_cols, response_col, n_runs, min_frequency) {
  boruta_hits <- character(0)

  model_df <- train_df[, c(feature_cols, response_col), drop = FALSE]
  model_df <- as.data.frame(model_df)

  for (i in seq_len(n_runs)) {
    set.seed(i)
    boruta_fit <- Boruta::Boruta(
      x = model_df[, feature_cols, drop = FALSE],
      y = model_df[[response_col]],
      doTrace = 0,
      maxRuns = 100
    )
    selected <- Boruta::getSelectedAttributes(boruta_fit, withTentative = FALSE)
    boruta_hits <- c(boruta_hits, selected)
  }

  boruta_freq <- sort(table(boruta_hits), decreasing = TRUE)
  selected_final <- names(boruta_freq)[boruta_freq >= min_frequency]

  list(
    frequency = tibble(feature_safe = names(boruta_freq), boruta_frequency = as.integer(boruta_freq)),
    selected_features = selected_final
  )
}

# Manual repeated CV so the workflow is explicit and easy to audit.
run_repeated_cv_models <- function(train_df, feature_cols, response_col, fold_col, n_folds, n_repeats) {
  if (length(feature_cols) == 0) {
    stop("No selected features available for model evaluation.")
  }

  results <- vector("list", length = n_repeats * n_folds * 3)
  idx <- 1L

  for (rep_id in seq_len(n_repeats)) {
    set.seed(1000 + rep_id)
    folds <- caret::createFolds(train_df[[fold_col]], k = n_folds, returnTrain = FALSE)

    for (fold_id in seq_along(folds)) {
      test_idx <- folds[[fold_id]]
      train_fold <- train_df[-test_idx, , drop = FALSE]
      test_fold  <- train_df[test_idx, , drop = FALSE]

      x_train <- as.matrix(train_fold[, feature_cols, drop = FALSE])
      y_train <- train_fold[[response_col]]
      x_test  <- as.matrix(test_fold[, feature_cols, drop = FALSE])
      y_test  <- test_fold[[response_col]]

      # Random Forest
      rf_fit <- randomForest::randomForest(x = x_train, y = y_train, importance = TRUE)
      rf_pred <- as.numeric(stats::predict(rf_fit, newdata = x_test))
      results[[idx]] <- tibble(
        repeat_id = rep_id,
        fold_id = fold_id,
        model = "RF",
        RMSE = rmse_vec(y_test, rf_pred),
        R2 = r2_vec(y_test, rf_pred)
      )
      idx <- idx + 1L

      # SVM regression
      svm_fit <- e1071::svm(x = x_train, y = y_train, type = "eps-regression")
      svm_pred <- as.numeric(stats::predict(svm_fit, newdata = x_test))
      results[[idx]] <- tibble(
        repeat_id = rep_id,
        fold_id = fold_id,
        model = "SVM",
        RMSE = rmse_vec(y_test, svm_pred),
        R2 = r2_vec(y_test, svm_pred)
      )
      idx <- idx + 1L

      # XGBoost regression
      dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)
      dtest  <- xgboost::xgb.DMatrix(data = x_test)
      xgb_fit <- xgboost::xgb.train(
        params = list(
          objective = "reg:squarederror",
          eval_metric = "rmse",
          eta = 0.10,
          max_depth = 6,
          subsample = 0.80,
          colsample_bytree = 0.80
        ),
        data = dtrain,
        nrounds = 100,
        verbose = 0
      )
      xgb_pred <- as.numeric(stats::predict(xgb_fit, newdata = dtest))
      results[[idx]] <- tibble(
        repeat_id = rep_id,
        fold_id = fold_id,
        model = "XGB",
        RMSE = rmse_vec(y_test, xgb_pred),
        R2 = r2_vec(y_test, xgb_pred)
      )
      idx <- idx + 1L
    }
  }

  bind_rows(results)
}

summarise_cv_results <- function(cv_results) {
  rmse_summary <- cv_results %>%
    group_by(model) %>%
    summarise(stats = list(mean_ci95(RMSE)), .groups = "drop") %>%
    tidyr::unnest_wider(stats, names_sep = "_") %>%
    rename(RMSE_mean = stats_mean, RMSE_lower = stats_lower, RMSE_upper = stats_upper)

  r2_summary <- cv_results %>%
    group_by(model) %>%
    summarise(stats = list(mean_ci95(R2)), .groups = "drop") %>%
    tidyr::unnest_wider(stats, names_sep = "_") %>%
    rename(R2_mean = stats_mean, R2_lower = stats_lower, R2_upper = stats_upper)

  left_join(rmse_summary, r2_summary, by = "model")
}

# Optional final fit on the training set, evaluated on the held-out test set.
fit_models_and_predict_test <- function(train_df, test_df, feature_cols, response_col) {
  x_train <- as.matrix(train_df[, feature_cols, drop = FALSE])
  y_train <- train_df[[response_col]]
  x_test  <- as.matrix(test_df[, feature_cols, drop = FALSE])
  y_test  <- test_df[[response_col]]

  out <- list()

  rf_fit <- randomForest::randomForest(x = x_train, y = y_train, importance = TRUE)
  rf_pred <- as.numeric(stats::predict(rf_fit, newdata = x_test))
  out$RF <- list(
    fit = rf_fit,
    predictions = tibble(model = "RF", actual = y_test, predicted = rf_pred),
    metrics = tibble(model = "RF", RMSE = rmse_vec(y_test, rf_pred), R2 = r2_vec(y_test, rf_pred))
  )

  svm_fit <- e1071::svm(x = x_train, y = y_train, type = "eps-regression")
  svm_pred <- as.numeric(stats::predict(svm_fit, newdata = x_test))
  out$SVM <- list(
    fit = svm_fit,
    predictions = tibble(model = "SVM", actual = y_test, predicted = svm_pred),
    metrics = tibble(model = "SVM", RMSE = rmse_vec(y_test, svm_pred), R2 = r2_vec(y_test, svm_pred))
  )

  dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)
  dtest  <- xgboost::xgb.DMatrix(data = x_test)
  xgb_fit <- xgboost::xgb.train(
    params = list(
      objective = "reg:squarederror",
      eval_metric = "rmse",
      eta = 0.10,
      max_depth = 6,
      subsample = 0.80,
      colsample_bytree = 0.80
    ),
    data = dtrain,
    nrounds = 100,
    verbose = 0
  )
  xgb_pred <- as.numeric(stats::predict(xgb_fit, newdata = dtest))
  out$XGB <- list(
    fit = xgb_fit,
    predictions = tibble(model = "XGB", actual = y_test, predicted = xgb_pred),
    metrics = tibble(model = "XGB", RMSE = rmse_vec(y_test, xgb_pred), R2 = r2_vec(y_test, xgb_pred))
  )

  out
}

# Risk tiering follows the manuscript definition: (M + C + P) / 9.
assign_risk_tier <- function(df) {
  df %>%
    mutate(
      composite_score = (mobility + clinical_impact + prevalence) / 9,
      risk_tier = case_when(
        composite_score < 0.25 ~ 1L,
        composite_score < 0.50 ~ 2L,
        composite_score < 0.90 ~ 3L,
        TRUE ~ 4L
      )
    )
}

# =============================
# 3) Read input tables
# =============================
message("Reading input files...")

# Expected long-format ARG count table.
counts_raw <- readr::read_tsv(config$counts_file, show_col_types = FALSE)
metadata_raw <- readr::read_tsv(config$metadata_file, show_col_types = FALSE)
annotation_raw <- readxl::read_excel(config$annotation_file)

sample_col_counts <- pick_col(counts_raw, c("sample_accession", "sample_id", "Sample", "SampleID"))
gene_col_counts   <- pick_col(counts_raw, c("refSequence", "Gene", "gene", "ARG", "feature"))
count_col_counts  <- pick_col(counts_raw, c("fragmentCountAln", "count", "abundance", "value"))

sample_col_meta <- pick_col(metadata_raw, c("sample_accession", "sample_id", "Sample", "SampleID"))
source_col_meta <- pick_col(metadata_raw, c("host", "Source", "source", "environment", "sample_source"))

counts_long <- counts_raw %>%
  transmute(
    sample_id = as.character(.data[[sample_col_counts]]),
    gene_original = as.character(.data[[gene_col_counts]]),
    count_value = as.numeric(.data[[count_col_counts]])
  ) %>%
  filter(!is.na(sample_id), !is.na(gene_original), !is.na(count_value))

metadata <- metadata_raw %>%
  transmute(
    sample_id = as.character(.data[[sample_col_meta]]),
    source_raw = as.character(.data[[source_col_meta]]),
    source = standardise_source(source_raw)
  ) %>%
  distinct(sample_id, .keep_all = TRUE)

# Restrict to manuscript sources and keep sources with adequate sample size.
metadata_filtered <- metadata %>%
  filter(source %in% config$target_sources) %>%
  group_by(source) %>%
  filter(n() >= config$min_samples_per_source) %>%
  ungroup()

write_csv(
  metadata_filtered %>% count(source, name = "n_samples"),
  file.path(config$output_dir, "source_sample_counts.csv")
)

# =============================
# 4) Data preprocessing
# =============================
message("Preparing sample-by-gene matrix...")

counts_filtered <- counts_long %>%
  semi_join(metadata_filtered, by = "sample_id")

# Collapse duplicate sample-gene rows before widening.
count_matrix_long <- counts_filtered %>%
  group_by(sample_id, gene_original) %>%
  summarise(count_value = sum(count_value), .groups = "drop")

count_matrix_wide <- count_matrix_long %>%
  tidyr::pivot_wider(
    names_from = gene_original,
    values_from = count_value,
    values_fill = list(count_value = 0)
  )

# Safe feature names are required for formula-based modelling in R.
gene_original <- colnames(count_matrix_wide)[-1]
gene_safe <- make.names(gene_original, unique = TRUE)
colnames(count_matrix_wide) <- c("sample_id", gene_safe)

gene_lookup <- tibble(gene_original = gene_original, gene_safe = gene_safe)
write_csv(gene_lookup, file.path(config$output_dir, "gene_name_lookup.csv"))

# Merge with metadata.
model_input_base <- metadata_filtered %>%
  inner_join(count_matrix_wide, by = "sample_id")

# =============================
# 5) Per-source ML workflow
# =============================
message("Running per-source ML workflow...")

source_results <- list()
selected_genes_all <- list()
cv_summary_all <- list()
heldout_metrics_all <- list()

for (current_source in sort(unique(model_input_base$source))) {
  message("  Processing source: ", current_source)

  source_df <- model_input_base %>%
    filter(source == current_source)

  feature_cols <- setdiff(colnames(source_df), c("sample_id", "source"))
  feature_matrix <- as.matrix(source_df[, feature_cols, drop = FALSE])

  # ARG burden = log1p(total ARG counts per sample), following the manuscript.
  burden <- log1p(rowSums(feature_matrix))

  # Convert counts to relative abundance, then apply CLR transformation.
  row_totals <- rowSums(feature_matrix)
  row_totals[row_totals == 0] <- 1
  relative_abundance <- sweep(feature_matrix, 1, row_totals, "/")
  clr_matrix <- compositions::clr(relative_abundance + config$clr_pseudocount)
  clr_df <- as.data.frame(clr_matrix)
  colnames(clr_df) <- feature_cols

  source_model_df <- bind_cols(
    source_df %>% select(sample_id, source),
    clr_df,
    tibble(burden = burden)
  ) %>%
    mutate(
      burden_bin = dplyr::ntile(burden, 5)
    )

  # Stratified 80/20 split based on burden quantiles.
  set.seed(config$random_seed)
  train_index <- caret::createDataPartition(source_model_df$burden_bin, p = config$train_fraction, list = FALSE)
  train_df <- source_model_df[train_index, , drop = FALSE]
  test_df  <- source_model_df[-train_index, , drop = FALSE]

  feature_cols_train <- setdiff(colnames(train_df), c("sample_id", "source", "burden", "burden_bin"))

  # Repeated Boruta feature selection.
  boruta_out <- run_boruta_repeated(
    train_df = train_df,
    feature_cols = feature_cols_train,
    response_col = "burden",
    n_runs = config$n_boruta_runs,
    min_frequency = config$boruta_min_frequency
  )

  selected_features_safe <- boruta_out$selected_features

  if (length(selected_features_safe) == 0) {
    warning("No Boruta-selected features retained for source: ", current_source)
    next
  }

  # Save Boruta frequencies.
  boruta_freq_out <- boruta_out$frequency %>%
    left_join(gene_lookup, by = c("feature_safe" = "gene_safe")) %>%
    relocate(gene_original, .after = feature_safe)
  write_csv(
    boruta_freq_out,
    file.path(config$output_dir, paste0("boruta_frequency_", tolower(current_source), ".csv"))
  )

  selected_gene_table <- tibble(
    source = current_source,
    gene_safe = selected_features_safe
  ) %>%
    left_join(gene_lookup, by = c("gene_safe" = "gene_safe")) %>%
    select(source, gene_original, gene_safe)

  selected_genes_all[[current_source]] <- selected_gene_table
  write_csv(
    selected_gene_table,
    file.path(config$output_dir, paste0("selected_genes_", tolower(current_source), ".csv"))
  )

  # Repeated 5-fold CV for model benchmarking.
  cv_results <- run_repeated_cv_models(
    train_df = train_df,
    feature_cols = selected_features_safe,
    response_col = "burden",
    fold_col = "burden_bin",
    n_folds = config$cv_folds,
    n_repeats = config$cv_repeats
  )

  cv_summary <- summarise_cv_results(cv_results) %>%
    mutate(source = current_source, n_features = length(selected_features_safe)) %>%
    relocate(source, n_features)

  cv_summary_all[[current_source]] <- cv_summary
  write_csv(
    cv_results,
    file.path(config$output_dir, paste0("cv_results_", tolower(current_source), ".csv"))
  )
  write_csv(
    cv_summary,
    file.path(config$output_dir, paste0("cv_summary_", tolower(current_source), ".csv"))
  )

  # Final fit on training set and test-set evaluation.
  heldout_fit <- fit_models_and_predict_test(
    train_df = train_df,
    test_df = test_df,
    feature_cols = selected_features_safe,
    response_col = "burden"
  )

  heldout_metrics <- bind_rows(lapply(heldout_fit, `[[`, "metrics")) %>%
    mutate(source = current_source) %>%
    relocate(source)
  heldout_metrics_all[[current_source]] <- heldout_metrics

  heldout_predictions <- bind_rows(lapply(heldout_fit, `[[`, "predictions")) %>%
    mutate(source = current_source) %>%
    relocate(source)

  write_csv(
    heldout_metrics,
    file.path(config$output_dir, paste0("heldout_metrics_", tolower(current_source), ".csv"))
  )
  write_csv(
    heldout_predictions,
    file.path(config$output_dir, paste0("heldout_predictions_", tolower(current_source), ".csv"))
  )

  source_results[[current_source]] <- list(
    train_df = train_df,
    test_df = test_df,
    selected_features_safe = selected_features_safe,
    cv_results = cv_results,
    cv_summary = cv_summary,
    heldout_metrics = heldout_metrics
  )
}

cv_summary_table <- bind_rows(cv_summary_all) %>%
  arrange(source, match(model, c("RF", "SVM", "XGB")))
heldout_summary_table <- bind_rows(heldout_metrics_all) %>%
  arrange(source, match(model, c("RF", "SVM", "XGB")))
selected_genes_table <- bind_rows(selected_genes_all)

write_csv(cv_summary_table, file.path(config$output_dir, "model_performance_summary_all_sources.csv"))
write_csv(heldout_summary_table, file.path(config$output_dir, "heldout_model_performance_all_sources.csv"))
write_csv(selected_genes_table, file.path(config$output_dir, "selected_genes_all_sources.csv"))

# =============================
# 6) Select high-performance sources for network analysis
# =============================
message("Selecting high-performance sources for network analysis...")

high_performance_sources <- cv_summary_table %>%
  group_by(source) %>%
  summarise(best_mean_R2 = max(R2_mean, na.rm = TRUE), .groups = "drop") %>%
  filter(best_mean_R2 >= config$network_r2_threshold)

write_csv(high_performance_sources, file.path(config$output_dir, "high_performance_sources.csv"))

network_gene_table <- selected_genes_table %>%
  semi_join(high_performance_sources, by = "source") %>%
  distinct(source, gene_original)

if (nrow(network_gene_table) == 0) {
  stop("No high-performance sources passed the R2 threshold for network analysis.")
}

# =============================
# 7) Annotation merge for network analysis
# =============================
message("Preparing annotated gene table for network analysis...")

annotation_gene_col <- pick_col(annotation_raw, c("Gene", "gene", "ARG", "ARO Name", "ARO_Name"))
annotation_mech_col <- pick_col(annotation_raw, c("Resistance Mechanism", "Resistance_Mechanism", "mechanism"), required = FALSE)
annotation_drug_col <- pick_col(annotation_raw, c("Drug Class", "Drug_Class", "drug_class"), required = FALSE)
annotation_host_col <- pick_col(annotation_raw, c("Species", "species", "Genus", "genus", "Host", "host"), required = FALSE)
annotation_aro_col  <- pick_col(annotation_raw, c("ARO Accession", "ARO_Accession", "ARO accession"), required = FALSE)
annotation_name_col <- pick_col(annotation_raw, c("ARO Name", "ARO_Name", "ARO name"), required = FALSE)
annotation_id_col   <- pick_col(annotation_raw, c("ID", "id"), required = FALSE)

annotation_clean <- annotation_raw %>%
  transmute(
    gene_original = as.character(.data[[annotation_gene_col]]),
    annotation_id = if (!is.na(annotation_id_col)) as.character(.data[[annotation_id_col]]) else NA_character_,
    aro_accession = if (!is.na(annotation_aro_col)) as.character(.data[[annotation_aro_col]]) else NA_character_,
    aro_name = if (!is.na(annotation_name_col)) as.character(.data[[annotation_name_col]]) else NA_character_,
    resistance_mechanism = if (!is.na(annotation_mech_col)) as.character(.data[[annotation_mech_col]]) else NA_character_,
    drug_class = if (!is.na(annotation_drug_col)) as.character(.data[[annotation_drug_col]]) else NA_character_,
    host_annotation = if (!is.na(annotation_host_col)) as.character(.data[[annotation_host_col]]) else NA_character_
  ) %>%
  distinct(gene_original, .keep_all = TRUE)

annotated_network_genes <- network_gene_table %>%
  left_join(annotation_clean, by = "gene_original")

write_csv(annotated_network_genes, file.path(config$output_dir, "network_gene_annotations.csv"))

# =============================
# 8) Build multilayer network
# =============================
message("Building multilayer ARG network...")

# Ecological layer: genes linked if selected from the same source.
eco_edges <- create_pairwise_edges(
  df = network_gene_table,
  group_col = "source",
  gene_col = "gene_original",
  layer_name = "Ecological"
)

# Expand multi-valued mechanism / drug class annotations if needed.
annotated_mechanism_long <- annotated_network_genes %>%
  mutate(resistance_mechanism = str_replace_all(resistance_mechanism, "\\s*;\\s*|\\s*,\\s*|\\s*\\|\\s*", ";")) %>%
  tidyr::separate_rows(resistance_mechanism, sep = ";") %>%
  mutate(resistance_mechanism = na_if(str_trim(resistance_mechanism), ""))

annotated_drug_long <- annotated_network_genes %>%
  mutate(drug_class = str_replace_all(drug_class, "\\s*;\\s*|\\s*,\\s*|\\s*\\|\\s*", ";")) %>%
  tidyr::separate_rows(drug_class, sep = ";") %>%
  mutate(drug_class = na_if(str_trim(drug_class), ""))

func_edges <- create_pairwise_edges(
  df = annotated_mechanism_long,
  group_col = "resistance_mechanism",
  gene_col = "gene_original",
  layer_name = "Mechanism"
)

drug_edges <- create_pairwise_edges(
  df = annotated_drug_long,
  group_col = "drug_class",
  gene_col = "gene_original",
  layer_name = "DrugClass"
)

all_edges <- bind_rows(eco_edges, func_edges, drug_edges)
write_csv(all_edges, file.path(config$output_dir, "network_edges_all_layers.csv"))

all_vertices <- tibble(name = sort(unique(network_gene_table$gene_original)))

g_all <- igraph::graph_from_data_frame(
  d = all_edges,
  directed = FALSE,
  vertices = all_vertices
)

E(g_all)$weight <- all_edges$weight
E(g_all)$layer <- all_edges$layer

# Centrality measures used in the manuscript.
edge_df <- igraph::as_data_frame(g_all, what = "edges")

layer_participation <- edge_df %>%
  pivot_longer(cols = c(from, to), names_to = "endpoint", values_to = "gene_original") %>%
  group_by(gene_original) %>%
  summarise(layer_span = n_distinct(layer), .groups = "drop")

source_counts <- network_gene_table %>%
  group_by(gene_original) %>%
  summarise(n_sources = n_distinct(source), sources = paste(sort(unique(source)), collapse = ","), .groups = "drop")

centrality_df <- tibble(
  gene_original = V(g_all)$name,
  degree = igraph::degree(g_all),
  betweenness = igraph::betweenness(g_all, directed = FALSE, normalized = FALSE),
  closeness = igraph::closeness(g_all, normalized = TRUE),
  eigenvector = igraph::eigen_centrality(g_all)$vector
) %>%
  left_join(layer_participation, by = "gene_original") %>%
  left_join(source_counts, by = "gene_original") %>%
  left_join(annotation_clean, by = "gene_original")

# Keystone definition aligned to the manuscript:
# top 25% betweenness and present in >= 2 distinct sources.
bet_threshold <- stats::quantile(centrality_df$betweenness, probs = 0.75, na.rm = TRUE)
centrality_df <- centrality_df %>%
  mutate(
    keystone = betweenness >= bet_threshold & n_sources >= 2
  ) %>%
  arrange(desc(keystone), desc(betweenness), desc(degree))

keystones_df <- centrality_df %>%
  filter(keystone)

write_csv(centrality_df, file.path(config$output_dir, "network_centrality_all_genes.csv"))
write_csv(keystones_df, file.path(config$output_dir, "keystone_genes.csv"))

# =============================
# 9) Network visualisation
# =============================
message("Saving network figures...")

layer_colors <- c(Ecological = "forestgreen", Mechanism = "steelblue", DrugClass = "tomato")
set.seed(config$random_seed)
layout_coords <- ggraph::create_layout(g_all, layout = "fr")

plot_all <- ggraph(layout_coords) +
  geom_edge_link(aes(color = layer), alpha = 0.50, show.legend = TRUE) +
  geom_node_point(shape = 21, fill = "gold", color = "black", size = 2.5, stroke = 0.2) +
  geom_node_text(aes(label = name), repel = TRUE, size = 2.5, max.overlaps = Inf) +
  scale_edge_color_manual(values = layer_colors) +
  theme_void() +
  ggtitle("All ARGs network")

keystone_names <- keystones_df$gene_original
plot_keystone <- ggraph(layout_coords) +
  geom_edge_link(aes(color = layer), alpha = 0.35, show.legend = FALSE) +
  geom_node_point(aes(size = ifelse(name %in% keystone_names, 4.5, 1.8),
                      color = name %in% keystone_names),
                  show.legend = FALSE) +
  geom_node_text(aes(label = ifelse(name %in% keystone_names, name, NA_character_)),
                 repel = TRUE, size = 3.0, fontface = "bold") +
  scale_edge_color_manual(values = layer_colors) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "grey75")) +
  scale_size_identity() +
  theme_void() +
  ggtitle("Keystone ARGs highlighted")

combined_network_plot <- plot_all + plot_keystone + patchwork::plot_layout(ncol = 2)

ggsave(
  filename = file.path(config$output_dir, "ARG_network_combined.png"),
  plot = combined_network_plot,
  width = 15,
  height = 6,
  dpi = 600
)

ggsave(
  filename = file.path(config$output_dir, "ARG_network_combined.pdf"),
  plot = combined_network_plot,
  width = 15,
  height = 6,
  dpi = 600
)

# Keystone-only induced subgraph.
if (length(keystone_names) > 0) {
  g_keystone <- igraph::induced_subgraph(g_all, vids = keystone_names)
  ks_nodes <- tibble(gene_original = V(g_keystone)$name)
  ks_edges <- igraph::as_data_frame(g_keystone, what = "edges")
  write_csv(ks_nodes, file.path(config$output_dir, "keystone_nodes.csv"))
  write_csv(ks_edges, file.path(config$output_dir, "keystone_edges.csv"))
}

# =============================
# 10) Risk tiering (optional manual input)
# =============================
message("Checking optional risk-scoring input...")

if (file.exists(config$risk_scores_file)) {
  risk_scores_raw <- readr::read_csv(config$risk_scores_file, show_col_types = FALSE)
  risk_gene_col <- pick_col(risk_scores_raw, c("gene_original", "Gene", "gene"))
  mobility_col  <- pick_col(risk_scores_raw, c("mobility", "Mobility"))
  clinical_col  <- pick_col(risk_scores_raw, c("clinical_impact", "Clinical", "clinical"))
  prevalence_col <- pick_col(risk_scores_raw, c("prevalence", "Prevalence"))

  risk_scores <- risk_scores_raw %>%
    transmute(
      gene_original = as.character(.data[[risk_gene_col]]),
      mobility = as.numeric(.data[[mobility_col]]),
      clinical_impact = as.numeric(.data[[clinical_col]]),
      prevalence = as.numeric(.data[[prevalence_col]])
    ) %>%
    filter(gene_original %in% keystones_df$gene_original)

  risk_tiers <- keystones_df %>%
    select(gene_original, degree, betweenness, n_sources, sources, resistance_mechanism, drug_class) %>%
    left_join(risk_scores, by = "gene_original") %>%
    assign_risk_tier() %>%
    arrange(desc(composite_score), desc(betweenness))

  write_csv(risk_tiers, file.path(config$output_dir, "keystone_risk_tiers.csv"))

  # Simple manuscript-friendly bar plot.
  risk_plot_df <- risk_tiers %>%
    mutate(gene_original = factor(gene_original, levels = rev(gene_original)))

  risk_plot <- ggplot(risk_plot_df, aes(x = composite_score, y = gene_original, fill = factor(risk_tier))) +
    geom_col(color = "grey25") +
    geom_vline(xintercept = c(0.25, 0.50, 0.90), linetype = "dashed", color = "grey50") +
    scale_fill_manual(values = c("1" = "grey80", "2" = "khaki2", "3" = "darkorange", "4" = "firebrick"),
                      name = "Risk tier") +
    labs(x = "Composite risk score", y = NULL, title = "Keystone ARG risk prioritization") +
    theme_minimal(base_size = 11)

  ggsave(
    filename = file.path(config$output_dir, "keystone_risk_tiers.png"),
    plot = risk_plot,
    width = 8,
    height = 6,
    dpi = 400
  )
} else {
  # Write a template so the scoring step is transparent and reproducible.
  risk_template <- keystones_df %>%
    transmute(
      gene_original,
      mobility = NA_real_,
      clinical_impact = NA_real_,
      prevalence = NA_real_
    )

  write_csv(risk_template, file.path(config$output_dir, "risk_scores_template.csv"))
}

# =============================
# 11) Sankey input (optional)
# =============================
message("Preparing optional Sankey inputs...")

# This section uses annotation-derived host labels as a knowledge-based pathway.
# It does NOT infer direct sample-specific gene transfer.
if ("host_annotation" %in% colnames(annotated_network_genes) &&
    any(!is.na(annotated_network_genes$host_annotation))) {

  sankey_links <- annotated_network_genes %>%
    filter(!is.na(host_annotation), host_annotation != "") %>%
    distinct(source, gene_original, host_annotation) %>%
    mutate(weight = 1L)

  source_to_gene <- sankey_links %>%
    transmute(from = source, to = gene_original, value = weight)

  gene_to_host <- sankey_links %>%
    transmute(from = gene_original, to = host_annotation, value = weight)

  sankey_edge_table <- bind_rows(source_to_gene, gene_to_host) %>%
    group_by(from, to) %>%
    summarise(value = sum(value), .groups = "drop")

  sankey_nodes <- tibble(name = unique(c(sankey_edge_table$from, sankey_edge_table$to))) %>%
    mutate(node_id = row_number() - 1L)

  sankey_links_indexed <- sankey_edge_table %>%
    left_join(sankey_nodes, by = c("from" = "name")) %>%
    rename(source = node_id) %>%
    left_join(sankey_nodes, by = c("to" = "name")) %>%
    rename(target = node_id) %>%
    select(source, target, value)

  write_csv(sankey_nodes, file.path(config$output_dir, "sankey_nodes.csv"))
  write_csv(sankey_links_indexed, file.path(config$output_dir, "sankey_links.csv"))

  sankey_plot <- networkD3::sankeyNetwork(
    Links = as.data.frame(sankey_links_indexed),
    Nodes = as.data.frame(sankey_nodes),
    Source = "source",
    Target = "target",
    Value = "value",
    NodeID = "name",
    fontSize = 12,
    nodeWidth = 25
  )

  htmlwidgets::saveWidget(
    widget = sankey_plot,
    file = file.path(config$output_dir, "ARG_source_gene_host_sankey.html"),
    selfcontained = TRUE
  )
}

# =============================
# 12) Save analysis environment
# =============================
message("Saving analysis workspace...")
save.image(file = file.path(config$output_dir, "AMR_manuscript_workflow.RData"))

message("Done. Outputs written to: ", normalizePath(config$output_dir))
