# DNA methylation-based age estimation: MLR1, MLR2 and MLR3 models
#
# Usage, from the repository root:
#   Rscript mlr_age_estimation_models.R                 # datasets in data/
#   Rscript mlr_age_estimation_models.R data/example    # synthetic example data
#
# In RStudio, open DNAm_Age_Estimation.Rproj and source this file. To use the
# example data there, set data_dir to "data/example" in section 1.1.

# 1. SETTINGS

# 1.1 Input and output directories (relative paths)
args     <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) > 0) args[1] else "data"

# Each input directory has its own output directory (results/data, results/example),
# so a run on the example data never overwrites results obtained on real data
results_dir <- file.path("results", basename(data_dir))

# 1.2 CpG markers used by each model
markers      <- c("ELOVL2", "ASPA", "FHL2", "C1orf132", "CCDC102B", "TRIM59", "cg07082267")
markers_mlr3 <- setdiff(markers, c("ELOVL2", "ASPA"))

# 2. FUNCTIONS

# 2.1 Import a dataset (semicolon-delimited, comma as decimal separator) and validate it
load_group <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path, ". Run the script from the repository root; see data/README.md.")
  }

  # "UTF-8-BOM" also reads files saved by Excel as "CSV UTF-8"
  d <- read.csv2(path, fileEncoding = "UTF-8-BOM")

  required     <- c("SAMPLE", "GENDER", "AGE", markers)
  missing_cols <- setdiff(required, names(d))
  if (length(missing_cols) > 0) {
    stop(path, ": missing columns: ", paste(missing_cols, collapse = ", "),
         " (check column names and the semicolon delimiter)")
  }

  numeric_cols <- d[c("AGE", markers)]
  if (!all(sapply(numeric_cols, is.numeric))) {
    stop(path, ": non-numeric values in AGE or markers (check the decimal separator)")
  }
  if (anyNA(numeric_cols)) {
    stop(path, ": missing values in AGE or markers")
  }
  if (any(numeric_cols[markers] < 0 | numeric_cols[markers] > 1)) {
    stop(path, ": methylation values must be between 0 and 1")
  }
  if (anyDuplicated(d$SAMPLE) > 0) {
    stop(path, ": duplicated SAMPLE identifiers")
  }
  d
}

# 2.2 Spearman correlation between CpG methylation and chronological age
spearman_table <- function(data) {
  rho <- sapply(markers, function(x) cor(data$AGE, data[[x]], method = "spearman"))
  data.frame(Marker = markers, Spearman_rho = unname(rho))
}

# 2.3 Multiple linear regression of chronological age on a set of markers
fit_mlr <- function(data, predictors) {
  lm(reformulate(predictors, response = "AGE"), data = data)
}

# 2.4 Leave-One-Out Cross-Validation (LOOCV): each sample is predicted by a model
# trained on all the other samples
loocv_predict <- function(data, predictors) {
  sapply(seq_len(nrow(data)), function(i) {
    unname(predict(fit_mlr(data[-i, ], predictors), newdata = data[i, ]))
  })
}

# 2.5 Model performance metrics
performance_metrics <- function(model, group, validation, age, predicted) {
  data.frame(
    Model      = model,
    Group      = group,
    Validation = validation,
    N          = length(age),
    r          = cor(age, predicted),
    MAE        = mean(abs(age - predicted)),
    RMSE       = sqrt(mean((age - predicted)^2))
  )
}

# 2.6 Table of individual predictions
prediction_table <- function(data, predicted) {
  data.frame(
    SAMPLE           = data$SAMPLE,
    AGE              = data$AGE,
    DNAmAge          = predicted,
    Prediction_Error = predicted - data$AGE
  )
}

# 2.7 Add Epigenetic Age Acceleration (EAA): DNAm age minus the DNAm age expected
# for that chronological age according to the calibration line
add_eaa <- function(predictions, calibration_model) {
  predictions$Expected_Age <- unname(predict(calibration_model, newdata = predictions))
  predictions$EAA          <- predictions$DNAmAge - predictions$Expected_Age
  predictions
}

# 2.8 Median and interquartile range (IQR) of EAA
eaa_summary <- function(group, eaa) {
  q <- unname(quantile(eaa, c(0.25, 0.5, 0.75)))
  data.frame(Group = group, N = length(eaa), Median = q[2], IQR = q[3] - q[1], Q1 = q[1], Q3 = q[3])
}

# 2.9 Model coefficients in long format
coefficient_table <- function(model_name, model) {
  data.frame(Model = model_name, Term = names(coef(model)), Estimate = unname(coef(model)))
}

# 2.10 Print a result with a title
show_result <- function(title, x) {
  cat("\n== ", title, " ==\n", sep = "")
  print(x)
}

# 3. LOAD DATASETS

reference_group  <- load_group(file.path(data_dir, "Methylation_values_reference_group.csv"))
drug_users_group <- load_group(file.path(data_dir, "Methylation_values_drug_users_group.csv"))

cat("Input directory:", data_dir, "\n")
cat("Reference group:", nrow(reference_group), "samples\n")
cat("Drug users group:", nrow(drug_users_group), "samples\n")

# 4. SPEARMAN CORRELATIONS

spearman_results <- rbind(
  cbind(Group = "reference", spearman_table(reference_group)),
  cbind(Group = "drug_users", spearman_table(drug_users_group))
)
show_result("Spearman correlation with chronological age", spearman_results)

# 5. MLR1 MODEL (7 MARKERS, TRAINED ON THE REFERENCE GROUP)

# 5.1 Training
mlr1_model <- fit_mlr(reference_group, markers)
show_result("MLR1 model", summary(mlr1_model))

# 5.2 LOOCV predictions in the reference group and calibration line
predictions_mlr1_reference <- prediction_table(reference_group, loocv_predict(reference_group, markers))
calibration_model_mlr1     <- lm(DNAmAge ~ AGE, data = predictions_mlr1_reference)
show_result("MLR1 calibration model", summary(calibration_model_mlr1))

# 5.3 Application to the drug users group
predictions_mlr1_users <- prediction_table(
  drug_users_group,
  unname(predict(mlr1_model, newdata = drug_users_group))
)

# 5.4 EAA in both groups, relative to the reference calibration line
predictions_mlr1_reference <- add_eaa(predictions_mlr1_reference, calibration_model_mlr1)
predictions_mlr1_users     <- add_eaa(predictions_mlr1_users, calibration_model_mlr1)
show_result("MLR1 predictions, reference group (LOOCV)", predictions_mlr1_reference)
show_result("MLR1 predictions, drug users group", predictions_mlr1_users)

eaa_results <- rbind(
  eaa_summary("reference", predictions_mlr1_reference$EAA),
  eaa_summary("drug_users", predictions_mlr1_users$EAA)
)
show_result("EAA summary (MLR1)", eaa_results)

# 6. MLR2 MODEL (7 MARKERS, TRAINED ON THE DRUG USERS GROUP)

mlr2_model <- fit_mlr(drug_users_group, markers)
show_result("MLR2 model", summary(mlr2_model))

predictions_mlr2_users <- prediction_table(drug_users_group, loocv_predict(drug_users_group, markers))
show_result("MLR2 predictions, drug users group (LOOCV)", predictions_mlr2_users)

# 7. MLR3 MODEL (5 MARKERS, EXCLUDING ELOVL2 AND ASPA, TRAINED ON THE REFERENCE GROUP)

# 7.1 Training and LOOCV predictions in the reference group
mlr3_model <- fit_mlr(reference_group, markers_mlr3)
show_result("MLR3 model", summary(mlr3_model))

predictions_mlr3_reference <- prediction_table(reference_group, loocv_predict(reference_group, markers_mlr3))
show_result("MLR3 predictions, reference group (LOOCV)", predictions_mlr3_reference)

# 7.2 Application to the drug users group
predictions_mlr3_users <- prediction_table(
  drug_users_group,
  unname(predict(mlr3_model, newdata = drug_users_group))
)
show_result("MLR3 predictions, drug users group", predictions_mlr3_users)

# 8. MODEL PERFORMANCE

# "LOOCV": cross-validated within the training group
# "independent": model trained on the reference group, applied to the drug users group
performance_results <- rbind(
  performance_metrics("MLR1", "reference",  "LOOCV",       reference_group$AGE,  predictions_mlr1_reference$DNAmAge),
  performance_metrics("MLR1", "drug_users", "independent", drug_users_group$AGE, predictions_mlr1_users$DNAmAge),
  performance_metrics("MLR2", "drug_users", "LOOCV",       drug_users_group$AGE, predictions_mlr2_users$DNAmAge),
  performance_metrics("MLR3", "reference",  "LOOCV",       reference_group$AGE,  predictions_mlr3_reference$DNAmAge),
  performance_metrics("MLR3", "drug_users", "independent", drug_users_group$AGE, predictions_mlr3_users$DNAmAge)
)
show_result("Model performance", performance_results)

# 9. SAVE RESULTS

coefficient_results <- rbind(
  coefficient_table("MLR1", mlr1_model),
  coefficient_table("MLR2", mlr2_model),
  coefficient_table("MLR3", mlr3_model),
  coefficient_table("MLR1_calibration", calibration_model_mlr1)
)

# The predictions_* tables contain individual-level data: results/ is excluded via .gitignore
output_tables <- list(
  spearman_correlations      = spearman_results,
  model_performance          = performance_results,
  model_coefficients         = coefficient_results,
  eaa_summary                = eaa_results,
  predictions_mlr1_reference = predictions_mlr1_reference,
  predictions_mlr1_users     = predictions_mlr1_users,
  predictions_mlr2_users     = predictions_mlr2_users,
  predictions_mlr3_reference = predictions_mlr3_reference,
  predictions_mlr3_users     = predictions_mlr3_users
)

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
for (name in names(output_tables)) {
  write.csv2(output_tables[[name]], file.path(results_dir, paste0(name, ".csv")), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(results_dir, "session_info.txt"))

cat("\nResults saved in ", results_dir, "/\n", sep = "")
