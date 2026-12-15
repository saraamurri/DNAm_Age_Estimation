# Generate the synthetic example datasets in this directory.
#
# All values are simulated from arbitrary parameters: they are not derived from
# the study data and have no biological meaning.
#
# Usage, from the repository root:
#   Rscript data/example/generate_example_data.R

set.seed(1)

simulate_group <- function(n, shift) {
  markers   <- c("ELOVL2", "ASPA", "FHL2", "C1orf132", "CCDC102B", "TRIM59", "cg07082267")
  intercept <- c(0.20, 0.60, 0.30, 0.80, 0.20, 0.30, 0.10)
  slope     <- c(0.004, -0.003, 0.003, -0.005, -0.002, 0.004, 0.003)

  age    <- sample(20:70, n, replace = TRUE)
  gender <- rep(c("F", "M"), length.out = n)

  # "shift" is added to the first two markers only
  methylation <- sapply(seq_along(markers), function(j) {
    x <- intercept[j] + slope[j] * age + shift * (j <= 2) + rnorm(n, sd = 0.035)
    round(pmin(pmax(x, 0.001), 0.999), 4)
  })
  colnames(methylation) <- markers

  data.frame(SAMPLE = sprintf("SYN_%s%02d", gender, seq_len(n)), GENDER = gender, AGE = age, methylation)
}

write_group <- function(data, file_name) {
  write.csv2(data, file.path("data", "example", file_name), row.names = FALSE, quote = FALSE)
}

write_group(simulate_group(60, shift = 0),    "Methylation_values_reference_group.csv")
write_group(simulate_group(40, shift = 0.05), "Methylation_values_drug_users_group.csv")
