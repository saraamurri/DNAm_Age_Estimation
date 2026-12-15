# Dataset Specifications

For privacy reasons, the original datasets are not included in this repository. To run the analysis script, place two CSV files exported from Excel (using a semicolon (`;`) delimiter and a comma (`,`) decimal separator) into this directory (`data/`):

1. `Methylation_values_reference_group.csv`: DNA methylation ratios of the reference group
2. `Methylation_values_drug_users_group.csv`: DNA methylation ratios of the polysubstance user group

Files placed in this directory are excluded via `.gitignore`, except for this README and the `example/` directory.

# Data Format

Both files must contain the 10 columns listed below (preserving case and column names). The values shown are invented.

| Column | Data Type | Format / Allowed Values | Description |
| :--- | :--- | :--- | :--- |
| `SAMPLE` | String | Sample ID (e.g., `F1`, `M1`) | Unique sample identifier |
| `GENDER` | String | `F` / `M` | Biological sex of the subject |
| `AGE` | Numeric | Integer (e.g., `30`, `60`) | Chronological age in years |
| `ELOVL2` | Numeric | Decimal between `0` and `1` (e.g., `0,25`) | DNA methylation ratio (beta-value) for ELOVL2 |
| `ASPA` | Numeric | Decimal between `0` and `1` (e.g., `0,45`) | DNA methylation ratio (beta-value) for ASPA |
| `FHL2` | Numeric | Decimal between `0` and `1` (e.g., `0,35`) | DNA methylation ratio (beta-value) for FHL2 |
| `C1orf132` | Numeric | Decimal between `0` and `1` (e.g., `0,65`) | DNA methylation ratio (beta-value) for C1orf132 |
| `CCDC102B` | Numeric | Decimal between `0` and `1` (e.g., `0,15`) | DNA methylation ratio (beta-value) for CCDC102B |
| `TRIM59` | Numeric | Decimal between `0` and `1` (e.g., `0,55`) | DNA methylation ratio (beta-value) for TRIM59 |
| `cg07082267` | Numeric | Decimal between `0` and `1` (e.g., `0,20`) | DNA methylation ratio (beta-value) for CpG site cg07082267 |

The script stops with an error message if a column is missing, if `AGE` or a marker contains missing or non-numeric values, if a methylation ratio is outside the 0-1 range, or if a sample identifier is duplicated.

# Example Data

`example/` contains two synthetic datasets in this format, simulated by `example/generate_example_data.R` from arbitrary parameters. They are not derived from the study data and serve only to test the script.
