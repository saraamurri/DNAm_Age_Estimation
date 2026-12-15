# DNAm_Age_Estimation

This repository contains the R script used for the development of epigenetic age estimation models in our study:
**Forensic Epigenetics beyond age: DNA methylation-based estimation in polysubstance users**.

The script:
- evaluates Spearman correlations between CpG methylation levels and chronological age
- trains and cross-validates (LOOCV) multiple linear regression models (`MLR1`, `MLR2`, `MLR3`)
- calculates Epigenetic Age Acceleration (`EAA`) in the reference and polysubstance user groups.

It uses Base R only (no external packages required).

## Repository contents

- `mlr_age_estimation_models.R`: analysis script.
- `data/README.md`: file names, format and required columns of the input datasets.
- `data/example/`: synthetic datasets to test the script, and the code that generates them.
- `DNAm_Age_Estimation.Rproj`: RStudio project.
- `LICENSE`: MIT License.

## Models

| Model | Markers | Training group | Evaluation |
| :--- | :--- | :--- | :--- |
| `MLR1` | ELOVL2, ASPA, FHL2, C1orf132, CCDC102B, TRIM59, cg07082267 | Reference | LOOCV; applied to the polysubstance user group |
| `MLR2` | Same 7 markers as `MLR1` | Polysubstance users | LOOCV |
| `MLR3` | FHL2, C1orf132, CCDC102B, TRIM59, cg07082267 | Reference | LOOCV; applied to the polysubstance user group |

`EAA` is calculated with `MLR1`. The predicted ages of the reference group (LOOCV) are regressed on chronological age to obtain a calibration line; `EAA` is the difference between the predicted age of a sample and the value expected from this line at the same chronological age.

In file names and in the script, the polysubstance user group is called `drug_users`.

## Usage

Clone or download the repository and run the script from its root directory.

To test it on the synthetic example data:

```
Rscript mlr_age_estimation_models.R data/example
```

To run it on your own data, place the two datasets in `data/` as described in [`data/README.md`](data/README.md), then:

```
Rscript mlr_age_estimation_models.R
```

In RStudio, open `DNAm_Age_Estimation.Rproj` and source the script. To use the example data, set `data_dir` to `"data/example"` at the top of the script.

The script was tested with R 4.3.3.

## Output

Results are printed to the console and saved in `results/data/` or `results/example/`, depending on the input directory. CSV files use a semicolon delimiter and a comma decimal separator.

| File | Content |
| :--- | :--- |
| `spearman_correlations.csv` | Spearman's rho of each marker with age, by group |
| `model_performance.csv` | r, MAE and RMSE of each model |
| `model_coefficients.csv` | Coefficients of the three models and of the calibration line |
| `eaa_summary.csv` | Median, IQR and quartiles of `EAA`, by group |
| `predictions_*.csv` | Individual predicted ages and prediction errors (with `EAA` for `MLR1`) |
| `session_info.txt` | R version and platform |

`results/` is excluded via `.gitignore` because the prediction files contain individual-level data.

## Data availability

For privacy reasons, the original datasets are not included, so the results of the study cannot be reproduced from this repository alone. The example datasets are simulated: they are not derived from the study data, and the results obtained from them have no scientific meaning.

## License

The code is released under the [MIT License](LICENSE).
