# Predictive gain of clinical variables over a radiomic model

This repository contains the R code for the article *Predictive gain of clinical variables over a radiomic model: primary lung adenocarcinoma versus metastasis of colorectal origin*, by Renato Salgado Perrone and Cristiano Lima Hackmann (Department of Statistics, Universidade Federal do Rio Grande do Sul, Porto Alegre, Brazil). The article is also the first author's undergraduate thesis in Statistics.

The study asks whether simple clinical variables (sex, age, smoking and number of nodules) add information to a logistic regression model based on the sphericity of the lesion, in distinguishing a primary lung adenocarcinoma from a lung metastasis of colorectal adenocarcinoma. Three models are compared by repeated cross-validation and on a held-out test set: a penalized logistic regression with sphericity only, the same regression with the clinical variables, and an XGBoost model with the same variables. A Firth logistic regression is used to interpret the effects.

## Contents

| File | Purpose |
|---|---|
| `analysis/01_build_dataset.Rmd` | Joins the radiomic and clinical files, applies the exclusions, codes the variables (with audit tables) and saves the analysis dataset. |
| `analysis/02_main_analysis.Rmd` | Reproduces every result of the article: one lesion per patient, the three models, repeated cross-validation, paired tests, Firth regression, calibration, test set, random test sets, the analysis with all lesions and the exploratory analysis by use of contrast. With the parameter `include_lobe: true`, it runs the sensitivity analysis in which the lobe of the lesion is added to models 2 and 3. |
| `R/models.R` | Modelling functions: Yeo-Johnson transformation, L2-penalized logistic regression in the scikit-learn parametrization, Firth regression, XGBoost with a fixed configuration, grouped and stratified folds, metrics, permutation importance and the corrected t test of Nadeau and Bengio. |
| `R/helpers.R` | Text cleaning, number formatting, recoding audits, HTML tables and the AUC. |

## Data

The data are not included. They are pseudonymized records of patients who underwent lung resection at Hospital de Clínicas de Porto Alegre, Brazil, and can only be used with the approval of the hospital and its Research Ethics Committee. Requests for access should be sent to the corresponding author.

To run the analysis, place the two input files in the root of the repository:

```
.here                   (marks the root of the project)
bd_clinicos_Carol.csv   (clinical data)
bd_rad_clinico.csv      (radiomic features)
```

The column names and category labels of these files are in Portuguese, as recorded by the hospital. The code translates them into the English variables described in the data dictionary of `01_build_dataset.Rmd`.

## How to run

1. Install R (tested with versions 4.5.3 and 4.6.1) and, optionally, RStudio.
2. Install the packages:
   ```r
   install.packages(c("readr", "dplyr", "tidyr", "stringr", "stringi", "knitr",
                      "kableExtra", "here", "ggplot2", "rmarkdown", "rlang",
                      "logistf", "xgboost"))
   ```
3. Render the two documents in order, from the root of the repository:
   ```r
   rmarkdown::render("analysis/01_build_dataset.Rmd")
   rmarkdown::render("analysis/02_main_analysis.Rmd")
   ```
   The tables are written to `analysis/output/main/`.
4. For the sensitivity analysis with the lobe of the lesion:
   ```r
   rmarkdown::render("analysis/02_main_analysis.Rmd", params = list(include_lobe = TRUE),
                     output_file = "02_sensitivity_lobe.html")
   ```
   The tables are written to `analysis/output/lobe/`.

The main analysis takes about one minute on a laptop. Intermediate results are cached in `analysis/data/` and recomputed whenever the data or the modelling code change.

## Reproducibility

All random steps use fixed seeds (42, and 42 + r in repetition r of the cross-validation), and the XGBoost model is fitted without subsampling, so it is deterministic. The analysis was run on Windows (R 4.6.1, logistf 1.26.1, xgboost 3.2.1.1) and on Linux (R 4.5.3, xgboost 3.4.2.1), with results agreeing to the eighth decimal place. The Yeo-Johnson transformation and the penalized logistic regression were checked against scikit-learn to the seventh decimal place.

## Citation

If you use this code, please cite the article (reference to be added after publication).
