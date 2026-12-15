# Predicting Post-PCI Minimal Stent Diameter

**Author:** Devi Kamakshi  
**Date:** December 14, 2026

## Project Overview

This project examines whether patient characteristics, pre-PCI lesion characteristics, and procedural factors can be used to predict post-PCI minimal stent diameter.

The analysis uses multiple linear regression, regression diagnostics, LASSO variable selection, and ten-fold cross-validation. Three candidate models are compared:

1. A full multiple regression model containing seven predictors
2. A reduced model containing proximal and distal stent diameter
3. A model containing distal stent diameter only

The proximal-plus-distal model was selected as the final predictive model based on the overall model comparison and cross-validation results. An influential observation was retained in the primary analysis after its value was confirmed in the original dataset, and a separate sensitivity analysis was conducted without this observation.

## Research Question

> To what extent can patient characteristics, pre-PCI lesion characteristics, and procedural factors predict post-PCI minimal stent diameter?

## Data

The data were obtained from the Dryad data repository:

Fonseca, F., and Izar, M. C. (2025). *Data from: CMR study comparing antiplatelet therapies in STEMI patients*. Dryad.

DOI: https://doi.org/10.5061/dryad.8pk0p2p1v

The original dataset contains 244 patient records and 58 variables. The primary regression analysis uses 84 complete observations after removing records with missing values in the response or selected predictors.

The raw dataset is not included in this repository. It can be obtained directly from Dryad using the DOI above.

### Data License

The data are distributed through the Dryad Digital Repository. Users of this repository should consult the Dryad dataset page for the current license and terms of reuse. The original dataset is not redistributed in this repository.

## Variables Used

The response variable is:

- `minimal_stent_diameter` — post-PCI minimal stent diameter in millimeters

The candidate predictors are:

- `age`
- `percent_stenosis`
- `stenotic_flow_reserve_pre_pci`
- `lesion_length`
- `proximal_stent_diameter`
- `distal_stent_diameter`
- `stent_length`

## Analysis

The analysis includes:

- Data cleaning and complete-case analysis
- Multiple linear regression
- Regression diagnostic plots
- Cook's distance for influential observations
- Variance inflation factors for multicollinearity
- LASSO regression for variable selection
- Comparison of three candidate regression models
- Ten-fold cross-validation
- RMSE, MAE, and cross-validated R-squared
- Prediction intervals
- Sensitivity analysis for an influential observation

One complete-case observation had a reported minimal stent diameter of 0.04 mm and a large Cook's distance. The value was confirmed to be present in the original source dataset. It was therefore retained in the primary 84-observation analysis rather than assumed to be a data-processing error. A sensitivity analysis excluding this observation was also conducted.

## Repository Structure

```text
.
├── README.md
├── project2_post_pci_report.qmd
├── project2_post_pci_report.pdf
├── project2_post_pci_analysis.R
├── figures/
│   ├── 01_response_distribution.png
│   ├── 02_full_model_diagnostics.png
│   ├── 03_cooks_distance.png
│   ├── 04_lasso_cross_validation.png
│   ├── 05_final_model_diagnostics.png
│   ├── 06_stent_diameter_relationships.png
│   ├── 07_observed_vs_fitted.png
│   ├── 08_final_model_coefficients.png
│   ├── 09_cross_validated_predictions.png
│   └── 10_prediction_intervals.png
└── results/
    ├── final_model_coefficients.csv
    ├── model_comparison.csv
    ├── cross_validation_results.csv
    ├── sensitivity_analysis.csv
    └── full_model_vif.csv
```

## Reproducing the Analysis

The analysis was performed in R.

The main packages used are:

- `tidyverse`
- `readxl`
- `janitor`
- `car`
- `glmnet`
- `rsample`
- `broom`

To reproduce the analysis:

1. Download the original dataset from the Dryad DOI listed above.
2. Clone or download this repository.
3. Open the project in R or RStudio.
4. Run `project2_post_pci_analysis.R`.
5. Select the downloaded Dryad Excel dataset when prompted.
6. The analysis script will generate the model results and figures used in the report.
7. Render `project2_post_pci_report.qmd` to produce the final PDF report.

Because the analysis script uses `file.choose()` to select the original dataset, the raw data do not need to be stored inside the repository.

## Main Results

The final selected model uses proximal and distal stent diameter to predict post-PCI minimal stent diameter.

Using all 84 complete observations, the final model had:

- R-squared: 0.707
- Adjusted R-squared: 0.700
- Residual standard error: 0.312 mm
- Cross-validated RMSE: 0.314 mm
- Cross-validated MAE: 0.176 mm
- Cross-validated R-squared: 0.693

Distal stent diameter was the strongest predictor. The distal-only model produced very similar predictive performance and was considered as a simpler alternative.

The sensitivity analysis showed that the influential 0.04-mm observation had a substantial effect on model fit. Excluding it increased the R-squared of the selected two-predictor model from approximately 0.707 to 0.883.

## Use of External Resources and Generative AI

The course materials and references listed in the report were used to guide the statistical methods and interpretation.

ChatGPT was used as a support tool during this project to help clarify statistical concepts, troubleshoot R errors, and provide suggestions for improving code, visualizations, and report organization. I independently selected the research question and variables, performed the data analysis in R, examined the regression diagnostics and model results, compared the candidate models, and made the final decisions about model selection and interpretation.

I also wrote and revised the report based on my understanding of the analysis. When ChatGPT suggested code or wording, I reviewed and modified it as needed and verified all numerical results using my own R output.

## Report

The final report is available in:

`project2_post_pci_report.pdf`

The corresponding Quarto source file is:

`project2_post_pci_report.qmd`