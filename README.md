# Project 2: Predicting Post-PCI Minimal Stent Diameter

## Author

Devi Kamakshi

## Date

December 13, 2026

## Project Description

This project examines which patient, lesion, and procedural characteristics are associated with post-PCI minimal stent diameter.

The response variable is post-PCI minimal stent diameter. The candidate predictors are age, percent stenosis before PCI, pre-PCI stenotic flow reserve, lesion length, proximal stent diameter, distal stent diameter, and stent length.

The analysis uses multiple linear regression, regression diagnostics, Cook's distance, variance inflation factors, LASSO variable selection, AIC, prediction intervals, and ten-fold cross-validation.

## Main Finding

The final reduced model selected proximal stent diameter and distal stent diameter as the most useful predictors of post-PCI minimal stent diameter.

The final model achieved:

- Adjusted R-squared: 0.8804
- Cross-validated RMSE: 0.181 mm
- Cross-validated MAE: 0.144 mm
- Cross-validated R-squared: 0.790

## Data Source

The data were obtained from the [Dryad repository](https://doi.org/10.5061/dryad.8pk0p2p1v).

The raw Excel dataset is not included in this repository. Users who wish to reproduce the analysis should download the dataset directly from Dryad and select it when prompted by the R script. Users should follow the access, reuse, and licensing conditions provided by Dryad.

## Repository Link

[https://github.com/DeviKamakshi/math261-project-2-post-pci](https://github.com/DeviKamakshi/math261-project-2-post-pci)

## Repository Structure

```text
math261-project-2-post-pci/
│
├── project2_post_pci_analysis.R
├── project2_post_pci_report.qmd
├── project2_post_pci_report.pdf
├── README.md
├── figures/
│   ├── 02_stent_diameter_relationships.png
│   ├── 03_initial_full_model_diagnostics.png
│   ├── 04_final_full_model_diagnostics.png
│   ├── 05_lasso_cross_validation.png
│   ├── 07_observed_vs_fitted.png
│   ├── 08_cross_validated_predictions.png
│   ├── 09_cooks_distance.png
│   └── 10_prediction_intervals.png
```

The removed screenshots of R console output are not included in the repository. The missing-value results and final-model results are presented as formatted tables and written explanations in the report.

## How to Reproduce the Analysis

1. Download the Excel dataset from Dryad using the link provided in the Data Source section.
2. Open `project2_post_pci_analysis.R` in RStudio.
3. Install the required R packages if they are not already installed.
4. Run the R script.
5. When prompted, select the downloaded Excel file.
6. The script creates the regression models, diagnostic plots, Cook's distance plot, LASSO results, prediction intervals, and cross-validation results.
7. Save the generated figure files in the same folder as the QMD file.
8. Keep the QMD file, R script, PDF, README, and figure files in the same project directory.
9. Render `project2_post_pci_report.qmd` to create the final report.

The report can be rendered using:

```bash
quarto render project2_post_pci_report.qmd
```

## Main R Packages

The main R packages used in the analysis are:

- `tidyverse`
- `readxl`
- `janitor`
- `skimr`
- `car`
- `glmnet`
- `rsample`
- `broom`

## Use of Generative AI

ChatGPT was used to help organize the R analysis, explain regression concepts, identify errors in the R code, generate and revise portions of the R code, suggest relevant visualizations, and improve the structure of the report.

I reviewed, modified, and ran the code myself. I checked that the reported results matched my own R output, and I made the final decisions about the analysis, interpretation, and conclusions.