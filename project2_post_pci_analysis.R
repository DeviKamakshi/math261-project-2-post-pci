############################################################
# Project 2: Predicting Post-PCI Minimal Stent Diameter
############################################################

# Install packages only once
install.packages(c(
  "tidyverse",
  "readxl",
  "janitor",
  "skimr",
  "GGally",
  "car",
  "glmnet",
  "rsample",
  "yardstick",
  "broom"
))

# Load packages
library(tidyverse)
library(readxl)
library(janitor)
library(skimr)
library(GGally)
library(car)
library(glmnet)
library(rsample)
library(yardstick)
library(broom)

############################################################
# 1. Import and inspect the data
############################################################

data <- read_excel(file.choose()) |>
  clean_names()

dim(data)
names(data)
glimpse(data)
skim(data)

############################################################
# 2. Select and clean the variables
############################################################

model_variables <- c(
  "minimal_stent_diameter",
  "age",
  "percent_stenosis",
  "stenotic_flow_reserve_pre_pci",
  "lesion_length",
  "proximal_stent_diameter",
  "distal_stent_diameter",
  "stent_length"
)

# Convert selected variables to numeric.
# Text values such as "NA" become missing values.
data_clean <- data |>
  mutate(
    across(
      all_of(model_variables),
      ~ readr::parse_number(as.character(.))
    )
  )

############################################################
# 3. Examine missing values
############################################################

missing_values <- data_clean |>
  summarise(across(everything(), ~ sum(is.na(.)))) |>
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "missing_count"
  ) |>
  arrange(desc(missing_count))

missing_values |>
  filter(variable %in% model_variables)

############################################################
# 4. Create the complete-case dataset
############################################################

analysis_data <- data_clean |>
  select(all_of(model_variables)) |>
  drop_na()

dim(analysis_data)

############################################################
# 5. Fit the initial full model
############################################################

full_model <- lm(
  minimal_stent_diameter ~
    age +
    percent_stenosis +
    stenotic_flow_reserve_pre_pci +
    lesion_length +
    proximal_stent_diameter +
    distal_stent_diameter +
    stent_length,
  data = analysis_data
)

summary(full_model)

############################################################
# 6. Save diagnostic plots for the initial full model
############################################################

png(
  "03_initial_full_model_diagnostics.png",
  width = 1800,
  height = 1400,
  res = 250
)

par(mfrow = c(2, 2))
plot(full_model)
par(mfrow = c(1, 1))

dev.off()

############################################################
# 7. Examine influential observations
############################################################

cooks <- cooks.distance(full_model)

# Ten largest Cook's distances
sort(cooks, decreasing = TRUE)[1:10]

# Inspect observation 68
print(analysis_data[68, ], width = Inf)

############################################################
# 8. Cook's distance plot
############################################################

cooks_data <- tibble(
  observation = seq_along(cooks),
  cooks_distance = as.numeric(cooks)
)

cook_cutoff <- 4 / nrow(analysis_data)

cooks_plot <- ggplot(
  cooks_data,
  aes(
    x = observation,
    y = cooks_distance
  )
) +
  geom_col(fill = "steelblue") +
  geom_hline(
    yintercept = cook_cutoff,
    linetype = "dashed",
    color = "darkred"
  ) +
  geom_text(
    data = cooks_data |>
      filter(observation == 68),
    aes(label = "68"),
    vjust = -0.5
  ) +
  labs(
    title = "Cook's Distance for the Initial Full Model",
    x = "Observation number",
    y = "Cook's distance"
  ) +
  theme_minimal()

cooks_plot

ggsave(
  "09_cooks_distance.png",
  cooks_plot,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
# 9. Sensitivity analysis without observation 68
############################################################

# Observation 68 has a minimal stent diameter of 0.04 mm.
# This value should be checked in the original Excel file.

model_without_68 <- lm(
  minimal_stent_diameter ~
    age +
    percent_stenosis +
    stenotic_flow_reserve_pre_pci +
    lesion_length +
    proximal_stent_diameter +
    distal_stent_diameter +
    stent_length,
  data = analysis_data[-68, ]
)

summary(model_without_68)

# Use the data without observation 68 for the remaining analysis
final_data <- analysis_data[-68, ]

############################################################
# 10. Fit the full model after removing observation 68
############################################################

final_full_model <- lm(
  minimal_stent_diameter ~
    age +
    percent_stenosis +
    stenotic_flow_reserve_pre_pci +
    lesion_length +
    proximal_stent_diameter +
    distal_stent_diameter +
    stent_length,
  data = final_data
)

summary(final_full_model)

############################################################
# 11. Save diagnostic plots for the updated full model
############################################################

png(
  "04_final_full_model_diagnostics.png",
  width = 1800,
  height = 1400,
  res = 250
)

par(mfrow = c(2, 2))
plot(final_full_model)
par(mfrow = c(1, 1))

dev.off()

############################################################
# 12. Check multicollinearity
############################################################

vif(final_full_model)

############################################################
# 13. Use LASSO for variable selection
############################################################

set.seed(123)

x <- model.matrix(
  minimal_stent_diameter ~ .,
  data = final_data
)[, -1]

y <- final_data$minimal_stent_diameter

lasso_cv <- cv.glmnet(
  x = x,
  y = y,
  alpha = 1,
  nfolds = 10,
  standardize = TRUE
)

lasso_cv$lambda.min
lasso_cv$lambda.1se

coef(lasso_cv, s = "lambda.min")
coef(lasso_cv, s = "lambda.1se")

############################################################
# 14. Save the LASSO plot
############################################################

png(
  "05_lasso_cross_validation.png",
  width = 1600,
  height = 1200,
  res = 250
)

plot(lasso_cv)

dev.off()

############################################################
# 15. Fit the reduced model selected by LASSO
############################################################

reduced_model <- lm(
  minimal_stent_diameter ~
    proximal_stent_diameter +
    distal_stent_diameter,
  data = final_data
)

summary(reduced_model)

############################################################
# 16. Compare the full and reduced models using AIC
############################################################

AIC(final_full_model, reduced_model)

############################################################
# 17. Check diagnostics for the reduced model
############################################################

png(
  "final_model_diagnostics_temp.png",
  width = 1800,
  height = 1400,
  res = 250
)

par(mfrow = c(2, 2))
plot(reduced_model)
par(mfrow = c(1, 1))

dev.off()

# Rename the diagnostic plot for the report
file.rename(
  "final_model_diagnostics_temp.png",
  "04_final_full_model_diagnostics.png"
)

# Check VIF for the reduced model
vif(reduced_model)

############################################################
# 18. Ten-fold cross-validation
############################################################

set.seed(123)

folds <- vfold_cv(final_data, v = 10)

cv_results <- map_dfr(folds$splits, function(split) {
  
  train_data <- analysis(split)
  test_data <- assessment(split)
  
  full_cv_model <- lm(
    minimal_stent_diameter ~
      age +
      percent_stenosis +
      stenotic_flow_reserve_pre_pci +
      lesion_length +
      proximal_stent_diameter +
      distal_stent_diameter +
      stent_length,
    data = train_data
  )
  
  reduced_cv_model <- lm(
    minimal_stent_diameter ~
      proximal_stent_diameter +
      distal_stent_diameter,
    data = train_data
  )
  
  full_pred <- predict(
    full_cv_model,
    newdata = test_data
  )
  
  reduced_pred <- predict(
    reduced_cv_model,
    newdata = test_data
  )
  
  actual <- test_data$minimal_stent_diameter
  
  tibble(
    model = c("Full model", "Reduced model"),
    
    RMSE = c(
      sqrt(mean((actual - full_pred)^2)),
      sqrt(mean((actual - reduced_pred)^2))
    ),
    
    MAE = c(
      mean(abs(actual - full_pred)),
      mean(abs(actual - reduced_pred))
    ),
    
    R2 = c(
      1 - sum((actual - full_pred)^2) /
        sum((actual - mean(actual))^2),
      1 - sum((actual - reduced_pred)^2) /
        sum((actual - mean(actual))^2)
    )
  )
})

cv_summary <- cv_results |>
  group_by(model) |>
  summarise(
    RMSE = mean(RMSE),
    MAE = mean(MAE),
    R2 = mean(R2)
  )

cv_summary

############################################################
# 19. Select the final model
############################################################

final_model <- reduced_model

summary(final_model)

############################################################
# 20. Create the figures folder
############################################################

dir.create("figures", showWarnings = FALSE)

############################################################
# 21. Response distribution
############################################################

response_plot <- ggplot(
  final_data,
  aes(x = minimal_stent_diameter)
) +
  geom_histogram(
    bins = 15,
    fill = "steelblue",
    color = "white"
  ) +
  labs(
    title = "Distribution of Post-PCI Minimal Stent Diameter",
    x = "Minimal stent diameter (mm)",
    y = "Number of patients"
  ) +
  theme_minimal()

response_plot

ggsave(
  "01_missing_values_and_response_distribution.png",
  response_plot,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
# 22. Relationships with the important predictors
############################################################

scatter_data <- final_data |>
  select(
    minimal_stent_diameter,
    proximal_stent_diameter,
    distal_stent_diameter
  ) |>
  pivot_longer(
    cols = c(
      proximal_stent_diameter,
      distal_stent_diameter
    ),
    names_to = "predictor",
    values_to = "predictor_value"
  )

scatter_plot <- ggplot(
  scatter_data,
  aes(
    x = predictor_value,
    y = minimal_stent_diameter
  )
) +
  geom_point(
    color = "steelblue",
    alpha = 0.7
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "darkred"
  ) +
  facet_wrap(~ predictor, scales = "free_x") +
  labs(
    title = "Minimal Stent Diameter and Stent Dimensions",
    x = "Predictor value",
    y = "Minimal stent diameter (mm)"
  ) +
  theme_minimal()

scatter_plot

ggsave(
  "02_stent_diameter_relationships.png",
  scatter_plot,
  width = 8,
  height = 5,
  dpi = 300
)

############################################################
# 23. Observed versus fitted values
############################################################

fitted_data <- final_data |>
  mutate(
    observed = minimal_stent_diameter,
    fitted = predict(final_model)
  )

fitted_plot <- ggplot(
  fitted_data,
  aes(
    x = observed,
    y = fitted
  )
) +
  geom_point(
    color = "steelblue",
    alpha = 0.75
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "darkred"
  ) +
  labs(
    title = "Observed and Fitted Minimal Stent Diameter",
    x = "Observed minimal stent diameter (mm)",
    y = "Fitted minimal stent diameter (mm)"
  ) +
  theme_minimal()

fitted_plot

ggsave(
  "07_observed_vs_fitted.png",
  fitted_plot,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
# 24. Final model coefficient plot
############################################################

coefficient_data <- tidy(
  final_model,
  conf.int = TRUE
) |>
  filter(term != "(Intercept)")

coefficient_plot <- ggplot(
  coefficient_data,
  aes(
    x = reorder(term, estimate),
    y = estimate
  )
) +
  geom_point(
    size = 3,
    color = "steelblue"
  ) +
  geom_errorbar(
    aes(
      ymin = conf.low,
      ymax = conf.high
    ),
    width = 0.2,
    color = "darkred"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  coord_flip() +
  labs(
    title = "Estimated Coefficients from the Final Model",
    x = "Predictor",
    y = "Estimated coefficient with 95% confidence interval"
  ) +
  theme_minimal()

coefficient_plot

ggsave(
  "06_final_model_coefficients.png",
  coefficient_plot,
  width = 7,
  height = 5,
  dpi = 300
)

############################################################
# 25. Cross-validated predictions
############################################################

set.seed(123)

cv_predictions <- map2_dfr(
  folds$splits,
  seq_along(folds$splits),
  function(split, fold_number) {
    
    train_data <- analysis(split)
    test_data <- assessment(split)
    
    full_cv_model <- lm(
      minimal_stent_diameter ~
        age +
        percent_stenosis +
        stenotic_flow_reserve_pre_pci +
        lesion_length +
        proximal_stent_diameter +
        distal_stent_diameter +
        stent_length,
      data = train_data
    )
    
    reduced_cv_model <- lm(
      minimal_stent_diameter ~
        proximal_stent_diameter +
        distal_stent_diameter,
      data = train_data
    )
    
    tibble(
      fold = fold_number,
      observed = test_data$minimal_stent_diameter,
      full_prediction = predict(
        full_cv_model,
        newdata = test_data
      ),
      reduced_prediction = predict(
        reduced_cv_model,
        newdata = test_data
      )
    )
  }
)

cv_plot_data <- cv_predictions |>
  pivot_longer(
    cols = c(
      full_prediction,
      reduced_prediction
    ),
    names_to = "model",
    values_to = "prediction"
  ) |>
  mutate(
    model = case_when(
      model == "full_prediction" ~ "Full model",
      model == "reduced_prediction" ~ "Reduced model"
    )
  )

cv_plot <- ggplot(
  cv_plot_data,
  aes(
    x = observed,
    y = prediction
  )
) +
  geom_point(
    color = "steelblue",
    alpha = 0.7
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "darkred"
  ) +
  facet_wrap(~ model) +
  labs(
    title = "Cross-Validated Predictions",
    x = "Observed minimal stent diameter (mm)",
    y = "Predicted minimal stent diameter (mm)"
  ) +
  theme_minimal()

cv_plot

ggsave(
  "08_cross_validated_predictions.png",
  cv_plot,
  width = 8,
  height = 5,
  dpi = 300
)

############################################################
# 26. Prediction intervals for the final model
############################################################

prediction_values <- predict(
  final_model,
  newdata = final_data,
  interval = "prediction",
  level = 0.95
)

prediction_data <- final_data |>
  mutate(
    observed = minimal_stent_diameter,
    predicted = prediction_values[, "fit"],
    lower = prediction_values[, "lwr"],
    upper = prediction_values[, "upr"]
  ) |>
  arrange(predicted) |>
  mutate(order = row_number())

prediction_plot <- ggplot(
  prediction_data,
  aes(x = order)
) +
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    fill = "lightblue",
    alpha = 0.5
  ) +
  geom_line(
    aes(y = predicted),
    color = "darkblue",
    linewidth = 1
  ) +
  geom_point(
    aes(y = observed),
    color = "black",
    alpha = 0.7
  ) +
  labs(
    title = "Predicted Minimal Stent Diameter with 95% Prediction Intervals",
    x = "Patients ordered by predicted value",
    y = "Minimal stent diameter (mm)"
  ) +
  theme_minimal()

prediction_plot

ggsave(
  "10_prediction_intervals.png",
  prediction_plot,
  width = 8,
  height = 5,
  dpi = 300
)

############################################################
# 27. Display the main numerical results
############################################################

# Final coefficient estimates and confidence intervals
final_coefficients <- tidy(
  final_model,
  conf.int = TRUE
)

final_coefficients

# Final model fit statistics
final_fit <- glance(final_model) |>
  select(
    r.squared,
    adj.r.squared,
    sigma,
    statistic,
    p.value,
    df.residual
  )

final_fit

# AIC comparison
aic_results <- AIC(
  final_full_model,
  final_model
)

aic_results

# VIF values
vif_results <- vif(final_model)

vif_results

# Cross-validation results
cv_summary

############################################################
# 28. Save the main numerical results
############################################################

write.csv(
  final_coefficients,
  "final_model_coefficients.csv",
  row.names = FALSE
)

write.csv(
  cv_summary,
  "cross_validation_results.csv",
  row.names = FALSE
)

write.csv(
  aic_results,
  "aic_model_comparison.csv",
  row.names = TRUE
)