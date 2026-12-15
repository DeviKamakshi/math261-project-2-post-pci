# Project 2: Predicting Post-PCI Minimal Stent Diameter

library(tidyverse)
library(readxl)
library(janitor)
library(car)
library(glmnet)
library(rsample)
library(broom)


# Import data
data <- read_excel(file.choose()) |>
  clean_names()

dim(data)
glimpse(data)


# Variables used in the analysis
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


# Clean variables and keep original row number
data_clean <- data |>
  mutate(original_row = row_number()) |>
  mutate(
    across(
      all_of(model_variables),
      ~ readr::parse_number(as.character(.))
    )
  )


# Missing values
missing_values <- data_clean |>
  summarise(
    across(
      all_of(model_variables),
      ~ sum(is.na(.))
    )
  ) |>
  pivot_longer(
    everything(),
    names_to = "variable",
    values_to = "missing_count"
  ) |>
  arrange(desc(missing_count))

missing_values


# Complete cases
analysis_data <- data_clean |>
  select(
    original_row,
    all_of(model_variables)
  ) |>
  drop_na()

dim(analysis_data)

summary(
  analysis_data |>
    select(-original_row)
)


# Create folder for figures
dir.create(
  "figures",
  showWarnings = FALSE
)


# Response distribution
response_plot <- ggplot(
  analysis_data,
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
  "figures/01_response_distribution.png",
  response_plot,
  width = 7,
  height = 5,
  dpi = 300
)


# Full multiple regression model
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

full_coefficients <- tidy(
  full_model,
  conf.int = TRUE
)

full_coefficients

full_fit <- glance(full_model)

full_fit


# Full-model diagnostics
png(
  "figures/02_full_model_diagnostics.png",
  width = 1800,
  height = 1400,
  res = 250
)

par(mfrow = c(2, 2))
plot(full_model)
par(mfrow = c(1, 1))

dev.off()


# Influential observations
cooks <- cooks.distance(full_model)

sort(
  cooks,
  decreasing = TRUE
)[1:10]

most_influential <- which.max(cooks)

most_influential

analysis_data[most_influential, ] |>
  print(width = Inf)


# Observation 68 corresponds to original row 212.
# Check the value in the original data.
data[212, ] |>
  select(
    minimal_stent_diameter,
    proximal_stent_diameter,
    distal_stent_diameter,
    lesion_length,
    stent_length
  )


# Cook's distance plot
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
  geom_col(
    fill = "steelblue"
  ) +
  geom_hline(
    yintercept = cook_cutoff,
    linetype = "dashed",
    color = "darkred"
  ) +
  geom_text(
    data = cooks_data |>
      filter(
        observation == most_influential
      ),
    aes(label = observation),
    vjust = -0.5
  ) +
  labs(
    title = "Cook's Distance for the Full Model",
    x = "Observation",
    y = "Cook's distance"
  ) +
  theme_minimal()

cooks_plot

ggsave(
  "figures/03_cooks_distance.png",
  cooks_plot,
  width = 7,
  height = 5,
  dpi = 300
)


# Multicollinearity
full_vif <- vif(full_model)

full_vif


# LASSO variable selection
set.seed(123)

x <- model.matrix(
  minimal_stent_diameter ~
    age +
    percent_stenosis +
    stenotic_flow_reserve_pre_pci +
    lesion_length +
    proximal_stent_diameter +
    distal_stent_diameter +
    stent_length,
  data = analysis_data
)[, -1]

y <- analysis_data$minimal_stent_diameter

lasso_cv <- cv.glmnet(
  x = x,
  y = y,
  alpha = 1,
  nfolds = 10,
  standardize = TRUE
)

lasso_cv$lambda.min
lasso_cv$lambda.1se

coef(
  lasso_cv,
  s = "lambda.min"
)

coef(
  lasso_cv,
  s = "lambda.1se"
)


# Save LASSO plot
png(
  "figures/04_lasso_cross_validation.png",
  width = 1600,
  height = 1200,
  res = 250
)

plot(lasso_cv)

dev.off()


# Candidate model: proximal + distal
proximal_distal_model <- lm(
  minimal_stent_diameter ~
    proximal_stent_diameter +
    distal_stent_diameter,
  data = analysis_data
)

summary(proximal_distal_model)

proximal_distal_coefficients <- tidy(
  proximal_distal_model,
  conf.int = TRUE
)

proximal_distal_coefficients


# Candidate model: distal only
distal_model <- lm(
  minimal_stent_diameter ~
    distal_stent_diameter,
  data = analysis_data
)

summary(distal_model)

distal_coefficients <- tidy(
  distal_model,
  conf.int = TRUE
)

distal_coefficients


# Compare AIC
AIC(
  full_model,
  proximal_distal_model,
  distal_model
)


# 10-fold cross-validation for all three models
set.seed(123)

folds <- vfold_cv(
  analysis_data,
  v = 10
)

cv_predictions <- map2_dfr(
  folds$splits,
  seq_along(folds$splits),
  function(split, fold_number) {
    
    train_data <- analysis(split)
    test_data <- assessment(split)
    
    full_cv <- lm(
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
    
    proximal_distal_cv <- lm(
      minimal_stent_diameter ~
        proximal_stent_diameter +
        distal_stent_diameter,
      data = train_data
    )
    
    distal_cv <- lm(
      minimal_stent_diameter ~
        distal_stent_diameter,
      data = train_data
    )
    
    tibble(
      fold = fold_number,
      original_row = test_data$original_row,
      observed = test_data$minimal_stent_diameter,
      
      full = predict(
        full_cv,
        newdata = test_data
      ),
      
      proximal_distal = predict(
        proximal_distal_cv,
        newdata = test_data
      ),
      
      distal_only = predict(
        distal_cv,
        newdata = test_data
      )
    )
  }
)


# Cross-validation results
cv_results <- cv_predictions |>
  pivot_longer(
    cols = c(
      full,
      proximal_distal,
      distal_only
    ),
    names_to = "model",
    values_to = "predicted"
  ) |>
  group_by(model) |>
  summarise(
    RMSE = sqrt(
      mean(
        (observed - predicted)^2
      )
    ),
    MAE = mean(
      abs(
        observed - predicted
      )
    ),
    R2 = 1 -
      sum(
        (observed - predicted)^2
      ) /
      sum(
        (observed - mean(observed))^2
      ),
    .groups = "drop"
  )

cv_results


# Model comparison table
model_comparison <- tibble(
  model = c(
    "Full model",
    "Proximal + distal",
    "Distal only"
  ),
  
  R2 = c(
    glance(full_model)$r.squared,
    glance(proximal_distal_model)$r.squared,
    glance(distal_model)$r.squared
  ),
  
  adjusted_R2 = c(
    glance(full_model)$adj.r.squared,
    glance(proximal_distal_model)$adj.r.squared,
    glance(distal_model)$adj.r.squared
  ),
  
  RSE = c(
    glance(full_model)$sigma,
    glance(proximal_distal_model)$sigma,
    glance(distal_model)$sigma
  ),
  
  AIC = c(
    AIC(full_model),
    AIC(proximal_distal_model),
    AIC(distal_model)
  )
)


# Add cross-validation results to the table
cv_table <- cv_results |>
  mutate(
    model = case_when(
      model == "full" ~ "Full model",
      model == "proximal_distal" ~ "Proximal + distal",
      model == "distal_only" ~ "Distal only"
    )
  ) |>
  rename(
    CV_RMSE = RMSE,
    CV_MAE = MAE,
    CV_R2 = R2
  )

model_comparison <- model_comparison |>
  left_join(
    cv_table,
    by = "model"
  )

model_comparison


# Final model
final_model <- proximal_distal_model

summary(final_model)

final_coefficients <- tidy(
  final_model,
  conf.int = TRUE
)

final_coefficients

final_fit <- glance(final_model)

final_fit


# VIF for final model
final_vif <- vif(final_model)

final_vif


# Final-model diagnostics
png(
  "figures/05_final_model_diagnostics.png",
  width = 1800,
  height = 1400,
  res = 250
)

par(mfrow = c(2, 2))
plot(final_model)
par(mfrow = c(1, 1))

dev.off()


# Response and final predictors
scatter_data <- analysis_data |>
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
  facet_wrap(
    ~ predictor,
    scales = "free_x"
  ) +
  labs(
    title = "Minimal Stent Diameter and Stent Dimensions",
    x = "Stent diameter (mm)",
    y = "Minimal stent diameter (mm)"
  ) +
  theme_minimal()

scatter_plot

ggsave(
  "figures/06_stent_diameter_relationships.png",
  scatter_plot,
  width = 8,
  height = 5,
  dpi = 300
)


# Observed versus fitted
fitted_data <- analysis_data |>
  mutate(
    fitted = predict(final_model)
  )

fitted_plot <- ggplot(
  fitted_data,
  aes(
    x = minimal_stent_diameter,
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
    x = "Observed diameter (mm)",
    y = "Fitted diameter (mm)"
  ) +
  theme_minimal()

fitted_plot

ggsave(
  "figures/07_observed_vs_fitted.png",
  fitted_plot,
  width = 7,
  height = 5,
  dpi = 300
)


# Coefficient plot
coefficient_data <- tidy(
  final_model,
  conf.int = TRUE
) |>
  filter(
    term != "(Intercept)"
  )

coefficient_plot <- ggplot(
  coefficient_data,
  aes(
    x = reorder(term, estimate),
    y = estimate
  )
) +
  geom_point(
    size = 3
  ) +
  geom_errorbar(
    aes(
      ymin = conf.low,
      ymax = conf.high
    ),
    width = 0.2
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  coord_flip() +
  labs(
    title = "Final Model Coefficients",
    x = "Predictor",
    y = "Estimate with 95% confidence interval"
  ) +
  theme_minimal()

coefficient_plot

ggsave(
  "figures/08_final_model_coefficients.png",
  coefficient_plot,
  width = 7,
  height = 5,
  dpi = 300
)


# Cross-validated prediction plot
cv_plot_data <- cv_predictions |>
  select(
    observed,
    full,
    proximal_distal,
    distal_only
  ) |>
  pivot_longer(
    cols = c(
      full,
      proximal_distal,
      distal_only
    ),
    names_to = "model",
    values_to = "prediction"
  ) |>
  mutate(
    model = case_when(
      model == "full" ~ "Full model",
      model == "proximal_distal" ~ "Proximal + distal",
      model == "distal_only" ~ "Distal only"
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
    x = "Observed diameter (mm)",
    y = "Predicted diameter (mm)"
  ) +
  theme_minimal()

cv_plot

ggsave(
  "figures/09_cross_validated_predictions.png",
  cv_plot,
  width = 9,
  height = 5,
  dpi = 300
)


# Prediction intervals
prediction_values <- predict(
  final_model,
  newdata = analysis_data,
  interval = "prediction",
  level = 0.95
)

prediction_data <- analysis_data |>
  mutate(
    predicted = prediction_values[, "fit"],
    lower = prediction_values[, "lwr"],
    upper = prediction_values[, "upr"]
  ) |>
  arrange(predicted) |>
  mutate(
    order = row_number()
  )

prediction_plot <- ggplot(
  prediction_data,
  aes(x = order)
) +
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.3
  ) +
  geom_line(
    aes(y = predicted)
  ) +
  geom_point(
    aes(y = minimal_stent_diameter)
  ) +
  labs(
    title = "Predicted Minimal Stent Diameter with 95% Prediction Intervals",
    x = "Patients ordered by predicted value",
    y = "Minimal stent diameter (mm)"
  ) +
  theme_minimal()

prediction_plot

ggsave(
  "figures/10_prediction_intervals.png",
  prediction_plot,
  width = 8,
  height = 5,
  dpi = 300
)


# Example prediction interval
example_index <- which.min(
  abs(
    prediction_data$predicted -
      median(prediction_data$predicted)
  )
)

prediction_example <- prediction_data[
  example_index,
  c(
    "original_row",
    "proximal_stent_diameter",
    "distal_stent_diameter",
    "predicted",
    "lower",
    "upper"
  )
]

prediction_example


# Sensitivity analysis
# Original row 212 is removed only to examine its influence.
sensitivity_data <- analysis_data |>
  filter(
    original_row != 212
  )

nrow(sensitivity_data)


# Full sensitivity model
sensitivity_full_model <- lm(
  minimal_stent_diameter ~
    age +
    percent_stenosis +
    stenotic_flow_reserve_pre_pci +
    lesion_length +
    proximal_stent_diameter +
    distal_stent_diameter +
    stent_length,
  data = sensitivity_data
)

summary(sensitivity_full_model)


# Final-model sensitivity analysis
sensitivity_final_model <- lm(
  minimal_stent_diameter ~
    proximal_stent_diameter +
    distal_stent_diameter,
  data = sensitivity_data
)

summary(sensitivity_final_model)

sensitivity_coefficients <- tidy(
  sensitivity_final_model,
  conf.int = TRUE
)

sensitivity_coefficients


# Compare primary and sensitivity analyses
sensitivity_comparison <- tibble(
  analysis = c(
    "Primary full",
    "Sensitivity full",
    "Primary final",
    "Sensitivity final"
  ),
  
  n = c(
    84,
    83,
    84,
    83
  ),
  
  R2 = c(
    glance(full_model)$r.squared,
    glance(sensitivity_full_model)$r.squared,
    glance(final_model)$r.squared,
    glance(sensitivity_final_model)$r.squared
  ),
  
  adjusted_R2 = c(
    glance(full_model)$adj.r.squared,
    glance(sensitivity_full_model)$adj.r.squared,
    glance(final_model)$adj.r.squared,
    glance(sensitivity_final_model)$adj.r.squared
  ),
  
  RSE = c(
    glance(full_model)$sigma,
    glance(sensitivity_full_model)$sigma,
    glance(final_model)$sigma,
    glance(sensitivity_final_model)$sigma
  ),
  
  AIC = c(
    AIC(full_model),
    AIC(sensitivity_full_model),
    AIC(final_model),
    AIC(sensitivity_final_model)
  )
)

sensitivity_comparison


# Save numerical results
write.csv(
  final_coefficients,
  "final_model_coefficients.csv",
  row.names = FALSE
)

write.csv(
  model_comparison,
  "model_comparison.csv",
  row.names = FALSE
)

write.csv(
  cv_results,
  "cross_validation_results.csv",
  row.names = FALSE
)

write.csv(
  sensitivity_comparison,
  "sensitivity_analysis.csv",
  row.names = FALSE
)

write.csv(
  data.frame(
    predictor = names(full_vif),
    VIF = as.numeric(full_vif)
  ),
  "full_model_vif.csv",
  row.names = FALSE
)


# Main results
final_coefficients
final_fit
full_vif
final_vif
model_comparison
cv_results
prediction_example
sensitivity_comparison