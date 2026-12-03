library(tidyverse)
library(tidymodels)
library(rstanarm)
library(bayesplot)
library(corrplot)
library(HDInterval)
library(tidybayes)
library(ggplot2)
library(pROC)
library(caret)
library(matrixStats)

color_scheme_set("mix-blue-red")

sink('outputs/prediction_model_giant.txt')

raw_planets <- read_csv('data/cumulative.csv')

model_predictors <- c(
  'orbital_period_days', 'impact_parameter', 'transit_duration_hours', 
  'transit_depth_ppm', 'planet_radius_earth', 'equilibrium_temperature_k', 'insolation', 
  'model_snr', 'tce_planet_number', 'right_ascension', 'declination', 'kepler_magnitude', 
  'stellar_temperature_k', 'stellar_log_gravity', 'stellar_radius_solar'
)

planets <- raw_planets %>%
  filter(koi_disposition %in% c("CONFIRMED", "FALSE POSITIVE")) %>%
  rename(
    orbital_period_days = koi_period,
    insolation = koi_insol,
    transit_duration_hours = koi_duration,
    transit_depth_ppm = koi_depth,
    planet_radius_earth = koi_prad,
    impact_parameter = koi_impact,
    equilibrium_temperature_k = koi_teq,
    model_snr = koi_model_snr,
    tce_planet_number = koi_tce_plnt_num,
    kepler_magnitude = koi_kepmag,
    stellar_temperature_k = koi_steff,
    stellar_log_gravity = koi_slogg,
    stellar_radius_solar = koi_srad,
    right_ascension = ra,
    declination = dec
  ) %>%
  drop_na(any_of(model_predictors)) %>%
  mutate(koi_disposition = factor(koi_disposition, levels = c("FALSE POSITIVE", "CONFIRMED")))

set.seed(42)
split <- initial_split(planets, prop = 0.70, strata = koi_disposition)
train_data <- training(split)
test_data  <- testing(split)

# ZNORM
normalization_recipe <- recipe(koi_disposition ~ ., data = train_data) %>%
  step_normalize(all_numeric_predictors()) %>%
  prep()

train_data <- bake(normalization_recipe, new_data = NULL)
test_data  <- bake(normalization_recipe, new_data = test_data)

model_formula <- as.formula(paste("koi_disposition ~", paste(model_predictors, collapse = " + ")))

fit_model_with_prior <- function(coefficient_prior, intercept_prior) {
  stan_glm(
    formula = model_formula,
    data = train_data,
    family = binomial(link = "logit"),
    prior = coefficient_prior,
    prior_intercept = intercept_prior,
    chains = 4,         
    cores = 4,          
    iter = 4000,
    seed = 42,
    refresh = 500
  )
}

model_t_original <- fit_model_with_prior(
  coefficient_prior = student_t(df = 3, location = 0, scale = 2.5, autoscale = TRUE),
  intercept_prior = student_t(df = 3, location = 0, scale = 5, autoscale = TRUE)
)

model_t_diffuse <- fit_model_with_prior(
  coefficient_prior = student_t(df = 3, location = 0, scale = 100, autoscale = TRUE),
  intercept_prior = student_t(df = 3, location = 0, scale = 100, autoscale = TRUE)
)

model_normal <- fit_model_with_prior(
  coefficient_prior = normal(location = 0, scale = 2.5, autoscale = TRUE),
  intercept_prior = normal(location = 0, scale = 5, autoscale = TRUE)
)

model_laplace <- fit_model_with_prior(
  coefficient_prior = laplace(location = 0, scale = 2.5, autoscale = TRUE),
  intercept_prior = normal(location = 0, scale = 5, autoscale = TRUE)
)

model_normal_restrictive <- fit_model_with_prior(
  coefficient_prior = normal(location = 0, scale = 0.5, autoscale = TRUE),
  intercept_prior = normal(location = 0, scale = 5, autoscale = TRUE)
)

model_cauchy <- fit_model_with_prior(
  coefficient_prior = cauchy(location = 0, scale = 2.5, autoscale = TRUE),
  intercept_prior = cauchy(location = 0, scale = 5, autoscale = TRUE)
)

model_cauchy_diffuse <- fit_model_with_prior(
  coefficient_prior = cauchy(location = 0, scale = 100, autoscale = TRUE),
  intercept_prior = cauchy(location = 0, scale = 100, autoscale = TRUE)
)

# Posterior analysis

plot_mcmc_diagnostics <- function(model, model_name, predictors, draws_per_chain = 1000) {
  cat(paste0("\n--- Generating MCMC Diagnostic Plots: ", model_name, " ---\n"))
  
  # Trace Plot
  p_trace <- mcmc_trace(model, pars = predictors) + 
    ggplot2::ggtitle(paste("Trace Plots -", model_name))
  print(p_trace)
  
  # Autocorrelation (ACF)
  acf_limit <- 1.96 / sqrt(draws_per_chain)
  p_acf <- mcmc_acf(model, pars = predictors) + 
    ggplot2::geom_hline(
      yintercept = c(-acf_limit, acf_limit), 
      linetype = "dashed", color = "#1c73b8", alpha = 0.7, linewidth = 0.8
    ) +
    ggplot2::ggtitle(paste("Autocorrelation Function (ACF) -", model_name), 
                     subtitle = "Blue dashed lines indicate the 95% confidence interval for white noise")
  print(p_acf)
}

calculate_continuous_mode <- function(x) {
  d <- density(x)
  d$x[which.max(d$y)]
}

calculate_discrete_mode <- function(x) {
  frequency_table <- table(x)
  most_frequent_value <- names(frequency_table)[which.max(frequency_table)]
  return(as.numeric(most_frequent_value))
}

summarize_posterior <- function(model, model_name, predictors) {
  cat(paste0("\n--- Model Summary: ", model_name, " ---\n"))
  print(summary(model, digits = 3))
  
  cat(paste0("\n--- HPD Intervals (95%): ", model_name, " ---\n"))
  draw_matrix <- as.matrix(model)[, predictors]
  print(hdi(draw_matrix, credMass = 0.95))
  
  # HPD Plots
  base_plot <- model %>%
    gather_draws(!!!syms(predictors)) %>%
    ggplot(aes(y = .variable, x = .value)) +
    stat_halfeye(.width = 0.95, point_interval = mode_hdi, fill = "#1c73b8", alpha = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
    theme_minimal()
  
  p_hpd_full <- base_plot + 
    labs(title = paste("Posterior: HPD Intervals (95%) -", model_name),
         subtitle = "The red line at zero indicates no effect. Points represent the mode (MAP).",
         x = "Coefficient Estimate", y = "Predictors")
  
  p_hpd_zoom <- base_plot + 
    coord_cartesian(xlim = c(-0.04, 0.04)) +
    labs(title = paste("Posterior: Smaller Effects (95% HPD Zoom) -", model_name),
         subtitle = "Variables with large effects are visually clipped",
         x = "Coefficient Estimate (Zoom)", y = "Predictors")
  
  print(p_hpd_full)
  print(p_hpd_zoom)
  
  cat(paste0("\n--- Odds Ratio Table: ", model_name, " ---\n"))
  predictors_with_intercept <- c(predictors, "(Intercept)")
  odds_ratio_table <- model %>%
    gather_draws(!!!syms(predictors_with_intercept)) %>%
    mode_hdi(.width = 0.95) %>% 
    mutate(
      Odds_Ratio = exp(.value),
      HPD_Lower_OR = exp(.lower),
      HPD_Upper_OR = exp(.upper)
    ) %>%
    select(.variable, Odds_Ratio, HPD_Lower_OR, HPD_Upper_OR) %>%
    rename(Predictors = .variable) %>%
    arrange(desc(Odds_Ratio)) %>%
    mutate(across(where(is.numeric), ~ format(round(., 4), scientific = FALSE)))
  
  print(as.data.frame(odds_ratio_table))
}

evaluate_classification_performance <- function(model, model_name, train_data, test_data) {
  
  evaluate_estimator <- function(estimator_name, train_prob, test_prob, y_train, y_test) {
    train_roc <- roc(response = y_train, predictor = train_prob, levels = c("FALSE POSITIVE", "CONFIRMED"), quiet = TRUE)
    coords_roc <- coords(train_roc, "best", ret = c("threshold"), best.method = "youden")
    optimal_threshold <- coords_roc$threshold[1]
    
    test_roc <- roc(response = y_test, predictor = test_prob, levels = c("FALSE POSITIVE", "CONFIRMED"), quiet = TRUE)
    test_auc <- as.numeric(auc(test_roc))
    
    classification <- ifelse(test_prob >= optimal_threshold, "CONFIRMED", "FALSE POSITIVE")
    classification <- factor(classification, levels = c("FALSE POSITIVE", "CONFIRMED"))
    y_test_factor <- factor(y_test, levels = c("FALSE POSITIVE", "CONFIRMED"))
    
    cm <- confusionMatrix(classification, y_test_factor, positive = "CONFIRMED")
    
    metrics <- data.frame(
      Method = estimator_name, Threshold = round(optimal_threshold, 4), Test_AUC = round(test_auc, 4),
      Accuracy = round(cm$overall["Accuracy"], 4), Sensitivity = round(cm$byClass["Sensitivity"], 4),
      Specificity = round(cm$byClass["Specificity"], 4), F1_Score = round(cm$byClass["F1"], 4)
    )
    list(metrics = metrics, matrix = cm$table, roc = test_roc)
  }
  
  train_prob_matrix <- posterior_epred(model)
  test_prob_matrix <- posterior_epred(model, newdata = test_data)
  
  mean_result <- evaluate_estimator("Mean", apply(train_prob_matrix, 2, mean), apply(test_prob_matrix, 2, mean), train_data$koi_disposition, test_data$koi_disposition)
  median_result <- evaluate_estimator("Median", apply(train_prob_matrix, 2, median), apply(test_prob_matrix, 2, median), train_data$koi_disposition, test_data$koi_disposition)
  mode_result <- evaluate_estimator("Mode", apply(train_prob_matrix, 2, calculate_continuous_mode), apply(test_prob_matrix, 2, calculate_continuous_mode), train_data$koi_disposition, test_data$koi_disposition)
  
  cat(paste0("\n--- Test Performance Comparison: ", model_name, " ---\n"))
  print(bind_rows(mean_result$metrics, median_result$metrics, mode_result$metrics) %>% as.data.frame())
  
  plot(mean_result$roc, col = "#1c73b8", lwd = 2, main = paste("ROC - Test Set -", model_name))
  plot(median_result$roc, col = "#d95f02", lwd = 2, add = TRUE, lty = 2)
  plot(mode_result$roc, col = "#1b9e77", lwd = 2, add = TRUE, lty = 3)
  legend("bottomright", 
         legend = c(paste("Mean (AUC:", round(auc(mean_result$roc), 3), ")"),
                    paste("Median (AUC:", round(auc(median_result$roc), 3), ")"),
                    paste("Mode (AUC:", round(auc(mode_result$roc), 3), ")")), 
         col = c("#1c73b8", "#d95f02", "#1b9e77"), lwd = 2, lty = c(1, 2, 3))
}

analyze_posterior_predictive <- function(model, model_name, test_data) {
  cat(paste0("\n--- Z|Y predictive distribution: ", model_name, " ---\n"))
  
  Z_predictive <- posterior_predict(model, newdata = test_data)
  y_observed <- as.numeric(test_data$koi_disposition) - 1
  
  color_scheme_set("mix-blue-red")
  p_ppc <- ppc_bars(y = y_observed, yrep = Z_predictive) +
    labs(title = paste("Posterior Predictive Distribution (Z | Y) -", model_name),
         subtitle = "Dark bars: Observed Data | Light bars: Simulated Uncertainty (Z)",
         x = "Class (0 = False Positive, 1 = Confirmed)", y = "Count") +
    theme_minimal()
  print(p_ppc)
  
  extract_statistics <- function(counts, class_name) {
    cat(paste("\n---", class_name, "---\n"))
    cat("Black Point (Median):", median(counts), "\n")
    cat("Mode:", calculate_discrete_mode(counts), "\n")
    cat("Mean:", mean(counts), "\n")
    interval <- quantile(counts, probs = c(0.025, 0.975))
    cat("Lower Bound (2.5%):", interval[1], "\n")
    cat("Upper Bound (97.5%):", interval[2], "\n")
  }
  
  extract_statistics(rowSums(Z_predictive == 1), "Class 1 (CONFIRMED)")
  extract_statistics(rowSums(Z_predictive == 0), "Class 0 (FALSE POSITIVE)")
}

evaluate_test_lpd <- function(model, model_name, test_data) {
  cat(paste0("\n--- Test Log Predictive Density (LPD): ", model_name, " ---\n"))
  
  # Generate the S x N matrix of test log-likelihoods
  log_lik_matrix <- log_lik(model, newdata = test_data)
  
  S <- nrow(log_lik_matrix) # Number of MCMC draws
  
  # Compute the log of the mean probability for each observation
  # Use logSumExp for numerical stability
  lpd_per_observation <- apply(log_lik_matrix, 2, function(x) logSumExp(x) - log(S))
  
  # Compute the total for the model
  lpd_total <- sum(lpd_per_observation)
  
  cat("LPD Total:", round(lpd_total, 4), "\n")
  cat("(Higher / less negative values are better)\n")
  
  return(lpd_total)
}

plot_mcmc_diagnostics(model_t_original, "Student-t Model t_3(0, 2.5)", model_predictors)
summarize_posterior(model_t_original, "Student-t Model t_3(0, 2.5)", model_predictors)
evaluate_classification_performance(model_t_original, "Student-t Model t_3(0, 2.5)", train_data, test_data)
analyze_posterior_predictive(model_t_original, "Student-t Model t_3(0, 2.5)", test_data)
evaluate_test_lpd(model_t_original, "Student-t Model t_3(0, 2.5)", test_data)

plot_mcmc_diagnostics(model_t_diffuse, "Student-t Model t_3(0, 100)", model_predictors)
summarize_posterior(model_t_diffuse, "Student-t Model t_3(0, 100)", model_predictors)
evaluate_classification_performance(model_t_diffuse, "Student-t Model t_3(0, 100)", train_data, test_data)
analyze_posterior_predictive(model_t_diffuse, "Student-t Model t_3(0, 100)", test_data)
evaluate_test_lpd(model_t_diffuse, "Student-t Model t_3(0, 100)", test_data)

plot_mcmc_diagnostics(model_normal, "Normal Model", model_predictors)
summarize_posterior(model_normal, "Normal Model", model_predictors)
evaluate_classification_performance(model_normal, "Normal Model", train_data, test_data)
analyze_posterior_predictive(model_normal, "Normal Model", test_data)
evaluate_test_lpd(model_normal, "Normal Model", test_data)

plot_mcmc_diagnostics(model_laplace, "Laplace Model", model_predictors)
summarize_posterior(model_laplace, "Laplace Model", model_predictors)
evaluate_classification_performance(model_laplace, "Laplace Model", train_data, test_data)
analyze_posterior_predictive(model_laplace, "Laplace Model", test_data)
evaluate_test_lpd(model_laplace, "Laplace Model", test_data)

plot_mcmc_diagnostics(model_normal_restrictive, "Restrictive Normal Model (scale = 0.5)", model_predictors)
summarize_posterior(model_normal_restrictive, "Restrictive Normal Model (scale = 0.5)", model_predictors)
evaluate_classification_performance(model_normal_restrictive, "Restrictive Normal Model (scale = 0.5)", train_data, test_data)
analyze_posterior_predictive(model_normal_restrictive, "Restrictive Normal Model (scale = 0.5)", test_data)
evaluate_test_lpd(model_normal_restrictive, "Restrictive Normal Model (scale = 0.5)", test_data)

plot_mcmc_diagnostics(model_cauchy, "Cauchy Model", model_predictors)
summarize_posterior(model_cauchy, "Cauchy Model", model_predictors)
evaluate_classification_performance(model_cauchy, "Cauchy Model", train_data, test_data)
analyze_posterior_predictive(model_cauchy, "Cauchy Model", test_data)
evaluate_test_lpd(model_cauchy, "Cauchy Model", test_data)

plot_mcmc_diagnostics(model_cauchy_diffuse, "Diffuse Cauchy Model", model_predictors)
summarize_posterior(model_cauchy_diffuse, "Diffuse Cauchy Model", model_predictors)
evaluate_classification_performance(model_cauchy_diffuse, "Diffuse Cauchy Model", train_data, test_data)
analyze_posterior_predictive(model_cauchy_diffuse, "Diffuse Cauchy Model", test_data)
evaluate_test_lpd(model_cauchy_diffuse, "Diffuse Cauchy Model", test_data)

sink()