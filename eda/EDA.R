# install.packages(c("tidyverse", "corrplot", "car"))

library(tidyverse)
library(corrplot)
library(car)        
library(skimr)
library(broom)
library(patchwork)

sink('outputs/eda.txt')

kepler_data <- read_csv("data/cumulative.csv")

kepler_clean <- kepler_data %>%
  select(
    koi_disposition, 
    koi_period, koi_impact, koi_duration, koi_depth, 
    koi_prad, koi_teq, koi_insol, 
    koi_steff, koi_slogg, koi_srad
  ) %>%
  drop_na() %>%
  filter(koi_disposition %in% c("CONFIRMED", "FALSE POSITIVE")) %>%
  mutate(
    koi_disposition = as.factor(koi_disposition),
    koi_disposition = fct_relevel(koi_disposition, "CONFIRMED")
  )

print(skim(kepler_clean))

cat("\n--- Transformed Features ---\n")

kepler_scaled <- kepler_clean %>%
  mutate(
    log_koi_period   = log10(koi_period + 1),
    log_koi_prad     = log10(koi_prad + 1),
    log_koi_insol    = log10(koi_insol + 1),
    log_koi_depth    = log10(koi_depth + 1),
    log_koi_srad     = log10(koi_srad + 1),
    log_koi_teq      = log10(koi_teq + 1),
    log_koi_impact   = log10(koi_impact + 1),
    log_koi_duration = log10(koi_duration + 1)
  ) %>%
  mutate(across(
    c(log_koi_period, log_koi_prad, log_koi_insol, log_koi_depth, 
      log_koi_srad, log_koi_teq, log_koi_impact, log_koi_duration, 
      koi_steff, koi_slogg), 
    ~ ( . - median(., na.rm = TRUE) ) / mad(., na.rm = TRUE), 
    
    .names = "{.col}_z"
  )) %>%
  select(koi_disposition, ends_with("_z"))


print(skim(kepler_scaled))

# Multivariate Collinearity Analysis (VIF)
cat("\n--- Collinearity (VIF) ---\n")

glm_dummy <- glm(koi_disposition ~ ., data = kepler_scaled, family = binomial())
vif_values <- car::vif(glm_dummy)
print(vif_values)


cat("\n--- Remove koi_teq ---\n")
kepler_scaled_small <- kepler_scaled %>%
  select(
    koi_disposition,
    log_koi_period_z, 
    log_koi_prad_z,
    log_koi_insol_z,
    log_koi_depth_z,
    log_koi_srad_z,
    # log_koi_teq_z,
    log_koi_impact_z, 
    log_koi_duration_z,
    koi_steff_z, 
    koi_slogg_z
    
    # Remove koi_teq "planet equilibrium temperature" (653 VIF)
    # It is proportional and should be calculated 
    # using koi_steff "stellar temperature", koi_srad "stellar radius" and possibly other variables
  )

glm_dummy <- glm(koi_disposition ~ ., data = kepler_scaled_small, family = binomial())
vif_values <- car::vif(glm_dummy)
print(vif_values)

cat("\n--- Remove koi_insol ---\n")
kepler_scaled_small <- kepler_scaled %>%
  select(
    koi_disposition,
    log_koi_period_z, 
    log_koi_prad_z,
    # log_koi_insol_z,
    log_koi_depth_z,
    log_koi_srad_z,
    # log_koi_teq_z,
    log_koi_impact_z, 
    log_koi_duration_z,
    koi_steff_z, 
    koi_slogg_z
    
    # Remove koi_insol "insolation flux" (69 VIF)
    # It is proportional and should be calculated 
    # using koi_steff "stellar temperature", koi_srad "stellar radius" and possibly other variables
  )

glm_dummy <- glm(koi_disposition ~ ., data = kepler_scaled_small, family = binomial())
vif_values <- car::vif(glm_dummy)
print(vif_values)

cat("\n--- Remove koi_depth ---\n")
kepler_scaled_small <- kepler_scaled %>%
  select(
    koi_disposition,
    log_koi_period_z, 
    log_koi_prad_z,
    # log_koi_insol_z,
    # log_koi_depth_z,
    log_koi_srad_z,
    # log_koi_teq_z,
    log_koi_impact_z, 
    log_koi_duration_z,
    koi_steff_z, 
    koi_slogg_z
    
    # Remove koi_depth "light curve depth" (69 VIF)
    # It is proportional and should be calculated 
    # using koi_prad "Planet Radius" and koi_srad "Stellar Radius" and possibly other variables
  )

glm_dummy <- glm(koi_disposition ~ ., data = kepler_scaled_small, family = binomial())
vif_values <- car::vif(glm_dummy)
print(vif_values)

cat("\n--- Remove koi_slogg ---\n")
kepler_scaled_small <- kepler_scaled %>%
  select(
    koi_disposition,
    log_koi_period_z, 
    log_koi_prad_z,
    # log_koi_insol_z,
    # log_koi_depth_z,
    log_koi_srad_z,
    # log_koi_teq_z,
    log_koi_impact_z, 
    log_koi_duration_z,
    koi_steff_z, 
    # koi_slogg_z
    
    # Remove koi_slogg "Stellar Gravity" (34 VIF)
    # It is proportional to koi_srad "Stellar Radius" and koi_steff "Stellar Temperature"
  )

glm_dummy <- glm(koi_disposition ~ ., data = kepler_scaled_small, family = binomial())
vif_values <- car::vif(glm_dummy)
print(vif_values)

features <- c(
  "log_koi_period_z", 
  "log_koi_prad_z", 
  "log_koi_srad_z", 
  "log_koi_impact_z", 
  "log_koi_duration_z", 
  "koi_steff_z"
)

all_interactions_formula <- as.formula(
  paste("koi_disposition ~ (", paste(features, collapse = " + "), ")^2")
)

screening_glm <- glm(
  all_interactions_formula, 
  data = kepler_scaled_small, 
  family = binomial(link = "logit")
)


interaction_ranking <- tidy(screening_glm) %>%
  filter(str_detect(term, ":")) %>%
  arrange(p.value) %>%
  mutate(
    is_significant = p.value < 0.05,
    effect_size = abs(estimate)
  )

cat("\n--- INTERACTION RANKING (from highest to lowest explanatory power) ---\n")
print(interaction_ranking, n = 15)

possible_pairs <- combn(features, 2, simplify = FALSE)

create_interaction_plot <- function(variable_pair) {
  var1 <- variable_pair[1]
  var2 <- variable_pair[2]
  
  ggplot(kepler_scaled_small, aes(x = .data[[var1]], y = .data[[var2]], color = koi_disposition)) +
    geom_point(alpha = 0.15, size = 0.8) +
    geom_density_2d(alpha = 0.9, linewidth = 0.5) +
    scale_color_manual(values = c("CONFIRMED" = "#2c7bb6", "FALSE POSITIVE" = "#d7191c")) +
    labs(
      subtitle = paste(var1, "X", var2),
      x = var1,
      y = var2
    ) +
    theme_minimal() +
    theme(
      plot.subtitle = element_text(size = 9, face = "bold"),
      axis.title = element_text(size = 8),
      legend.position = "none" # Remove legends to reduce clutter
    )
}

plot_list <- map(possible_pairs, create_interaction_plot)

sample_panel <- wrap_plots(plot_list[1:6], ncol = 3) + 
  plot_annotation(
    title = "Interaction Matrix (First 6 Pairs)",
    theme = theme(plot.title = element_text(size = 14, face = "bold"))
  )

print(sample_panel)

sample_panel <- wrap_plots(plot_list[7:15], ncol = 3) + 
  plot_annotation(
    title = "Interaction Matrix (Remaining 9 Pairs)",
    theme = theme(plot.title = element_text(size = 14, face = "bold"))
  )

print(sample_panel)



#pdf("Kepler_Interaction_Matrix.pdf", width = 10, height = 8)
#print(wrap_plots(plot_list[1:4], ncol = 2))
#print(wrap_plots(plot_list[5:8], ncol = 2))
#print(wrap_plots(plot_list[9:12], ncol = 2))
#print(wrap_plots(plot_list[13:15], ncol = 2))
#dev.off()

sink()
