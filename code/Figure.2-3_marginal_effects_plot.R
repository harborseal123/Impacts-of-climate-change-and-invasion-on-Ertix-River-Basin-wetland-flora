# Clear console, environment, and garbage collect
cat("\014")       
rm(list=ls())     
gc()     

# Load packages required for mixed models, data handling, and plotting
library(readxl)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(car)
library(glmm.hp)
library(sjPlot)
library(patchwork)
library(ggpubr)
library(here)
library(ggeffects)
library(tibble)

# Set and confirm the working directory for this project run
setwd("C:/Users/qianh/Desktop/R/cxm")
getwd()

# Create output folders if they do not already exist
dir.create(here("result"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("plot"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("data"), showWarnings = FALSE, recursive = TRUE)

# Read the raw dataset from Excel
df <- read_xlsx("./data/data01.xlsx")

# Create a log-transformed response variable
df$native_richness.log <- log(df$native_richness)

# Log-transform (with offsets where needed) and standardize predictors
df <- df %>%
  mutate(
    tmp.scaled = as.numeric(scale(log(tmp + 2))),
    dem.scaled = as.numeric(scale(log(dem))),
    pre.scaled = as.numeric(scale(log(pre))),
    invasive_S.scaled = as.numeric(scale(log(invasive_S + 1))),
    naturalized_S.scaled = as.numeric(scale(log(naturalized_S + 1))),
    alien_S.scaled = as.numeric(scale(log(alien_S + 1))),
    invasive_P.scaled = as.numeric(scale(log(invasive_P + 1))),
    naturalized_P.scaled = as.numeric(scale(log(naturalized_P + 1))),
    alien_P.scaled = as.numeric(scale(log(alien_P + 1)))
  )

# Save the transformed dataset for reproducibility
write_csv(df, "./data/data.trans.csv")

# Backward stepwise selection using drop1() p-values for fixed effects
stepwise_backward <- function(model, alpha = 0.05) {
  current_model <- model

  repeat {
    drop_result <- drop1(current_model, test = "F")

    p_values <- drop_result$`Pr(>F)`
    valid_terms <- !is.na(p_values) & rownames(drop_result) != "<none>"

    if(sum(valid_terms) == 0) break

    max_p <- max(p_values[valid_terms])
    if(max_p <= alpha) break

    term_to_remove <- rownames(drop_result)[which.max(p_values)]
    cat("Removing:", term_to_remove, "(p =", round(max_p, 4), ")\n")

    current_model <- update(current_model, as.formula(paste(". ~ . -", term_to_remove)))
  }

  cat("\nFinal model formula:\n")
  print(formula(current_model))

  return(current_model)
}

# Run basic diagnostic plots and check multicollinearity via VIF
model_diagnostics <- function(model, model_name = "Model") {

  cat("\n========================================\n")
  cat("Model Diagnostics for:", model_name, "\n")
  cat("========================================\n\n")

  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

  plot(residuals(model) ~ fitted(model),
       main = "Residuals vs Fitted",
       xlab = "Fitted values",
       ylab = "Residuals",
       pch = 16, col = rgb(0, 0, 0, 0.5))
  abline(h = 0, col = "#f68385", lwd = 2)

  qqnorm(residuals(model),
         main = "Q-Q Plot of Residuals",
         pch = 16, col = rgb(0, 0, 0, 0.5))
  qqline(residuals(model), col = "#f68385", lwd = 2)

  random_effects <- ranef(model)$plot
  hist(random_effects[, 1],
       main = "Random Effects Distribution",
       xlab = "Random effects",
       col = "lightblue",
       border = "white")

  cooks_dist <- cooks.distance(model)
  plot(cooks_dist, type = "h",
       main = "Cook's Distance",
       xlab = "Observation",
       ylab = "Cook's distance",
       col = "steelblue",
       lwd = 2)
  abline(h = 4/length(cooks_dist), col = "#f68385", lty = 2)

  par(mfrow = c(1, 1))

  cat("\n--- Variance Inflation Factor (VIF) ---\n")
  if(length(fixef(model)) > 2) {
    vif_values <- vif(model)
    print(vif_values)

    if(any(vif_values > 10)) {
      cat("\nWarning: High multicollinearity detected (VIF > 10)\n")
    } else if(any(vif_values > 5)) {
      cat("\nCaution: Moderate multicollinearity (VIF > 5)\n")
    } else {
      cat("\nNo serious multicollinearity (all VIF < 5)\n")
    }
  } else {
    cat("Not enough predictors to calculate VIF\n")
  }

  cat("\n========================================\n\n")
}

# Extract fixed effects and optionally add hierarchical partitioning results
extract_results <- function(model, output_file, calculate_hp = TRUE) {

  cat("\n========================================\n")
  cat("Extracting Model Results\n")
  cat("========================================\n\n")

  result <- tidy(model, effects = "fixed")

  if(calculate_hp) {
    cat("Calculating hierarchical partitioning...\n")

    tryCatch({
      r_model <- glmm.hp(model)

      cat("\n--- R-squared Values ---\n")
      print(r_model$r.squaredGLMM)

      r_hp <- r_model$hierarchical.partitioning %>%
        as.data.frame() %>%
        rownames_to_column("term")

      result_final <- result %>%
        left_join(r_hp, by = "term") %>%
        filter(!is.na(p.value))

    }, error = function(e) {
      cat("\nWarning: Could not calculate hierarchical partitioning\n")
      cat("Using r.squaredGLMM instead...\n")

      r2 <- r.squaredGLMM(model)
      cat("\n--- R-squared Values ---\n")
      print(r2)

      result_final <<- result %>% filter(!is.na(p.value))
    })

  } else {
    result_final <- result %>% filter(!is.na(p.value))
  }

  write_csv(result_final, output_file)
  cat("\nResults saved to:", output_file, "\n")

  cat("\n========================================\n\n")

  return(result_final)
}

# Create a standardized effect plot using ggpredict() plus raw points and CI ribbon
create_effect_plot <- function(model, var_name, data,
                               x_label, y_label,
                               x_limits = NULL, y_limits = NULL,
                               x_breaks = NULL, y_breaks = NULL,
                               y_labels = NULL,
                               point_color = "#f68385",
                               point_fill = NA,
                               line_color = "black",
                               ribbon_fill = "grey70",
                               ribbon_alpha = 0.7) {

  pred_data <- ggpredict(model, terms = var_name)

  pred_df <- as.data.frame(pred_data)
  names(pred_df)[1] <- "x"

  response_var <- all.vars(formula(model))[1]

  raw_data <- data.frame(
    x = data[[var_name]],
    y = data[[response_var]]
  )

  p <- ggplot() +
    geom_point(data = raw_data,
               aes(x = x, y = y),
               shape = 21,
               color = point_color,
               fill = point_fill,
               size = 3,
               stroke = 1,
               alpha = 0.7) +
    geom_ribbon(data = pred_df,
                aes(x = x, ymin = conf.low, ymax = conf.high),
                fill = ribbon_fill,
                alpha = ribbon_alpha) +
    geom_line(data = pred_df,
              aes(x = x, y = predicted),
              color = line_color,
              size = 1) +
    theme_classic() +
    theme(
      axis.line = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, size = 1.2),
      axis.ticks = element_line(colour = "black", size = 1),
      axis.ticks.length = unit(0.2, "cm"),
      axis.text = element_text(family = "serif", colour = "black", size = 20),
      axis.title = element_text(family = "serif", colour = "black", size = 20),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background = element_rect(fill = "white", colour = NA)
    ) +
    labs(x = x_label, y = y_label)

  if(!is.null(x_limits) && !is.null(x_breaks)) {
    p <- p + scale_x_continuous(limits = x_limits, breaks = x_breaks, expand = c(0.02, 0.02))
  } else if(!is.null(x_limits)) {
    p <- p + scale_x_continuous(limits = x_limits, expand = c(0.02, 0.02))
  }

  if(!is.null(y_limits) && !is.null(y_breaks) && !is.null(y_labels)) {
    p <- p + scale_y_continuous(limits = y_limits, breaks = y_breaks, labels = y_labels, expand = c(0.02, 0.02))
  } else if(!is.null(y_limits) && !is.null(y_breaks)) {
    p <- p + scale_y_continuous(limits = y_limits, breaks = y_breaks, expand = c(0.02, 0.02))
  } else if(!is.null(y_limits)) {
    p <- p + scale_y_continuous(limits = y_limits, expand = c(0.02, 0.02))
  }

  return(p)
}

# Load transformed data, remove missing values, and define candidate predictors
getwd()
df <- read_csv("./data/data.trans.csv")
SD <- na.omit(df)

independent_vars <- c("tmp.scaled","pre.scaled","dem.scaled",
                      "invasive_S.scaled","naturalized_S.scaled","alien_S.scaled",
                      "invasive_P.scaled","naturalized_P.scaled","alien_P.scaled")

# Fit, select, diagnose, summarize, and plot the Shannon model
model.shannon <- lmer(as.formula(paste("native_shannon", "~",
                                       paste(independent_vars, collapse = "+"), "+ (1|plot)")), data = SD)

best.model.shannon <- stepwise_backward(model.shannon)
summary(best.model.shannon)

model_diagnostics(best.model.shannon, "Shannon")

result.shannon <- extract_results(best.model.shannon,
                                  "./result/native_shannon.result.csv")

result <- tidy(best.model.shannon, effects = "fixed")
r_model <- glmm.hp(best.model.shannon)

r_hp <- r_model$hierarchical.partitioning %>%
  as.data.frame() %>%
  rownames_to_column("term")

result_final <- result %>%
  left_join(r_hp, by = "term") %>%
  filter(!is.na(p.value))

write_csv(result_final, "./result/native_shannon.result.hp.csv")

plot.shanon.dem <- create_effect_plot(
  model = best.model.shannon,
  var_name = "dem.scaled",
  data = SD,
  x_label = "Log(elevation + 1; m)(scaled)",
  y_label = "Shannon-Wiener Index",
  x_limits = c(-2, 3),
  x_breaks = seq(-2, 3, by = 1),
  y_limits = c(0, 3),
  y_breaks = seq(0, 3, by = 1)
)

plot.shanon.naturalized_P <- create_effect_plot(
  model = best.model.shannon,
  var_name = "naturalized_P.scaled",
  data = SD,
  x_label = "Log(NatA + 1)(scaled)",
  y_label = "Shannon-Wiener Index",
  x_limits = c(-1, 3.1),
  x_breaks = seq(-1, 3, by = 1),
  y_limits = c(0, 3),
  y_breaks = seq(0, 3, by = 1)
)

plots.native_shannon <- plot.shanon.dem + plot.shanon.naturalized_P +
  plot_layout(ncol = 1) +
  plot_annotation(tag_levels = 'A')

ggexport(plots.native_shannon, filename = "./plot/native_shannon.png",
         width = 1200, height = 2200, pointsize = 12, res = 300)

# Fit, select, diagnose, summarize, and plot the Richness model
model.richness <- lmer(as.formula(paste("native_richness.log", "~",
                                        paste(independent_vars, collapse = "+"), "+ (1|plot)")), data = SD)
best.model.richness <- stepwise_backward(model.richness)

model_diagnostics(best.model.richness, "Richness")
result.richness <- extract_results(best.model.richness,
                                   "./result/native_richness.result.csv")

result <- tidy(best.model.richness, effects = "fixed")
r_model <- glmm.hp(best.model.richness)

r_hp <- r_model$hierarchical.partitioning %>%
  as.data.frame() %>%
  rownames_to_column("term")

result_final <- result %>%
  left_join(r_hp, by = "term") %>%
  filter(!is.na(p.value))

write_csv(result_final, "./result/native_richness.result.hp.csv")

plot.richness.dem <- create_effect_plot(
  model = best.model.richness,
  var_name = "dem.scaled",
  data = SD,
  x_label = "Log(elevation + 1; m)(scaled)",
  y_label = "Log(richness)",
  x_limits = c(-2, 3),
  x_breaks = seq(-2, 3, by = 1),
  y_limits = c(0, 3),
  y_breaks = seq(0, 3, by = 1)
)

plot.richness.naturalized_S <- create_effect_plot(
  model = best.model.richness,
  var_name = "naturalized_S.scaled",
  data = SD,
  x_label = "Log(NatR + 1)(scaled)",
  y_label = "Log(richness)",
  x_limits = c(-1, 3),
  x_breaks = seq(-1, 3, by = 1),
  y_limits = c(0, 3),
  y_breaks = seq(0, 3, by = 1)
)

plots.native_richness <- plot.richness.dem +
  plot.richness.naturalized_S +
  plot_layout(ncol = 1) +
  plot_annotation(tag_levels = 'A')

ggexport(plots.native_richness, filename = "./plot/native_richness.png",
         width = 1200, height = 2200, pointsize = 12, res = 300)

# Fit, select, diagnose, and plot the Evenness model (HP disabled)
model.evenness <- lmer(as.formula(paste("native_Pielou", "~",
                                        paste(independent_vars, collapse = "+"), "+ (1|plot)")), data = SD)
best.model.evenness <- stepwise_backward(model.evenness)

model_diagnostics(best.model.evenness, "Evenness")
result.evenness <- extract_results(best.model.evenness,
                                   "./result/native_evenness.result.csv",
                                   calculate_hp = FALSE)

r.squaredGLMM(best.model.evenness)

remaining_vars <- all.vars(formula(best.model.evenness))
remaining_vars <- remaining_vars[!remaining_vars %in% c("native_Pielou", "plot")]

plot.evenness.naturalized_P <- create_effect_plot(
  model = best.model.evenness,
  var_name = "naturalized_P.scaled",
  data = SD,
  x_label = "Log(NatA + 1)(scaled)",
  y_label = "Evenness",
  x_limits = c(-1, 3.1),
  x_breaks = seq(-1, 3, by = 1),
  y_limits = c(0, 1),
  y_breaks = seq(0, 1, by = 0.2))

ggexport(plot.evenness.naturalized_P, filename = "./plot/native_evenness.png",
         width = 1200, height = 1100, pointsize = 12, res = 300)

# Fit, select, refine (remove a collinear term), and plot the IV model
model.IV <- lmer(as.formula(paste("IV", "~",
                                  paste(independent_vars, collapse = "+"), "+ (1|plot)")), data = SD)
best.model.IV <- stepwise_backward(model.IV)
summary(best.model.IV)

model_diagnostics(best.model.IV, "IV")
result.IV <- extract_results(best.model.IV, "./result/IV.result.csv")

best.model.IV <- update(best.model.IV, . ~ . - invasive_S.scaled)
summary(best.model.IV)

result.IV <- extract_results(best.model.IV, "./result/IV.result.csv")

result <- tidy(best.model.IV, effects = "fixed")
r_model <- glmm.hp(best.model.IV)

r_hp <- r_model$hierarchical.partitioning %>%
  as.data.frame() %>%
  rownames_to_column("term")

result_final <- result %>%
  left_join(r_hp, by = "term") %>%
  filter(!is.na(p.value))

write_csv(result_final, "./result/IV.result.hp.csv")

plot.dem <- create_effect_plot(
  model = best.model.IV,
  var_name = "dem.scaled",
  data = SD,
  x_label = "Log(elevation + 1; m)(scaled)",
  y_label = "IV (%)",
  x_limits = c(-2, 3),
  x_breaks = seq(-2, 3, by = 1),
  y_limits = c(0, 1),
  y_breaks = seq(0, 1, by = 0.2),
  y_labels = c("0", "20", "40", "60", "80", "100")
)

plot.alien_P <- create_effect_plot(
  model = best.model.IV,
  var_name = "alien_P.scaled",
  data = SD,
  x_label = "Log(Non-natA + 1)(scaled)",
  y_label = "IV (%)",
  x_limits = c(-2, 6),
  x_breaks = seq(-2, 6, by = 2),
  y_limits = c(0, 1),
  y_breaks = seq(0, 1, by = 0.2),
  y_labels = c("0", "20", "40", "60", "80", "100")
)

plot.invasive_P <- create_effect_plot(
  model = best.model.IV,
  var_name = "invasive_P.scaled",
  data = SD,
  x_label = "Log(InvA + 1)(scaled)",
  y_label = "IV (%)",
  x_limits = c(-1, 4),
  x_breaks = seq(-1, 4, by = 1),
  y_limits = c(0, 1),
  y_breaks = seq(0, 1, by = 0.2),
  y_labels = c("0", "20", "40", "60", "80", "100")
)

plot.naturalized_P <- create_effect_plot(
  model = best.model.IV,
  var_name = "naturalized_P.scaled",
  data = SD,
  x_label = "Log(NatA + 1)(scaled)",
  y_label = "IV (%)",
  x_limits = c(-1, 3.1),
  x_breaks = seq(-1, 3, by = 1),
  y_limits = c(0, 1),
  y_breaks = seq(0, 1, by = 0.2),
  y_labels = c("0", "20", "40", "60", "80", "100")
)

plots.IV <- plot.dem + plot.alien_P + plot.naturalized_P + plot.invasive_P +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = 'A')

ggexport(plots.IV, filename = "./plot/IV.png",
         width = 2400, height = 2200, pointsize = 12, res = 300)

# Combine selected panels into a multi-panel alpha-diversity figure
plots.alpha <- plot.richness.dem +
  plot.richness.naturalized_S +
  plot.evenness.naturalized_P +
  plot.shanon.dem +
  plot.shanon.naturalized_P +
  plot_layout(ncol = 2, byrow = FALSE) +
  plot_annotation(tag_levels = 'A')

ggexport(plots.alpha, filename = "./plot/plots.alpha.png",
         width = 2400, height = 3300, pointsize = 12, res = 300)
