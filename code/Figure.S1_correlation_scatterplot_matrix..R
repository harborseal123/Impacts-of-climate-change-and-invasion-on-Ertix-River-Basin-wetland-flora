# Clear console, environment, and garbage collect
cat("\014")       
rm(list=ls())     
gc()     

# Load required packages for data wrangling, I/O, and plotting
library(ggplot2)
library(ggpubr)
library(ggthemes)
library(GGally)
library(readr)
library(skimr)
library(dplyr)
library(readxl)

# Set and verify the project working directory
setwd("C:/Users/qianh/Desktop/R/cxm")
getwd()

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

# Save the transformed dataset for downstream analyses
write_csv(df, "./data/data.trans.csv")

# Define a small palette used for correlation sign/direction coding
color03 <- c("#E1612A", "#90AA3C", "#1A76C0")
scales::show_col(color03)

# Map internal variable names to concise, readable labels for the plot
var_labels9 <- c(
  "dem.scaled"           = "Elevation",
  "tmp.scaled"           = "MAT",
  "pre.scaled"           = "MAP",
  "invasive_S.scaled"    = "InvR",
  "naturalized_S.scaled" = "NatR",
  "alien_S.scaled"       = "Non-natR",
  "invasive_P.scaled"    = "InvA",
  "naturalized_P.scaled" = "NatA",
  "alien_P.scaled"       = "Non-natA"
)

# Select only the nine predictors used in the correlation matrix
var.columns9 <- names(var_labels9)
var_columnLabels9 <- unname(var_labels9[var.columns9])
df_02 <- df %>% dplyr::select(all_of(var.columns9))
str(df_02)

# Upper panel: show Pearson r, colored by sign when significant (p < 0.05)
my_cor <- function(data, mapping, color = I("black"), sizeRange = c(1, 6), ...) {
  x <- eval_data_col(data, mapping$x)
  y <- eval_data_col(data, mapping$y)

  ok <- complete.cases(x, y)
  x2 <- x[ok]
  y2 <- y[ok]

  cor_test <- cor.test(x2, y2, method = "pearson")
  rho <- unname(cor_test$estimate)
  p_value <- cor_test$p.value

  if (!is.na(p_value) && p_value < 0.05) {
    panel_color <- ifelse(rho > 0, "#E1612A", "#1A76C0")
  } else {
    panel_color <- "grey"
  }

  ggally_text(
    label = as.character(round(rho, 3)),
    color = panel_color,
    size  = 6
  ) + theme(panel.grid.major = element_blank())
}

# Lower panel: scatter with a linear fit for visual trend inspection
my_smooth <- function(data, mapping, method = "loess", ...) {
  ggplot(data = data, mapping = mapping) +
    geom_point(color = "grey", ...) +
    geom_smooth(method = "lm", color = "#1A76C0", fill = "#1A76C0", ...)
}

# Build the 9-variable pairs plot with custom panels and density diagonals
pair.plot <- GGally::ggpairs(
  df_02,
  columns = 1:ncol(df_02),
  upper = list(continuous = wrap(my_cor, size = 5)),
  lower = list(continuous = wrap(my_smooth, alpha = 0.5, size = 0.5)),
  diag  = list(continuous = wrap("densityDiag",
                                alpha = 0.5,
                                fill = "#1A76C0",
                                color = "#1A76C0",
                                size = 0.5)),
  columnLabels = var_columnLabels9
)

# Apply a consistent publication-style theme and text formatting
pair.plot01 <- pair.plot +
  theme_base() +
  theme(
    panel.background = element_rect(fill = NA),
    strip.text = element_text(family = "serif", colour = "black", size = 16),
    axis.text  = element_text(family = "serif", colour = "black", size = 16),
    axis.title = element_text(family = "serif", colour = "black", size = 16)
  )

# Export the figure as a high-resolution PNG
ggexport(
  pair.plot01,
  filename = "./plot/plot_correlation.png",
  width = 3000,
  height = 3000,
  res = 300
)

