library(tidyverse)
library(ggplot2)
library(scales)

# --------------------------------------------------------
# 1. Define behaviour order
# --------------------------------------------------------
behav_levels <- c("BurrowRest", "Foraging", "Grooming", "Diving", "SurfaceRest")

# --------------------------------------------------------
# 2. Enter confusion matrices
#    Rows = Predicted
#    Columns = Reference
# --------------------------------------------------------

# Training - Summary statistic
cm_summary_train <- matrix(c(
  27, 0,  0,  0,  1,
  0, 34, 11, 7,  5,
  0, 13, 12, 4,  0,
  0,  9,  3, 13, 1,
  2, 11,  3,  4,  7
), nrow = 5, byrow = TRUE,
dimnames = list(Prediction = behav_levels, Reference = behav_levels))

# Test - Summary statistic
cm_summary_test <- matrix(c(
  10, 0, 0, 0, 0,
  0, 18, 2, 2, 1,
  0,  4, 8, 1, 1,
  0,  0, 2, 7, 0,
  2,  2, 0, 0, 9
), nrow = 5, byrow = TRUE,
dimnames = list(Prediction = behav_levels, Reference = behav_levels))

# Training - Engineered
cm_engineered_train <- matrix(c(
  27, 0,  0,  0,  1,
  0, 41, 10, 4,  2,
  0, 13, 16, 0,  0,
  0, 11,  0, 13, 2,
  1,  9,  4, 1, 12
), nrow = 5, byrow = TRUE,
dimnames = list(Prediction = behav_levels, Reference = behav_levels))

# Test - Engineered
cm_engineered_test <- matrix(c(
  12, 0,  0, 0, 0,
  0, 18,  2, 0, 4,
  0,  2, 10, 1, 0,
  0,  3,  0, 9, 0,
  0,  1,  0, 0, 7
), nrow = 5, byrow = TRUE,
dimnames = list(Prediction = behav_levels, Reference = behav_levels))

# Training - FFT derived
cm_fft_train <- matrix(c(
  27, 0,  0,  0,  1,
  0, 42,  8, 4,  3,
  0, 11, 17, 1,  0,
  0,  7,  0, 17, 2,
  0, 10,  1, 5, 11
), nrow = 5, byrow = TRUE,
dimnames = list(Prediction = behav_levels, Reference = behav_levels))

# Test - FFT derived
cm_fft_test <- matrix(c(
  12, 0, 0,  0, 0,
  0, 23, 3,  0, 2,
  0,  1, 9,  0, 0,
  0,  0, 0, 10, 2,
  0,  0, 0,  0, 7
), nrow = 5, byrow = TRUE,
dimnames = list(Prediction = behav_levels, Reference = behav_levels))

# --------------------------------------------------------
# 3. Function to convert matrix to long dataframe
# --------------------------------------------------------
cm_to_df <- function(cm, model, dataset) {
  as.data.frame(as.table(cm)) %>%
    rename(Prediction = Prediction,
           Reference = Reference,
           Freq = Freq) %>%
    mutate(
      Model = model,
      Dataset = dataset
    )
}

# --------------------------------------------------------
# 4. Combine all six matrices
# --------------------------------------------------------
cm_all <- bind_rows(
  cm_to_df(cm_summary_train,    "Summary statistic", "Training 70%"),
  cm_to_df(cm_summary_test,     "Summary statistic", "Test 30%"),
  cm_to_df(cm_engineered_train, "Engineered",        "Training 70%"),
  cm_to_df(cm_engineered_test,  "Engineered",        "Test 30%"),
  cm_to_df(cm_fft_train,        "FFT derived",       "Training 70%"),
  cm_to_df(cm_fft_test,         "FFT derived",       "Test 30%")
)

# --------------------------------------------------------
# 5. Set factor order
# --------------------------------------------------------
cm_all <- cm_all %>%
  mutate(
    Reference  = factor(Reference,  levels = behav_levels),
    Prediction = factor(Prediction, levels = rev(behav_levels)),
    Model      = factor(Model, levels = c("Summary statistic", "Engineered", "FFT derived")),
    Dataset    = factor(Dataset, levels = c("Training 70%", "Test 30%"))
  )

# --------------------------------------------------------
# 6. Calculate row-wise proportions
#    (within each true/reference behaviour)
# --------------------------------------------------------
cm_all <- cm_all %>%
  group_by(Model, Dataset, Reference) %>%
  mutate(Proportion = Freq / sum(Freq)) %>%
  ungroup()

# Optional label: count + %
cm_all <- cm_all %>%
  mutate(
    label = paste0(Freq, "\n", percent(Proportion, accuracy = 1))
  )

# --------------------------------------------------------
# 7. Plot 6-panel confusion matrix heatmap
# --------------------------------------------------------
p_conf <- ggplot(cm_all, aes(x = Reference, y = Prediction, fill = Proportion)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 3.2, lineheight = 0.9) +
  facet_grid(Dataset ~ Model) +
  scale_fill_gradientn(
    colours = c("#fefae0", "#ffd166", "#f8961e", "#d62828"),
    limits = c(0, 1)
  )+
  labs(
    x = "Observed behaviour",
    y = "Predicted behaviour"
  ) +
  coord_equal() +
  theme_bw(base_size = 11) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
    axis.text.y = element_text(colour = "black"),
    axis.title = element_text(colour = "black"),
    panel.grid = element_blank(),
    legend.position = "right"
  )

p_conf
