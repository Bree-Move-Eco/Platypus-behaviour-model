# ==========================================================
# Load packages & data
# ==========================================================
# Install if needed:
install.packages(c("tidyverse", "randomForest", "caret"))

library(tidyverse)
library(randomForest)
library(caret)

# Read your combined behaviour summary file (per-window summary stats)
behav_df <- read.csv(
  "C:\\Users\\20219505\\OneDrive - Western Sydney University\\PhD1\\PhD\\PhD\\Tracking\\Accelerometer\\Paper draft\\Final draft work\\Code and Data for submission\\Summary stats each window.csv"
)

# ==========================================================
# Set factor levels and select features
# ==========================================================
# Make Behaviour a factor (set levels explicitly if you like)
behav_df$Behaviour <- factor(
  behav_df$Behaviour,
  levels = c("BurrowRest", "Foraging", "Grooming",
             "Diving", "SurfaceRest")
)

# Make Individual a factor
behav_df$Individual <- factor(behav_df$Individual)

# Choose which columns to use as predictors (raw features)
feature_cols <- c(
  "Mean_ODBA",
  "Mean_X", "SD_X",
  "Mean_Y", "SD_Y",
  "Mean_Z", "SD_Z"
)

# Keep only rows with no missing values in these fields
behav_df_model <- behav_df %>%
  drop_na(Behaviour, all_of(feature_cols))

# ==========================================================
# MODEL 1: RF with Summary features only (70/30 split)
# ==========================================================
set.seed(123)  # for reproducibility

train_idx <- createDataPartition(
  behav_df_model$Behaviour,
  p = 0.7,       # 70% training
  list = FALSE
)

train_df <- behav_df_model[train_idx, ]
test_df  <- behav_df_model[-train_idx, ]

# RF formula with summary features
rf_formula_raw <- as.formula(
  paste("Behaviour ~", paste(feature_cols, collapse = " + "))
)

set.seed(123)
rf_fit_raw <- randomForest(
  formula    = rf_formula_raw,
  data       = train_df,
  ntree      = 3000,
  mtry       = 4,
  importance = TRUE
)

# Summary & variable importance
print(rf_fit_raw)
importance(rf_fit_raw)
varImpPlot(rf_fit_raw)

# Extract variable importance
imp <- importance(rf_fit_raw)
imp_df <- data.frame(
  Feature = rownames(imp),
  MeanDecreaseAccuracy = imp[, "MeanDecreaseAccuracy"]
)

# Order features
imp_df <- imp_df %>%
  arrange(MeanDecreaseAccuracy) %>%
  mutate(Feature = factor(Feature, levels = Feature))

# Customisable plot
ggplot(imp_df, aes(x = MeanDecreaseAccuracy, y = Feature)) +
  geom_col(fill = "steelblue") +
  labs(
    x = "Predictor importance (Mean decrease accuracy%)",
    y = "Accelerometry predictors"
    
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14)
  )


# ---- 70/30 validation performance (Summary stats model) ----
test_pred_raw <- predict(rf_fit_raw, newdata = test_df[, feature_cols])

cm_raw <- confusionMatrix(
  data      = test_pred_raw,
  reference = test_df$Behaviour
)

cm_raw
overall_acc_raw   <- cm_raw$overall["Accuracy"]
overall_kappa_raw <- cm_raw$overall["Kappa"]
per_class_raw     <- cm_raw$byClass[, c("Sensitivity", "Specificity")]

overall_acc_raw
overall_kappa_raw
per_class_raw

# ==========================================================
# LOSO (Leave-One-Individual-Out) RF with RAW FEATURES
# ==========================================================
individuals <- levels(behav_df_model$Individual)

loso_results_raw <- data.frame(
  Individual = character(),
  Accuracy   = numeric(),
  Kappa      = numeric(),
  stringsAsFactors = FALSE
)

# Optional: store confusion matrices per individual (list)
loso_cm_raw <- list()

set.seed(123)  # keep RF settings reproducible

for (ind in individuals) {
  cat("\n----- LOSO (RAW) - Leaving out:", ind, "-----\n")
  
  # Training = all OTHER individuals
  train_i <- behav_df_model %>%
    filter(Individual != ind)
  
  # Test = this individual
  test_i <- behav_df_model %>%
    filter(Individual == ind)
  
  # Safety: skip if the individual has too few rows
  if (nrow(test_i) < 5) {
    cat("Skipping", ind, "- too few rows.\n")
    next
  }
  
  # Refit RF on training subset
  rf_i <- randomForest(
    formula    = rf_formula_raw,
    data       = train_i,
    ntree      = 3000,
    mtry       = 4,
    importance = FALSE
  )
  
  # Predict on held-out individual
  test_pred_i <- predict(rf_i, newdata = test_i[, feature_cols])
  
  cm_i <- confusionMatrix(
    data      = test_pred_i,
    reference = test_i$Behaviour
  )
  
  # Store confusion matrix
  loso_cm_raw[[ind]] <- cm_i
  
  # Store overall metrics
  loso_results_raw <- rbind(
    loso_results_raw,
    data.frame(
      Individual = ind,
      Accuracy   = cm_i$overall["Accuracy"],
      Kappa      = cm_i$overall["Kappa"],
      row.names  = NULL
    )
  )
}

loso_results_raw

# Mean LOSO accuracy & kappa (RAW features)
mean_acc_loso_raw   <- mean(loso_results_raw$Accuracy, na.rm = TRUE)
mean_kappa_loso_raw <- mean(loso_results_raw$Kappa,   na.rm = TRUE)

mean_acc_loso_raw
mean_kappa_loso_raw

# ==========================================================
# Model 2: FEATURE-ENGINEERED MODEL (summary-domain)
# ==========================================================

# -----------------------------------------------
# Create engineered features 
# -----------------------------------------------
behav_df_model_B <- behav_df_model %>%
  mutate(
    # 3D magnitude of mean dynamic acceleration vector
    Mean_vecMag = sqrt(Mean_X^2 + Mean_Y^2 + Mean_Z^2),
    # 3D magnitude of SD vector
    SD_vecMag   = sqrt(SD_X^2 + SD_Y^2 + SD_Z^2),
    
    # ODBA relative to overall dynamic magnitude
    ODBA_rel = Mean_ODBA / (Mean_vecMag + 1e-6),
    
    # Simple orientation proxies (in degrees)
    Pitch_mean = atan2(Mean_Z, sqrt(Mean_X^2 + Mean_Y^2)) * 180 / pi,
    Roll_mean  = atan2(Mean_Y, sqrt(Mean_X^2 + Mean_Z^2)) * 180 / pi,
    
    # Coefficient of variation per axis (variability relative to mean)
    CV_X = SD_X / (abs(Mean_X) + 1e-6),
    CV_Y = SD_Y / (abs(Mean_Y) + 1e-6),
    CV_Z = SD_Z / (abs(Mean_Z) + 1e-6),
    
    # Vertical vs horizontal motion ratio (SD-based)
    VertHoriz_SD = SD_Z / (SD_X + SD_Y + 1e-6),
    
    # Vertical vs horizontal mean posture (mean-based)
    VertHoriz_mean = abs(Mean_Z) / (abs(Mean_X) + abs(Mean_Y) + 1e-6)
  )

# New feature set = original + engineered
feature_cols_B <- c(
  "SD_Z", "SD_X", "SD_Y", 
  "Mean_X", 
  "Mean_Z", #"Mean_Y", 
  "Mean_ODBA",
  "Mean_vecMag",
  "SD_vecMag",
  "ODBA_rel",
  #"Pitch_mean",
  #"Roll_mean",
  # new ratio features
  #"CV_Y",
  "CV_X",
  #"CV_Z"
  "VertHoriz_SD"
  #"VertHoriz_mean"
)

# Drop any rows with NA in these engineered features
behav_df_model_B <- behav_df_model_B %>%
  drop_na(Behaviour, all_of(feature_cols_B))

# -----------------------------------------------
# 70/30 RF with engineered features
# -----------------------------------------------
set.seed(123)
train_idx_B <- createDataPartition(
  behav_df_model_B$Behaviour,
  p = 0.7,
  list = FALSE
)

train_df_B <- behav_df_model_B[train_idx_B, ]
test_df_B  <- behav_df_model_B[-train_idx_B, ]

rf_formula_B <- as.formula(
  paste("Behaviour ~", paste(feature_cols_B, collapse = " + "))
)

set.seed(123)
rf_fit_B <- randomForest(
  formula    = rf_formula_B,
  data       = train_df_B,
  ntree      = 2500,
  mtry       = 3,      
  importance = TRUE
)

print(rf_fit_B)
importance(rf_fit_B)
varImpPlot(rf_fit_B)

# 70/30 validation for engineered model
test_pred_B <- predict(rf_fit_B, newdata = test_df_B[, feature_cols_B])

cm_B <- confusionMatrix(
  data      = test_pred_B,
  reference = test_df_B$Behaviour
)

cm_B
overall_acc_B   <- cm_B$overall["Accuracy"]
overall_kappa_B <- cm_B$overall["Kappa"]
per_class_B     <- cm_B$byClass[, c("Sensitivity", "Specificity")]

overall_acc_B
overall_kappa_B
per_class_B

# -----------------------------------------------
# LOSO RF with engineered features
# -----------------------------------------------
individuals_B <- levels(behav_df_model_B$Individual)

loso_results_B <- data.frame(
  Individual = character(),
  Accuracy   = numeric(),
  Kappa      = numeric(),
  stringsAsFactors = FALSE
)

loso_cm_B <- list()

set.seed(123)

for (ind in individuals_B) {
  cat("\n----- LOSO (Engineered) - Leaving out:", ind, "-----\n")
  
  train_i <- behav_df_model_B %>%
    filter(Individual != ind)
  
  test_i <- behav_df_model_B %>%
    filter(Individual == ind)
  
  if (nrow(test_i) < 5) {
    cat("Skipping", ind, "- too few rows.\n")
    next
  }
  
  rf_i_B <- randomForest(
    formula    = rf_formula_B,
    data       = train_i,
    ntree      = 2500,
    mtry       = 3,
    importance = FALSE
  )
  
  test_pred_i_B <- predict(rf_i_B, newdata = test_i[, feature_cols_B])
  
  cm_i_B <- confusionMatrix(
    data      = test_pred_i_B,
    reference = test_i$Behaviour
  )
  
  loso_cm_B[[ind]] <- cm_i_B
  
  loso_results_B <- rbind(
    loso_results_B,
    data.frame(
      Individual = ind,
      Accuracy   = cm_i_B$overall["Accuracy"],
      Kappa      = cm_i_B$overall["Kappa"],
      row.names  = NULL
    )
  )
}

loso_results_B

# Mean LOSO accuracy & kappa (engineered features)
mean_acc_loso_B   <- mean(loso_results_B$Accuracy, na.rm = TRUE)
mean_kappa_loso_B <- mean(loso_results_B$Kappa,   na.rm = TRUE)

mean_acc_loso_B
mean_kappa_loso_B


# ==========================================================
# Model 3: FFT-BASED FEATURES (time–frequency) + ENGINEERED FEATURES + summary 
# ==========================================================
# This section assumes you have a *windowed raw accelerometer dataset*
# with one row per sample and columns like:
#   Individual, Behaviour, WindowID, X, Y, Z
# at ~50 Hz, set second windows etc.

#What this code does 
# 1. Read that raw-window file
# 2. Compute FFT features per window
# 3. Join FFT features onto behav_df_model_B (summary + engineering)
# 4. Fit RF with engineered + FFT features
# ----------------------------------------------------------

# ---------- Step 1. Read windowed raw data (EDIT THIS PATH & COLUMNS) ----------

# Example: a file where each row is one accelerometer sample,
# with a column that identifies the window (e.g., "WindowID" or "Example").
# Replace the path and column names to match your actual data.
raw_win <- read.csv(
  "C:\\Users\\20219505\\OneDrive - Western Sydney University\\PhD1\\PhD\\PhD\\Tracking\\Accelerometer\\Paper draft\\Final draft work\\Code and Data for submission\\combined_behaviour_ALLindividuals_accelerometer_output.csv"
)

# Ensure the key columns exist and match:
#   Individual, Behaviour, WindowID, and axes: x_axis, y_axis, z_axis

raw_win$Individual <- factor(raw_win$Individual)
raw_win$Behaviour  <- factor(raw_win$Behaviour,
                             levels = levels(behav_df_model_B$Behaviour))

# ---------- step 2. Helper function to compute FFT features for one axis ----------

compute_fft_feats <- function(x, fs = 50, prefix = "X") {
  x <- x - mean(x, na.rm = TRUE)
  x[is.na(x)] <- 0
  N <- length(x)
  
  # handle short or zero-variance windows
  if (N < 4 || all(x == 0)) {
    out <- tibble(
      !!paste0("domF_", prefix)      := NA_real_,
      !!paste0("specCent_", prefix)  := NA_real_,
      !!paste0("specEnt_", prefix)   := NA_real_
    )
    return(out)
  }
  
  X <- fft(x)
  kmax <- floor(N / 2)
  if (kmax < 2) {
    out <- tibble(
      !!paste0("domF_", prefix)      := NA_real_,
      !!paste0("specCent_", prefix)  := NA_real_,
      !!paste0("specEnt_", prefix)   := NA_real_
    )
    return(out)
  }
  
  # positive frequencies, skip DC
  amp <- Mod(X[2:(kmax + 1)])^2
  freqs <- (1:kmax) * fs / N
  
  if (sum(amp) <= 0) {
    out <- tibble(
      !!paste0("domF_", prefix)      := 0,
      !!paste0("specCent_", prefix)  := 0,
      !!paste0("specEnt_", prefix)   := 0
    )
    return(out)
  }
  
  dom_idx <- which.max(amp)
  domF <- freqs[dom_idx]
  
  p <- amp / sum(amp)
  specCent <- sum(freqs * p)
  specEnt  <- -sum(p * log(p + 1e-12)) / log(length(p))   # normalised [0,1]
  
  tibble(
    !!paste0("domF_", prefix)      := domF,
    !!paste0("specCent_", prefix)  := specCent,
    !!paste0("specEnt_", prefix)   := specEnt
  )
}

# ---------- step 3. Compute FFT features per window ----------

fft_feats <- raw_win %>%
  group_by(Individual, Behaviour, WindowID) %>%
  summarise(
    #N = n(50),  # optional, number of samples in window
    # FFT on each axis
    compute_fft_feats(x_axis, fs = 50, prefix = "X"),
    compute_fft_feats(y_axis, fs = 50, prefix = "Y"),
    compute_fft_feats(z_axis, fs = 50, prefix = "Z"),
    .groups = "drop"
  )

# ---------- step 4. Join FFT features onto engineered summary data ----------

# IMPORTANT: behav_df_model_B must also have WindowID for the join.
# If your summary file uses a different name (e.g., Example), do:
# behav_df_model_B <- behav_df_model_B %>% rename(WindowID = Example)



behav_df_model_fft <- behav_df_model_B %>%
  inner_join(
    fft_feats,
    by = c("Individual", "Behaviour", "WindowID")
  )

# ---------- step 5. Define feature set: engineered + FFT + summary (raw)----------

fft_cols <- c(
  "domF_X", "specCent_X", "specEnt_X",
  "domF_Y", "specCent_Y", "specEnt_Y",
  "domF_Z", "specCent_Z", "specEnt_Z"
)

feature_cols_fft <- c("domF_X", 
                      "specCent_X", 
                      "specEnt_X",
                      "domF_Y", #"specCent_Y", 
                      "specEnt_Y",
                      "domF_Z", 
                      #"specCent_Z", 
                      #"specEnt_Z",    
                      "SD_Z", "SD_X", "SD_Y", #"SD_ODBA",
                      "Mean_X", "Mean_Z", "Mean_Y", 
                      "Mean_ODBA",
                      "Mean_vecMag",
                      #"SD_vecMag",
                      #"ODBA_rel",
                      #"Pitch_mean",
                      #"Roll_mean",
                      "CV_Y",
                      #"CV_X",
                      #"CV_Z",
                      "VertHoriz_SD",
                      "VertHoriz_mean" 
)

#those commented out were deemed biomechanically redundant or high levels of multicollinearity

# Drop any remaining NAs
behav_df_model_fft <- behav_df_model_fft %>%
  drop_na(Behaviour, all_of(feature_cols_fft))

# ---------- step 6. 70/30 RF with engineered + FFT features + summary ----------

set.seed(123)
train_idx_fft <- createDataPartition(
  behav_df_model_fft$Behaviour,
  p = 0.7,
  list = FALSE
)

train_df_fft <- behav_df_model_fft[train_idx_fft, ]
test_df_fft  <- behav_df_model_fft[-train_idx_fft, ]

rf_formula_fft <- as.formula(
  paste("Behaviour ~", paste(feature_cols_fft, collapse = " + "))
)

set.seed(123)
rf_fit_fft <- randomForest(
  formula    = rf_formula_fft,
  data       = train_df_fft,
  ntree      = 3000,
  mtry       = 4,        # slightly larger: more features
  importance = TRUE
)

print(rf_fit_fft)
importance(rf_fit_fft)
varImpPlot(rf_fit_fft)

# Extract variable importance
imp <- importance(rf_fit_fft)
imp_df <- data.frame(
  Feature = rownames(imp),
  MeanDecreaseAccuracy = imp[, "MeanDecreaseAccuracy"]
)

# Order features
imp_df <- imp_df %>%
  arrange(MeanDecreaseAccuracy) %>%
  mutate(Feature = factor(Feature, levels = Feature))

# Customisable plot
ggplot(imp_df, aes(x = MeanDecreaseAccuracy, y = Feature)) +
  geom_col(fill = "steelblue") +
  labs(
    x = "Predictor importance (Mean decrease accuracy%)",
    y = "Accelerometry predictors"
    
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14)
  )


# 70/30 validation for engineered + FFT model
test_pred_fft <- predict(rf_fit_fft, newdata = test_df_fft[, feature_cols_fft])

cm_fft <- confusionMatrix(
  data      = test_pred_fft,
  reference = test_df_fft$Behaviour
)

cm_fft
overall_acc_fft   <- cm_fft$overall["Accuracy"]
overall_kappa_fft <- cm_fft$overall["Kappa"]
per_class_fft     <- cm_fft$byClass[, c("Sensitivity", "Specificity")]

overall_acc_fft
overall_kappa_fft
per_class_fft




# step 6 - LOSO for FFT model + engineered + summary 

individuals_fft <- levels(behav_df_model_fft$Individual)

loso_results_fft <- data.frame(
  Individual = character(),
  Accuracy   = numeric(),
  Kappa      = numeric(),
  stringsAsFactors = FALSE
)

loso_cm_fft <- list()

set.seed(123)

for (ind in individuals_fft) {
  cat("\n----- LOSO (FFT) - Leaving out:", ind, "-----\n")
  
  train_i <- behav_df_model_fft %>%
    filter(Individual != ind)
  
  test_i <- behav_df_model_fft %>%
    filter(Individual == ind)
  
  if (nrow(test_i) < 5) {
    cat("Skipping", ind, "- too few rows.\n")
    next
  }
  
  rf_i_fft <- randomForest(
    formula    = rf_formula_fft,
    data       = train_i,
    ntree      = 3000,
    mtry       = 4,
    importance = FALSE
  )
  
  test_pred_i_fft <- predict(rf_i_fft, newdata = test_i[, feature_cols_fft])
  
  cm_i_fft <- confusionMatrix(
    data      = test_pred_i_fft,
    reference = test_i$Behaviour
  )
  
  loso_cm_fft[[ind]] <- cm_i_fft
  
  loso_results_fft <- rbind(
    loso_results_fft,
    data.frame(
      Individual = ind,
      Accuracy   = cm_i_fft$overall["Accuracy"],
      Kappa      = cm_i_fft$overall["Kappa"],
      row.names  = NULL
    )
  )
}

loso_results_fft

mean_acc_loso_fft   <- mean(loso_results_fft$Accuracy, na.rm = TRUE)
mean_kappa_loso_fft <- mean(loso_results_fft$Kappa,   na.rm = TRUE)

mean_acc_loso_fft
mean_kappa_loso_fft

# ==========================================================
# APPLY ORIGINAL NON-STAGED FFT RF MODEL TO NEW DATASET
# Predict behaviour, time budget, and energy budget
# ==========================================================

library(tidyverse)
library(randomForest)
library(zoo)

# ----------------------------------------------------------
# 1. Read new raw accelerometer data
# ----------------------------------------------------------

new_raw <- read.csv(
  "C:\\Users\\20219505\\OneDrive - Western Sydney University\\PhD1\\PhD\\PhD\\Tracking\\Accelerometer\\Healesville\\Accelerometer Data\\Alooka\\Acceler\\Working files\\Alooka_2024-09-25T13.19.57.347_DECBDBA9CFB5_Accelerometer.csv"
)

new_raw <- new_raw %>%
  rename(
    Timestamp = timestamp...1000.,
    Time_elapsed = elapsed..s.,
    x_axis = x.axis..g.,
    y_axis = y.axis..g.,
    z_axis = z.axis..g.
  )

new_raw$Individual <- "Wild_01"

# ----------------------------------------------------------
# 2. Calculate dynamic acceleration and ODBA
# Must match your training preprocessing
# ----------------------------------------------------------

new_raw <- new_raw %>%
  group_by(Individual) %>%
  mutate(
    x_static = zoo::rollmean(x_axis, 50, fill = NA, align = "center"),
    y_static = zoo::rollmean(y_axis, 50, fill = NA, align = "center"),
    z_static = zoo::rollmean(z_axis, 50, fill = NA, align = "center"),
    
    x_Dynamic = x_axis - x_static,
    y_Dynamic = y_axis - y_static,
    z_Dynamic = z_axis - z_static,
    
    ODBA = abs(x_Dynamic) + abs(y_Dynamic) + abs(z_Dynamic)
  ) %>%
  ungroup()

# ----------------------------------------------------------
# 3. Create windows
# Use same window length as original model
# ----------------------------------------------------------

window_s <- 3
fs <- 50

new_raw <- new_raw %>%
  mutate(
    WindowID = floor(Time_elapsed / window_s) + 1
  )

# ----------------------------------------------------------
# 4. Summary features per window
# ----------------------------------------------------------

new_summary <- new_raw %>%
  group_by(Individual, WindowID) %>%
  summarise(
    Mean_X = mean(x_Dynamic, na.rm = TRUE),
    Mean_Y = mean(y_Dynamic, na.rm = TRUE),
    Mean_Z = mean(x_Dynamic, na.rm = TRUE),
    
    SD_X = sd(x_Dynamic, na.rm = TRUE),
    SD_Y = sd(y_Dynamic, na.rm = TRUE),
    SD_Z = sd(z_Dynamic, na.rm = TRUE),
    
    Mean_ODBA = mean(ODBA, na.rm = TRUE),
    
    StartTime = min(Time_elapsed, na.rm = TRUE),
    EndTime = max(Time_elapsed, na.rm = TRUE),
    n_samples = n(),
    
    .groups = "drop"
  )

# ----------------------------------------------------------
# 5. Add engineered features
# ----------------------------------------------------------

new_summary <- new_summary %>%
  mutate(
    Mean_vecMag = sqrt(Mean_X^2 + Mean_Y^2 + Mean_Z^2),
    SD_vecMag = sqrt(SD_X^2 + SD_Y^2 + SD_Z^2),
    
    ODBA_rel = Mean_ODBA / (Mean_vecMag + 1e-6),
    
    Pitch_mean = atan2(Mean_Z, sqrt(Mean_X^2 + Mean_Y^2)) * 180 / pi,
    Roll_mean = atan2(Mean_Y, sqrt(Mean_X^2 + Mean_Z^2)) * 180 / pi,
    
    CV_X = SD_X / (abs(Mean_X) + 1e-6),
    CV_Y = SD_Y / (abs(Mean_Y) + 1e-6),
    CV_Z = SD_Z / (abs(Mean_Z) + 1e-6),
    
    VertHoriz_SD = SD_Z / (SD_X + SD_Y + 1e-6),
    VertHoriz_mean = abs(Mean_Z) / (abs(Mean_X) + abs(Mean_Y) + 1e-6)
  )

# ----------------------------------------------------------
# 6. FFT helper function
# Skip this if already defined above
# ----------------------------------------------------------

compute_fft_feats <- function(x, fs = 50, prefix = "X") {
  x <- x - mean(x, na.rm = TRUE)
  x[is.na(x)] <- 0
  N <- length(x)
  
  if (N < 4 || all(x == 0)) {
    return(tibble(
      !!paste0("domF_", prefix) := NA_real_,
      !!paste0("specCent_", prefix) := NA_real_,
      !!paste0("specEnt_", prefix) := NA_real_
    ))
  }
  
  X <- fft(x)
  kmax <- floor(N / 2)
  
  if (kmax < 2) {
    return(tibble(
      !!paste0("domF_", prefix) := NA_real_,
      !!paste0("specCent_", prefix) := NA_real_,
      !!paste0("specEnt_", prefix) := NA_real_
    ))
  }
  
  amp <- Mod(X[2:(kmax + 1)])^2
  freqs <- (1:kmax) * fs / N
  
  if (sum(amp) <= 0) {
    return(tibble(
      !!paste0("domF_", prefix) := 0,
      !!paste0("specCent_", prefix) := 0,
      !!paste0("specEnt_", prefix) := 0
    ))
  }
  
  p <- amp / sum(amp)
  
  tibble(
    !!paste0("domF_", prefix) := freqs[which.max(amp)],
    !!paste0("specCent_", prefix) := sum(freqs * p),
    !!paste0("specEnt_", prefix) := -sum(p * log(p + 1e-12)) / log(length(p))
  )
}

# ----------------------------------------------------------
# 7. Calculate FFT features per window
# ----------------------------------------------------------

new_fft <- new_raw %>%
  group_by(Individual, WindowID) %>%
  summarise(
    compute_fft_feats(x_axis, fs = fs, prefix = "X"),
    compute_fft_feats(y_axis, fs = fs, prefix = "Y"),
    compute_fft_feats(z_axis, fs = fs, prefix = "Z"),
    .groups = "drop"
  )

# ----------------------------------------------------------
# 8. Join features
# ----------------------------------------------------------

new_features_fft <- new_summary %>%
  left_join(new_fft, by = c("Individual", "WindowID")) %>%
  drop_na(all_of(feature_cols_fft))

missing_cols <- setdiff(feature_cols_fft, names(new_features_fft))

if (length(missing_cols) > 0) {
  stop(
    paste(
      "Missing predictors:",
      paste(missing_cols, collapse = ", ")
    )
  )
}

# ----------------------------------------------------------
# 9. Predict behaviour using original non-staged RF model
# ----------------------------------------------------------

new_features_fft$PredictedBehaviour <- predict(
  rf_fit_fft,
  newdata = new_features_fft[, feature_cols_fft]
)

pred_probs <- predict(
  rf_fit_fft,
  newdata = new_features_fft[, feature_cols_fft],
  type = "prob"
)

new_features_fft <- bind_cols(
  new_features_fft,
  pred_probs
)

table(new_features_fft$PredictedBehaviour)

# ----------------------------------------------------------
# 10. Time budget
# ----------------------------------------------------------

time_budget <- new_features_fft %>%
  group_by(Individual, PredictedBehaviour) %>%
  summarise(
    n_windows = n(),
    Time_seconds = n_windows * window_s,
    Time_minutes = Time_seconds / 60,
    Time_hours = Time_seconds / 3600,
    .groups = "drop"
  ) %>%
  group_by(Individual) %>%
  mutate(
    Percent_time = 100 * Time_seconds / sum(Time_seconds)
  ) %>%
  ungroup()

time_budget

# ----------------------------------------------------------
# 11. Relative energy budget using ODBA
# ----------------------------------------------------------

energy_summary <- new_features_fft %>%
  group_by(Individual, PredictedBehaviour) %>%
  summarise(
    Time_seconds = n() * window_s,
    Time_minutes = Time_seconds / 60,
    Time_hours = Time_seconds / 3600,
    
    Mean_ODBA = mean(Mean_ODBA, na.rm = TRUE),
    Total_ODBA = sum(Mean_ODBA * window_s, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  group_by(Individual) %>%
  mutate(
    Percent_total_ODBA = 100 * Total_ODBA / sum(Total_ODBA)
  ) %>%
  ungroup()

energy_summary

# ----------------------------------------------------------
# 12. Export results
# ----------------------------------------------------------

write.csv(
  new_features_fft,
  "original_fft_predictions_new_dataset.csv",
  row.names = FALSE
)

write.csv(
  time_budget,
  "original_fft_time_budget_new_dataset.csv",
  row.names = FALSE
)

write.csv(
  energy_summary,
  "original_fft_energy_budget_new_dataset.csv",
  row.names = FALSE
)
