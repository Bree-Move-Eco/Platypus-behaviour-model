library(tidyverse)
library(vegan)
library(ggplot2)
library(dplyr)

# ==========================================================
#  SET UP DATA AND FEATURE SETS (summary + engineered + FFT)
# ==========================================================

# Use the data frame that already has:
#  - summary features (Mean_* / SD_*)
#  - engineered features (Mean_vecMag, ODBA_rel, CV_*, etc.)
#  - FFT features joined by WindowID (domF_X, specEnt_Y, etc.)
df <- behav_df_model_fft

# ---- 0.1 Define feature sets ----

# Original summary-domain features
num_cols_summary <- c(
  "Mean_ODBA",
  "Mean_X","SD_X",
  "Mean_Y","SD_Y",
  "Mean_Z","SD_Z"
)

# Engineered features (as created earlier in your pipeline)
num_cols_eng <- c(
  "Mean_vecMag",
  #"SD_vecMag",
  #"ODBA_rel",
  #"Pitch_mean",
  #"Roll_mean",
  #"CV_X",
  "CV_Y",#"CV_Z",
  "VertHoriz_SD",
  "VertHoriz_mean"
)

# FFT-based features
num_cols_fft <- c(
  "domF_X","specCent_X","specEnt_X",
  "domF_Y",#"specCent_Y",
  "specEnt_Y",
  "domF_Z"#"specCent_Z","specEnt_Z"
)

# Combined full feature set
num_cols_all <- c(num_cols_summary,
                  num_cols_eng,
                  num_cols_fft)

# Keep a numeric-only matrix for ordination etc.
df_num <- df[, num_cols_all]


# ==========================================================
# 1. WHICH BEHAVIOURS SHOW ABNORMAL DISPERSION?
# ==========================================================

# 1A. Coefficient of variation & dispersion metrics per Behaviour
behav_dispersion <- df %>%
  group_by(Behaviour) %>%
  summarise(
    across(
      all_of(num_cols_all),
      list(
        mean = ~ mean(., na.rm = TRUE),
        sd   = ~ sd(.,   na.rm = TRUE),
        cv   = ~ sd(.,   na.rm = TRUE) / mean(., na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

behav_dispersion

write.csv(
  behav_dispersion,
  "insert save location",
  row.names = FALSE
)

# 1B. Multivariate dispersion test (betadisper) using ALL features
dist_mat <- dist(scale(df_num))  # standardise across all features
bd_behav <- betadisper(dist_mat, df$Behaviour)

anova(bd_behav)      # tests differences in dispersion among behaviours
plot(bd_behav, label = FALSE)       # PCoA-like plot of group dispersions

## =========================================================
## OPTION 3: betadisper figure (PCoA + ellipses) + distances
## =========================================================

# Packages
pkgs <- c("tidyverse", "vegan", "ggplot2")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)

library(tidyverse)
library(vegan)
library(ggplot2)

# Optional for combining panels nicely (try patchwork, otherwise cowplot)
if (!"patchwork" %in% rownames(installed.packages())) {
  install.packages("patchwork")
}
library(patchwork)

## ---------------------------------------------------------
## 0) INPUTS: choose which features define "dispersion space"
## ---------------------------------------------------------
# Use your full feature set from earlier:
# df <- behav_df_model_fft

# Choose features to use for dispersion:
# - If you want ALL (summary + engineered + FFT), use num_cols_all
# - If you want ONLY FFT biomechanical space, use num_cols_fft
# Here I default to ALL:
feature_set <- num_cols_all

# Ensure Behaviour is a factor with consistent order (edit if you want)
df <- df %>%
  filter(!is.na(Behaviour)) %>%
  mutate(Behaviour = factor(Behaviour))

# Drop rows with NA in selected features
df_use <- df %>%
  drop_na(Behaviour, all_of(feature_set))

# Numeric matrix
X <- df_use %>% select(all_of(feature_set))

## ---------------------------------------------------------
## 1) betadisper on scaled Euclidean distances
## ---------------------------------------------------------
dist_mat <- dist(scale(X))               # standardise across features
bd_behav <- betadisper(dist_mat, df_use$Behaviour)

anova_bd <- anova(bd_behav)
anova_text <- sprintf(
  "betadisper ANOVA: F(%d,%d)=%.2f, p=%.3g",
  anova_bd$Df[1], anova_bd$Df[2],
  anova_bd$`F value`[1], anova_bd$`Pr(>F)`[1]
)

# Pairwise dispersion differences (save as Supplementary table)
tuk <- TukeyHSD(bd_behav)
tuk_df <- as.data.frame(tuk$group)
tuk_df$comparison <- rownames(tuk_df)

write.csv(
  tuk_df,
  file = "betadisper_TukeyHSD_byBehaviour.csv",
  row.names = FALSE
)

## ---------------------------------------------------------
## 2) Build plotting data: PCoA site scores + distances
## ---------------------------------------------------------
# PCoA coordinates (these are principal coordinates of the distance matrix)
pcoa_scores <- as.data.frame(bd_behav$vectors[, 1:2])
colnames(pcoa_scores) <- c("PCoA1", "PCoA2")

plot_df <- bind_cols(
  df_use %>% select(Behaviour),
  pcoa_scores
) %>%
  mutate(
    DistToCentroid = bd_behav$distances
  )

# % variance explained for axes (from eigenvalues)
eig <- bd_behav$eig
pct <- eig / sum(eig, na.rm = TRUE) * 100
x_lab <- sprintf("PCoA1 (%.1f%%)", pct[1])
y_lab <- sprintf("PCoA2 (%.1f%%)", pct[2])

## ---------------------------------------------------------
## 3) Colours: match your FFT biomechanical plot style
## ---------------------------------------------------------
behav_cols <- c(
  "Foraging"     = "#F8766D",  # salmon-ish
  "Grooming"     = "#7CAE00",  # green
  "Diving"       = "#00BFC4",  # teal
  "SurfaceRest"  = "#C77CFF",  # purple
  "BurrowRest"   = "#4D4D4D"   # grey (optional)
)

# Keep only behaviours present
behav_cols <- behav_cols[names(behav_cols) %in% levels(plot_df$Behaviour)]

## ---------------------------------------------------------
## 4) PANEL A: PCoA "dispersion space" with 95% ellipses
## ---------------------------------------------------------
pA <- ggplot(plot_df, aes(PCoA1, PCoA2, colour = Behaviour, shape = Behaviour)) +
  geom_point(size = 2.6, alpha = 0.85) +
  stat_ellipse(level = 0.95, linetype = 2, linewidth = 0.8, show.legend = FALSE) +
  scale_colour_manual(values = behav_cols) +
  labs(x = x_lab, y = y_lab) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    axis.text.x = element_text(colour = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  )

## ---------------------------------------------------------
## 5) PANEL B: Distance-to-centroid boxplot (+ jitter)
## ---------------------------------------------------------
pB <- ggplot(plot_df, aes(x = Behaviour, y = DistToCentroid, fill = Behaviour)) +
  geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.15, alpha = 0.35, size = 1.6) +
  scale_fill_manual(values = behav_cols, guide = "none") +
  labs(x = NULL, y = "Distance to group centroid") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(colour = "black", angle = 35, hjust = 1),
    axis.text.y = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
  )

## ---------------------------------------------------------
## 6) Combine panels into one figure
## ---------------------------------------------------------
fig_bd <- pA + pB + plot_layout(widths = c(1.25, 1))
fig_bd <- pA + pB +
  plot_layout(widths = c(1.25, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 14, face = "bold"),
    plot.tag.position = c(0.01, 0.98)
  )
# Print to screen
fig_bd

# Save (high-res)
ggsave("Fig_betadisper_PCoA_and_Distances.png", fig_bd, width = 12, height = 5.5, dpi = 600)
ggsave("Fig_betadisper_PCoA_and_Distances.pdf", fig_bd, width = 12, height = 5.5)


annotate(
  "text",
  x = Inf, y = Inf,
  hjust = 1.05, vjust = 1.2,
  label = anova_text,
  size = 3.4
) +

  annotate(
    "text",
    x = Inf, y = Inf,
    hjust = 1.05, vjust = 1.2,
    label = anova_text,
    size = 3.4
  ) +  
# ==========================================================
# 2. DO OUTLIERS EXPLAIN RF MISCLASSIFICATION? (FFT MODEL)
# ==========================================================

# 2A. Compute outlier score (max |z-score| across ALL features)

df_z <- df %>%
  mutate(
    across(
      all_of(num_cols_all),
      ~ ( . - mean(., na.rm = TRUE)) / sd(., na.rm = TRUE),
      .names = "{.col}_z"
    )
  ) %>%
  rowwise() %>%
  mutate(
    outlier_score = max(abs(c_across(ends_with("_z"))), na.rm = TRUE)
  ) %>%
  ungroup()

# 2B. Join FFT RF predictions with outlier scores
# Assumes:
#   - test_df_fft has a "WindowID" column
#   - df_z also has "WindowID"
#   - test_pred_fft are your FFT RF predictions

diagnose <- test_df_fft %>%
  mutate(pred = test_pred_fft) %>%
  left_join(
    df_z %>% select(WindowID, outlier_score),
    by = "WindowID"
  )

# Misclassified vs all windows
misclassified <- diagnose %>% filter(pred != Behaviour)

summary(misclassified$outlier_score)
summary(diagnose$outlier_score)

# 2C. Visualise outlier vs misclassification
ggplot(diagnose, aes(x = outlier_score, fill = (pred == Behaviour))) +
  geom_density(alpha = 0.4) +
  scale_fill_manual(values = c("TRUE" = "#1b9e77", "FALSE" = "#d95f02"),
                    labels = c("FALSE" = "Misclassified", "TRUE" = "Correct")) +
  labs(
    x = "Outlier score (max |z| across all predictors)",
    y = "Density",
    fill = "Correctly classified?"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(colour = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
  )


# ==========================================================
# 3. DO INDIVIDUALS DIFFER SYSTEMATICALLY?
# ==========================================================

# 3A. Individual-level offsets (means & SDs across ALL features)
ind_offsets <- df %>%
  group_by(Individual) %>%
  summarise(
    across(all_of(num_cols_all),
           mean, .names = "{.col}_indMean"),
    across(all_of(num_cols_all),
           sd,   .names = "{.col}_indSD"),
    .groups = "drop"
  )

ind_offsets

write.csv(
  ind_offsets,
  "insert save location",
  row.names = FALSE
)

# 3B. Compare individual dispersions (CV across ALL features)
ind_dispersion <- df %>%
  group_by(Individual) %>%
  summarise(
    across(
      all_of(num_cols_all),
      ~ sd(., na.rm = TRUE) / mean(., na.rm = TRUE),
      .names = "{.col}_cv"
    ),
    .groups = "drop"
  )

ind_dispersion

write.csv(
  ind_dispersion,
  "insert save location",
  row.names = FALSE
)

# 3C. PCA by individual (visual check), using ALL features
pca <- prcomp(df_num, scale. = TRUE)

pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Individual = df$Individual
  #Behaviour  = df$Behaviour
)

#shape = Behaviour#
ggplot(pca_df, aes(PC1, PC2, colour = Individual)) +
  geom_point(alpha = 0.4, size = 2) +
  stat_ellipse(type = "norm", level = 0.95, linewidth = 0.5) +
  scale_colour_brewer(palette = "Dark2") +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid = element_blank()
  ) +
  labs(
    x = "PC1",
    y = "PC2"
  )

# 3D. LOSO accuracy vs individual-level metrics (FFT model)
# Assumes you have:
#   loso_results_fft with columns: Individual, Accuracy, Kappa

loso_by_ind <- loso_results_fft %>%
  left_join(ind_offsets,    by = "Individual") %>%
  left_join(ind_dispersion, by = "Individual")

# Example quick relationships:
# Accuracy vs mean ODBA and dispersion in ODBA
plot(loso_by_ind$Accuracy ~ loso_by_ind$Mean_ODBA_indMean,
     xlab = "Mean ODBA (individual mean)", ylab = "LOSO Accuracy",
     main = "LOSO accuracy vs individual mean ODBA")

plot(loso_by_ind$Accuracy ~ loso_by_ind$Mean_ODBA_indSD,
     xlab = "SD of ODBA (individual)", ylab = "LOSO Accuracy",
     main = "LOSO accuracy vs individual ODBA variability")

#------------------------------------------------------------
# PCoA at the INDIVIDUAL level (offsets + dispersion)
# - Computes individual centroids in feature space (offsets)
# - Visualises individuals + behaviours in PCoA space
# - Quantifies and tests dispersion among individuals (betadisper)
#------------------------------------------------------------

library(tidyverse)
library(vegan)

#---------------------------
# 0) Inputs
#---------------------------
df <- behav_df_model_fft   # <-- your main dataframe (has Individual + Behaviour + features)

# Feature sets (edit if needed)
# Original summary-domain features
num_cols_summary <- c(
  "Mean_ODBA",
  "Mean_X","SD_X",
  "Mean_Y","SD_Y",
  "Mean_Z","SD_Z"
)

# Engineered features (as created earlier in your pipeline)
num_cols_eng <- c(
  "Mean_vecMag",
  #"SD_vecMag",
  #"ODBA_rel",
  #"Pitch_mean",
  #"Roll_mean",
  #"CV_X",
  "CV_Y",#"CV_Z",
  "VertHoriz_SD",
  "VertHoriz_mean"
)

# FFT-based features
num_cols_fft <- c(
  "domF_X","specCent_X","specEnt_X",
  "domF_Y",#"specCent_Y",
  "specEnt_Y",
  "domF_Z"#"specCent_Z","specEnt_Z"
)

num_cols_all <- c(num_cols_summary, num_cols_eng, num_cols_fft)

# Sanity checks
stopifnot(all(c("Individual","Behaviour") %in% names(df)))
stopifnot(all(num_cols_all %in% names(df)))

#---------------------------
# 1) Build numeric matrix and distance
#---------------------------
X <- df %>%
  select(all_of(num_cols_all)) %>%
  mutate(across(everything(), as.numeric))

# Scale features so no single feature dominates distances
X_scaled <- scale(X)

# Euclidean distance on scaled features (matches your earlier betadisper approach)
D <- dist(X_scaled, method = "euclidean")

#---------------------------
# 2) PCoA (cmdscale)
#---------------------------
pcoa <- cmdscale(D, k = 2, eig = TRUE)

# Percent variance explained (PCoA is based on eigenvalues)
var_exp <- 100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0])

pcoa_scores <- tibble(
  PCoA1 = pcoa$points[, 1],
  PCoA2 = pcoa$points[, 2],
  Individual = df$Individual,
  Behaviour  = df$Behaviour
)

#---------------------------
# 3) Individual OFFSETS = centroids in PCoA space
#---------------------------
ind_centroids <- pcoa_scores %>%
  group_by(Individual) %>%
  summarise(
    cen1 = mean(PCoA1, na.rm = TRUE),
    cen2 = mean(PCoA2, na.rm = TRUE),
    n_windows = n(),
    .groups = "drop"
  )

# Distance from each point to its Individual centroid (within-individual spread)
pcoa_scores2 <- pcoa_scores %>%
  left_join(ind_centroids, by = "Individual") %>%
  mutate(
    dist_to_ind_centroid = sqrt((PCoA1 - cen1)^2 + (PCoA2 - cen2)^2)
  )

# Summarise within-individual dispersion (useful for interpretation)
ind_disp_summary <- pcoa_scores2 %>%
  group_by(Individual) %>%
  summarise(
    mean_dist = mean(dist_to_ind_centroid, na.rm = TRUE),
    median_dist = median(dist_to_ind_centroid, na.rm = TRUE),
    .groups = "drop"
  )

print(ind_disp_summary)

#---------------------------
# 4) Test: do Individuals differ in dispersion? (betadisper)
#   This tests whether individuals differ in *within-group spread*
#---------------------------
bd_ind <- betadisper(D, group = df$Individual)
anova_bd_ind <- anova(bd_ind)
print(anova_bd_ind)

# Pairwise comparisons (Tukey) for which individuals differ in dispersion
tuk_ind <- TukeyHSD(bd_ind)
print(tuk_ind)

#---------------------------
# 5) Plots
#   A) PCoA points coloured by Individual, shaped by Behaviour
#   B) Add individual centroids + segments to centroids (offset visualization)
#   C) Dispersion plot (distance to individual centroid)
#---------------------------

library(ggplot2)

# A + B: PCoA “map” with individual centroids and offsets
p_pcoa_ind <- ggplot(pcoa_scores2, aes(PCoA1, PCoA2)) +
  stat_ellipse(aes(colour = Individual),
               level = 0.95,
               type  = "t",
               linewidth = 0.9,
               linetype  = 2) +
  geom_point(aes(colour = Individual), alpha = 0.35, size = 2) +
  # segments from points to centroid (shows within-individual spread)
  geom_segment(aes(x = cen1, y = cen2, xend = PCoA1, yend = PCoA2, colour = Individual),
               alpha = 0.08, linewidth = 0.3) +
  # centroid markers
  geom_point(data = ind_centroids, aes(cen1, cen2, colour = Individual),
             size = 5, stroke = 1.2) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(colour = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ) +
  labs(
    x = paste0("PCoA1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PCoA2 (", round(var_exp[2], 1), "%)"),
    colour = "Individual"
    
  )

print(p_pcoa_ind)

# C: Dispersion interpretation — distances to individual centroid
p_disp_ind <- ggplot(pcoa_scores2, aes(x = Individual, y = dist_to_ind_centroid, fill = Individual)) +
  geom_boxplot(outlier.alpha = 0.15) +
  geom_jitter(width = 0.12, alpha = 0.25, size = 1) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(colour = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ) +
  theme(legend.position = "none") +
  labs(
    x = "Individual",
    y = "Distance to individual centroid (multivariate spread)"
    
  )

print(p_disp_ind)

## ---------------------------------------------------------
## 6) Combine panels into one figure
## ---------------------------------------------------------
fig_bd_ind <- p_pcoa_ind + p_disp_ind + plot_layout(widths = c(1.25, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 14, face = "bold"),
    plot.tag.position = c(0.01, 0.98)
  )

# Print to screen
fig_bd_ind

#---------------------------
# 6) Optional: save outputs
#---------------------------
# ggsave("PCoA_individual_level.png", p_pcoa_ind, width = 9, height = 6, dpi = 300)
# ggsave("Dispersion_by_individual.png", p_disp_ind, width = 7, height = 5, dpi = 300)



