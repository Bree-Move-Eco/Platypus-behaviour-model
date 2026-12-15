# ============================================================================
# BEHAVIOUR-SPECIFIC SENSITIVITY HEATMAP (THREE PANELS)
# Standalone script: uses the sensitivity values supplied in the manuscript.
# Does not require rerunning the Random Forest models.
# ============================================================================

required <- c('ggplot2', 'dplyr', 'tidyr', 'scales')
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop('Install missing packages: install.packages(c(',
                          paste(sprintf('"%s"', missing), collapse = ', '), '))')

library(ggplot2)
library(dplyr)
library(tidyr)

# Set this to your preferred output folder, if desired.
output_dir <- file.path(getwd(), 'Sensitivity_heatmap_results')
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

behaviours <- c('Burrow rest', 'Foraging', 'Grooming', 'Diving', 'Surface rest')
windows <- c('Variable', '1 s', '2 s', '3 s')
models <- c('A. Summary statistics',
            'B. Engineered + summary statistics',
            'C. FFT-derived + engineered + summary statistics')

# Each row is one behaviour; each column is Variable, 1 s, 2 s, 3 s.
# Values are SENSITIVITY on the 0-1 scale (not accuracy or specificity).
summary_values <- matrix(c(
  .83, .9505582, .9646302, .9707317,  # Burrow rest
  .75, .5821326, .4277108, .6363636,  # Foraging
  .66, .5674300, .6642857, .6413043,  # Grooming
  .70, .0000000, .1111111, .0000000,  # Diving
  .82, .5182482, .6071429, .5625000   # Surface rest
), nrow = 5, byrow = TRUE, dimnames = list(behaviours, windows))

engineered_values <- matrix(c(
  1.00, .9617225, .9646302, .9609756,
  .75, .5936599, .4397590, .6181818,
  .83, .5547074, .6428571, .6086957,
  .90, .0000000, .0000000, .0000000,
  .64, .4963504, .5952381, .5625000
), nrow = 5, byrow = TRUE, dimnames = list(behaviours, windows))

fft_values <- matrix(c(
  1.00, .9601276, .9678457, .9463415,
  .96, .7319885, .6927711, .8060606,
  .75, .7022901, .7000000, .6521739,
  1.00, .0000000, .0000000, .0000000,
  .64, .7299270, .6904762, .6250000
), nrow = 5, byrow = TRUE, dimnames = list(behaviours, windows))

matrix_to_long <- function(mat, model_label) {
  data.frame(
    Model = model_label,
    Behaviour = rep(rownames(mat), each = ncol(mat)),
    Window = rep(colnames(mat), times = nrow(mat)),
    Sensitivity = as.vector(t(mat)),
    stringsAsFactors = FALSE
  )
}

plot_data <- bind_rows(
  matrix_to_long(summary_values, models[1]),
  matrix_to_long(engineered_values, models[2]),
  matrix_to_long(fft_values, models[3])
) %>%
  mutate(
    Model = factor(Model, levels = models),
    Behaviour = factor(Behaviour, levels = rev(behaviours)),
    Window = factor(Window, levels = windows),
    Percent = 100 * Sensitivity,
    Cell_label = sprintf('%.1f', Percent),
    Label_colour = ifelse(Percent >= 65, 'white', 'black')
  )

# Check completeness: 3 models x 5 behaviours x 4 window types = 60 cells.
stopifnot(nrow(plot_data) == 60L,
          !anyNA(plot_data$Sensitivity),
          all(plot_data$Sensitivity >= 0 & plot_data$Sensitivity <= 1))

p <- ggplot(plot_data, aes(x = Window, y = Behaviour, fill = Percent)) +
  geom_tile(colour = 'white', linewidth = 0.9, width = 0.98, height = 0.98) +
  geom_text(aes(label = Cell_label, colour = Label_colour),
            size = 3.7, fontface = 'bold', show.legend = FALSE) +
  scale_colour_identity() +
  scale_fill_gradient(
    low = '#F1F5F3', high = '#12685B',
    limits = c(0, 100), breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, '%'),
    name = 'Sensitivity'
  ) +
  scale_x_discrete(drop = FALSE, position = 'bottom') +
  scale_y_discrete(drop = FALSE) +
  facet_grid(rows = vars(Model), switch = 'y') +
  coord_fixed(ratio = 0.68) +
  labs(
    x = 'Window duration', y = NULL,
    title = 'Behaviour-specific classification sensitivity',
    subtitle = 'Random Forest models; 70/30 validation; cell values are sensitivity (%)',
    caption = paste0(
      'Variable = complete annotated behavioural events; fixed durations = non-overlapping windows. ',
      'Fixed-window diving test observations: 1 s, n = 26; 2 s, n = 9; 3 s, n = 3. ',
      'Interpret cross-approach differences with caution.'
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.y = grid::unit(0.5, 'lines'),
    strip.placement = 'outside',
    strip.background = element_rect(fill = '#EDF1F0', colour = NA),
    strip.text.y.left = element_text(angle = 90, face = 'bold', size = 10,
                                     margin = margin(6, 6, 6, 6)),
    axis.text.x = element_text(face = 'bold', size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(face = 'bold', size = 15),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(size = 8.5, hjust = 0, colour = '#444444'),
    legend.position = 'right',
    legend.key.height = grid::unit(2.0, 'cm'),
    plot.margin = margin(12, 16, 12, 12)
  ) +
  guides(fill = guide_colourbar(barwidth = grid::unit(0.65, 'cm'),
                               barheight = grid::unit(5, 'cm')))

print(p)

ggsave(file.path(output_dir, 'Figure_sensitivity_heatmap.png'),
       plot = p, width = 10.5, height = 9.5, units = 'in', dpi = 400,
       bg = 'white', limitsize = FALSE)
ggsave(file.path(output_dir, 'Figure_sensitivity_heatmap.pdf'),
       plot = p, width = 10.5, height = 9.5, units = 'in',
       bg = 'white', limitsize = FALSE)
write.csv(plot_data %>% mutate(Behaviour = as.character(Behaviour),
                               Window = as.character(Window),
                               Model = as.character(Model)),
          file.path(output_dir, 'Figure_sensitivity_heatmap_data.csv'),
          row.names = FALSE)
message('Saved figure and data to: ', normalizePath(output_dir))
