[README_Platypus_Accelerometry.md](https://github.com/user-attachments/files/36407935/README_Platypus_Accelerometry.md)
# Platypus-behaviour-model
Code and data set for platypus behaviour classification with accelerometry and machine learning
# Platypus accelerometry: behavioural classification data and R code for ex situ individuals

## Overview
This repository contains video-annotated tri-axial accelerometry data and R scripts supporting the development and evaluation of Random Forest classifiers for five behaviours of captive platypuses (Ornithorhynchus anatinus): burrow resting (`BurrowRest`), surface resting (`SurfaceRest`), grooming (`Grooming`), travelling/foraging (`Foraging`), and diving (`Diving`). The study compares summary acceleration statistics, engineered biomechanical predictors, and FFT-derived frequency-domain predictors. Original variable-duration behavioural events are compared with non-overlapping fixed 1-, 2-, and 3-second windows. Models are evaluated using 70/30 training–test partitions and leave-one-subject-out (LOSO) validation.

The data originate from four captive platypuses (individuals A–D) at Healesville Sanctuary, Victoria, Australia. Accelerometers sampled at 50 Hz and were mounted dorsally on the rump. Behaviour labels were assigned using synchronised video observations. This deposit supports a captive behavioural-classification study; it should not be described as a dataset of field deployments without additional files.

## Repository contents

### Data
- `Model accelerometer dataset.zip` — contains the two CSV files below. Unzip before running analyses.
- `combined_behaviour_ALLindividuals_accelerometer_output.csv` — sample-level accelerometry and derived measurements (264,353 rows, 19 columns). One row is an accelerometer sample, **not** a time window. Includes 236 distinct `Individual` + `WindowID` annotated events.
- `Summary stats each window.csv` — event-level summary predictor table (236 rows, 10 columns), one row per original video-verified event.
- `Platypus_Accelerometry_Metadata(20261026-003824).csv` — accompanying descriptive metadata (sections, fields and descriptions). Some descriptions are broad; the data dictionaries below reflect the actual CSV headers.

### R scripts
1. `Methods. Fig. 2 Conceptual representation of predictors and specific behaviours.R` — Figure 2 illustrative acceleration traces and predictor comparisons using selected events from individual B; reads sample-level CSV and exports a plot and numerical predictor values.
2. `Part 1A. Random Forest model five behaviours(1).R` — original variable-duration, event-level Random Forest models with summary, engineered and FFT predictors; train/test classification and LOSO validation. Reads `Summary stats each window.csv` and, in later sections, sample-level data for frequency features.
3. `Part 1B. platypus_RF_fixed_1s_2s_3s_progressive and Fig. 4.R` — constructs non-overlapping fixed 1-, 2-, and 3-s windows from sample-level data, extracts predictors, fits three model configurations, performs event-grouped 70/30 and LOSO validation, and generates window-retention outputs/Figure 4.
4. `Part 1C. Fig. 3 sensitivity heatmap window size.R` — Figure 3 heatmap of behaviour-specific sensitivities. **Values are entered directly in the script** from analysis results; it does not refit models.
5. `Part 1D. Fig 5. Confusion matrix training and test data.R` — Figure 5 training/test confusion matrices for original event-duration models. **Matrices are entered directly in the script**; it does not refit models.
6. `Part 2. Fig 6. Relative behaviour importance across models.R` — Figure 6 predictor-importance heatmap. **Importance values are entered directly in the script**; it does not refit models.
7. `Part 3. Fig 7-9 Validation and generalisability.R` — multivariate behavioural and individual-level ordination/dispersion and related validation diagnostics. Uses data objects created by the preceding modelling workflow and is **not standalone**.

## Data dictionary

### Sample-level CSV
| Column | Description |
| --- | --- |
| `epoc..ms.` | Epoch timestamp in milliseconds (as exported; confirm timezone before interpreting as local time). |
| `timestamp...1000.` | Timestamp text exported from source data. |
| `Time_elapsed` | Elapsed-time field used to order samples within annotated events. |
| `x_axis`, `y_axis`, `z_axis` | Raw acceleration for surge, sway and heave axes. |
| `x_sec_avg`, `y_sec_avg`, `z_sec_avg` | Rolling axis means representing the static component of acceleration. |
| `x_Dynamic`, `y_Dynamic`, `z_Dynamic` | Dynamic acceleration after subtracting the static component. |
| `x_DynamicPos`, `y_DynamicPos`, `z_DynamicPos` | Absolute values of axis-specific dynamic acceleration. |
| `ODBA` | Overall dynamic body acceleration, derived from absolute dynamic acceleration across axes. |
| `WindowID` | Identifier of a video-annotated behavioural event; use together with `Individual` as the event key. |
| `Individual` | Anonymised study animal identifier (A–D). |
| `Behaviour` | Video-annotated behavioural class. |

### Event-level summary CSV
| Column | Description |
| --- | --- |
| `Individual`, `Behaviour`, `WindowID` | Subject, behaviour label and original annotated event ID. |
| `Mean_X`, `Mean_Y`, `Mean_Z` | Mean dynamic acceleration along each axis within the original event. |
| `SD_X`, `SD_Y`, `SD_Z` | Standard deviation of dynamic acceleration along each axis within the original event. |
| `Mean_ODBA` | Mean overall dynamic body acceleration within the original event. |

Acceleration is expressed in gravitational acceleration units (`g`) in the analysis context. FFT-derived frequency measures are in Hz where applicable; engineered ratios, coefficients and entropy measures may be dimensionless. See script calculations for precise definitions.

## Study design and analytical workflow
1. Annotate video-verified behavioural events and align video with accelerometer recordings. Original event durations vary with behaviour (approximately 1–3 s for diving, 10–20 s for grooming/surface rest/foraging, and 30–60 s for burrow rest).
2. Compute event-level summary statistics and derived engineered and FFT predictors for the original variable-duration analysis (`Part 1A`).
3. Segment each original event into consecutive, non-overlapping 50-, 100-, or 150-sample windows at 50 Hz (1, 2 or 3 s). Exclude incomplete trailing segments (`Part 1B`). Longer events contribute more fixed windows than shorter events.
4. Fit three Random Forest configurations: summary statistics; summary plus selected engineered predictors; and summary/engineered plus selected FFT-derived predictors. **Predictor lists are model-specific and not necessarily strictly cumulative**; consult the active lists in the scripts.
5. Evaluate overall accuracy, Cohen’s kappa and behaviour-specific sensitivity/specificity; assess transferability using LOSO cross-validation.
6. Generate the sensitivity, event-retention, confusion-matrix, variable-importance and ordination/dispersion figures with the indicated scripts.

**Validation distinction:** The original `Part 1A` code uses `caret::createDataPartition` on event-level records for a stratified 70/30 split. The fixed-window `Part 1B` code groups all subwindows from the same annotated event into the same 70/30 partition to avoid leakage across training and test sets. Consequently, direct comparisons between original and fixed-window models also reflect differences in observational units, class balance and partitioning procedures.

## Running the code
- Use **R 4.5.1** (the version reported in the manuscript) or a compatible R release.
- Extract both CSV files from `Model accelerometer dataset.zip` into a working directory.
- Update local paths before execution. For example, `Part 1A` contains an author-specific absolute Windows path; `Part 1B` contains `data_dir <- 'file path insert here'`; other scripts use relative filenames or placeholder output paths.
- Run `Part 1A` for original event-duration models and derived in-memory objects. Run `Part 1B` independently for fixed-window comparisons. Run `Part 3` in an R session containing the expected model objects from `Part 1A`.
- Figure scripts `Part 1C`, `Part 1D` and `Part 2` can produce figures from values embedded in their source without rerunning the Random Forest models; if analysis outputs change, manually entered values must be updated.
- The conceptual Figure 2 script expects the sample-level CSV in the current working directory and uses event IDs from individual B.

Packages referenced across scripts include `tidyverse`, `dplyr`, `tidyr`, `purrr`, `tibble`, `randomForest`, `caret`, `ggplot2`, `scales`, `viridis`, `stringr`, `vegan`, and `patchwork`. Install missing packages before running. The scripts contain some `install.packages()` commands and local path placeholders; this is an archival research-code release rather than a fully automated, dependency-locked pipeline. A package lockfile and session information are not included.

## Data quality, interpretation and limitations
- Both included data tables contain **236** original annotated events. The event counts and any manuscript totals should be reconciled before publication if a different number (e.g., 235) is reported elsewhere.
- Sample-level rows are not statistically independent behavioural events. Fixed-window observations from the same event are related; use grouped partitioning where appropriate.
- Short diving events produce relatively few fixed windows; behaviour-specific sensitivity may be unstable with small test counts. High specificity does not imply high sensitivity.
- The dataset contains only four captive individuals and five annotated behaviour categories. Performance in free-ranging platypuses and for rarer behaviours has not been established by this deposit.
- Several plotting scripts contain hard-coded outputs; they reproduce archived visualisations but should not be mistaken for fresh model execution.
- The source metadata refers generally to captive validation and field deployment, but the **included data** are from the captive validation study.

## Ethics and provenance
Data were collected using dorsally attached, glue-on accelerometers with video-based behavioural validation at Healesville Sanctuary. Study approvals, permit numbers, funding acknowledgements and any access restrictions should be supplied from the associated publication or confirmed by the depositing authors before release. Animal identifiers in the files are coded A–D.

## Citation and reuse
Dataset and code citation: Breony Webb. 2026. Platypus accelerometry: behavioural classification data and R code for ex situ individuals. https://doi.org/10.26183/4qyk-rd78 

Associated article: [Breony Webb, Michelle Ryan, John Hunt, Jessica Thomas, Resolving Platypus Behaviour From Accelerometry: Frequency‐Domain Features Improve Detection of Rhythmic Behaviours in Hydrodynamically Challenging Aquatic Environments, Ecology and Evolution, 2026 and DOI: 10.1002/ece3.74757].

Licence: CC BY 4.0: Attribution 4.0 International.

Contact: Breony Webb, Western Sydney University, b.webb@westernsydney.edu.au 




