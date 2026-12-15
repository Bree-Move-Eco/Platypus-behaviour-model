# ============================================================================
# PLATYPUS RANDOM FOREST: FIXED 1-s, 2-s AND 3-s WINDOW COMPARISON
# ============================================================================
# Repeats the three model configurations in the original supplied script:
#   Summary -> Engineered + summary -> FFT + engineered + summary
# with the original model-specific predictor selections and RF settings.
# Also provides an optional switch for the predictor sets in manuscript Table 2.
#
# Each video-verified event (Individual + WindowID) is divided into consecutive,
# NON-OVERLAPPING 50-, 100- or 150-sample windows. Incomplete trailing windows are
# excluded. All windows from the same event stay in the same 70/30 partition.
# LOSO holds out a complete individual. All three models within a duration use
# identical rows and identical validation partitions.
#
# IMPORTANT: this differs from the previous one-central-window-per-event
# sensitivity analysis. Here longer events contribute MORE fixed windows.
# ============================================================================

# Install once if necessary:
# install.packages(c('dplyr','tidyr','purrr','tibble','ggplot2','randomForest','caret'))

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(ggplot2)
library(randomForest)
library(caret)

# --- EDIT THIS DIRECTORY to match your computer ---
data_dir <- 'file path insert here'
input_file <- file.path(data_dir, 'combined_behaviour_ALLindividuals_accelerometer_output.csv')

stopifnot(file.exists(input_file))

output_dir <- file.path(data_dir, 'RF_fixed_window_results')
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fs <- 50L
window_seconds <- c(1L, 2L, 3L)
set.seed(123)

# 'original' = exact ACTIVE feature lists from the code you supplied.
# 'manuscript' = exact predictor lists you previously supplied for Table 2.
predictor_selection <- 'original'  # change to 'manuscript' if desired

classes <- c('BurrowRest','Foraging','Grooming','Diving','SurfaceRest')

# --- Model-specific predictor lists ---
feature_sets_original <- list(
  Summary = c('Mean_ODBA','Mean_X','SD_X','Mean_Y','SD_Y','Mean_Z','SD_Z'),
  Engineered = c('SD_Z','SD_X','SD_Y','Mean_X','Mean_Z','Mean_ODBA',
                 'Mean_vecMag','SD_vecMag','ODBA_rel','CV_X','VertHoriz_SD'),
  FFT = c('domF_X','specCent_X','specEnt_X','domF_Y','specEnt_Y','domF_Z',
          'SD_Z','SD_X','SD_Y','Mean_X','Mean_Z','Mean_Y','Mean_ODBA',
          'Mean_vecMag','CV_Y','VertHoriz_SD','VertHoriz_mean')
)
feature_sets_manuscript <- list(
  Summary = c('SD_Z','SD_X','SD_Y','Mean_ODBA','Mean_X','Mean_Z','Mean_Y'),
  Engineered = c('CV_Y','SD_X','SD_Z','Mean_X','Mean_Z','Mean_ODBA',
                 'Mean_vecMag','Mean_Y','ODBA_rel','Roll_Mean'),
  FFT = c('SD_Z','domF_Y','SD_X','SD_Y','Mean_ODBA','Mean_vecMag',
          'domF_X','domF_Z','VertHoriz_SD','specEnt_X','Mean_Z',
          'specCent_X','Mean_X','specEnt_Y','Mean_Y','VertHoriz_mean','CV_Y')
)
feature_sets <- switch(predictor_selection,
                       original = feature_sets_original,
                       manuscript = feature_sets_manuscript,
                       stop('predictor_selection must be original or manuscript'))
rf_settings <- list(Summary = c(ntree=3000L,mtry=4L),
                    Engineered = c(ntree=2500L,mtry=3L),
                    FFT = c(ntree=3000L,mtry=4L))

# --- Read data and preserve video-verified event IDs ---
raw <- read.csv(input_file, check.names=FALSE, stringsAsFactors=FALSE)
required <- c('Individual','Behaviour','WindowID','x_axis','y_axis','z_axis',
              'x_Dynamic','y_Dynamic','z_Dynamic','ODBA')
missing <- setdiff(required, names(raw))
if (length(missing)) stop('Missing raw columns: ', paste(missing, collapse=', '))

# Original summary file contained SurfaceSwimming as a separate class, while
# the raw file often already uses Foraging. Explicitly combine the labels.
raw <- raw %>%
  mutate(Individual = as.character(Individual),
         WindowID = as.character(WindowID),
         Behaviour = if_else(Behaviour == 'SurfaceSwimming', 'Foraging', Behaviour)) %>%
  filter(Behaviour %in% classes, !is.na(Individual), !is.na(WindowID))

# Sort samples within each event. Time_elapsed is preferable when present.
if ('Time_elapsed' %in% names(raw)) {
  raw <- raw %>% arrange(Individual, WindowID, Time_elapsed)
} else {
  warning('Time_elapsed not present; retaining file row order within events.')
  raw <- raw %>% arrange(Individual, WindowID)
}

# Verify an event has only one behaviour label.
ambiguous <- raw %>% count(Individual, WindowID, name='n', Behaviour) %>%
  count(Individual, WindowID, name='n_labels') %>% filter(n_labels > 1)
if (nrow(ambiguous)) stop('Some Individual + WindowID events have multiple behaviour labels.')

# --- FFT functions matching the supplied original code ---
fft_axis <- function(x, fs=50, prefix='X') {
  nm <- paste0(c('domF_','specCent_','specEnt_'), prefix)
  if (any(!is.finite(x)) || length(x) < 4L) {
    return(setNames(rep(NA_real_, 3), nm))
  }
  x <- x - mean(x)
  n <- length(x)
  kmax <- floor(n/2)
  if (kmax < 2L) return(setNames(rep(NA_real_,3),nm))
  power <- Mod(fft(x)[2:(kmax+1)])^2
  freq <- (1:kmax)*fs/n
  if (!is.finite(sum(power)) || sum(power) <= 0) {
    return(setNames(c(0,0,0), nm))
  }
  p <- power/sum(power)
  setNames(c(freq[which.max(power)], sum(freq*p),
             -sum(p*log(p+1e-12))/log(length(p))), nm)
}

# --- Predictor extraction from a SINGLE fixed window ---
extract_predictors <- function(s) {
  m <- c(Mean_X=mean(s$x_Dynamic),
         Mean_Y=mean(s$y_Dynamic),
         Mean_Z=mean(s$z_Dynamic))
  sdv <- c(SD_X=sd(s$x_Dynamic),
           SD_Y=sd(s$y_Dynamic),
           SD_Z=sd(s$z_Dynamic))
  odba <- mean(s$ODBA)
  mag <- sqrt(sum(m^2))
  sdmag <- sqrt(sum(sdv^2))
  out <- c(m, sdv, Mean_ODBA=odba,
           Mean_vecMag=mag, SD_vecMag=sdmag,
           ODBA_rel=odba/(mag+1e-6),
           Pitch_mean=atan2(m['Mean_Z'],sqrt(m['Mean_X']^2+m['Mean_Y']^2))*180/pi,
           Roll_mean=atan2(m['Mean_Y'],sqrt(m['Mean_X']^2+m['Mean_Z']^2))*180/pi,
           CV_X=sdv['SD_X']/(abs(m['Mean_X'])+1e-6),
           CV_Y=sdv['SD_Y']/(abs(m['Mean_Y'])+1e-6),
           CV_Z=sdv['SD_Z']/(abs(m['Mean_Z'])+1e-6),
           VertHoriz_SD=sdv['SD_Z']/(sdv['SD_X']+sdv['SD_Y']+1e-6),
           VertHoriz_mean=abs(m['Mean_Z'])/(abs(m['Mean_X'])+abs(m['Mean_Y'])+1e-6))
  # Strip accidental names inherited from named vector arithmetic.
  names(out) <- sub('\\..*$', '', names(out))
  # Manuscript predictor is named Roll_Mean; same atan2 calculation as Roll_mean.
  out <- c(out, Roll_Mean=unname(out['Roll_mean']))
  c(out,
    fft_axis(s$x_axis,fs,'X'),
    fft_axis(s$y_axis,fs,'Y'),
    fft_axis(s$z_axis,fs,'Z'))
}

# --- Construct ALL consecutive non-overlapping fixed windows per event ---
make_windows <- function(duration_s) {
  samples_per_window <- as.integer(duration_s*fs)
  event_groups <- split(raw, interaction(raw$Individual, raw$WindowID, drop=TRUE))
  windows <- lapply(event_groups, function(s) {
    n_complete <- nrow(s) %/% samples_per_window
    if (n_complete == 0L) return(NULL)
    s <- s[seq_len(n_complete*samples_per_window), , drop=FALSE]
    s$Subwindow <- rep(seq_len(n_complete), each=samples_per_window)
    split(s, s$Subwindow)
  })
  windows <- unlist(windows, recursive=FALSE)
  if (!length(windows)) stop('No complete windows for ',duration_s,' seconds')
  out <- lapply(windows, function(s) {
    x <- extract_predictors(s)
    tibble(Individual=s$Individual[1], Behaviour=s$Behaviour[1],
           WindowID=s$WindowID[1], Subwindow=s$Subwindow[1],
           EventID=paste(s$Individual[1],s$WindowID[1],sep='::'),
           Duration_s=duration_s,
           !!!as.list(x))
  })
  bind_rows(out) %>% mutate(Behaviour=factor(Behaviour,levels=classes))
}

# --- Metrics (always show all five classes) ---
get_metrics <- function(truth, predicted) {
  truth <- factor(truth,levels=classes)
  predicted <- factor(predicted,levels=classes)
  cm <- confusionMatrix(predicted,truth)
  per <- as.data.frame(cm$byClass)
  if (is.null(dim(cm$byClass))) {
    stop('Expected multiclass confusion matrix.')
  }
  tibble(Accuracy=unname(cm$overall['Accuracy']),
         Kappa=unname(cm$overall['Kappa']))
}
get_class_metrics <- function(truth,predicted) {
  truth <- factor(truth,levels=classes)
  predicted <- factor(predicted,levels=classes)
  tab <- table(Truth=truth,Predicted=predicted)
  tibble(Behaviour=classes,
         n_test=as.integer(rowSums(tab)),
         Sensitivity=ifelse(rowSums(tab)>0,diag(tab)/rowSums(tab),NA_real_),
         Specificity=vapply(seq_along(classes), function(k) {
           tn <- sum(tab[-k,-k,drop=FALSE]); fp <- sum(tab[-k,k]);
           if ((tn+fp)==0) return(NA_real_)
           tn/(tn+fp)
         },numeric(1)))
}

# Grouped event-level stratified partition, preserving all windows in an event.
# The resulting ~70/30 fraction refers to events, not necessarily windows.
make_grouped_partition <- function(df) {
  events <- df %>% distinct(EventID,Behaviour)
  set.seed(123)
  idx <- caret::createDataPartition(events$Behaviour,p=.7,list=FALSE)
  train_events <- events$EventID[as.vector(idx)]
  list(train=which(df$EventID %in% train_events),
       test=which(!df$EventID %in% train_events))
}

# --- Fit model and generate test predictions ---
fit_predict <- function(train,test,cols,settings,seed=123) {
  set.seed(seed)
  model <- randomForest(x=train[,cols,drop=FALSE],
                        y=train$Behaviour,
                        ntree=unname(settings['ntree']),
                        mtry=unname(settings['mtry']),
                        importance=TRUE)
  pred <- predict(model,newdata=test[,cols,drop=FALSE])
  list(model=model,pred=pred)
}

all_overall <- list(); all_class <- list(); all_importance <- list()
all_counts <- list(); all_event_counts <- list()
all_predictions <- list()

for (duration in window_seconds) {
  message('Building ',duration,'-second windows...')
  df <- make_windows(duration)
  required_features <- unique(unlist(feature_sets))
  absent <- setdiff(required_features,names(df))
  if (length(absent)) stop('Missing calculated predictors: ',paste(absent,collapse=', '))
  # The SAME complete-case observations are used for all models.
  df <- df %>% filter(if_all(all_of(required_features), is.finite))
  df$Behaviour <- factor(df$Behaviour,levels=classes)
  df$Individual <- factor(df$Individual)
  if (nrow(df)<20) stop('Too few windows after filtering')

  all_counts[[as.character(duration)]] <- df %>% count(Behaviour,name='n_windows') %>%
    mutate(Duration_s=duration)
  all_event_counts[[as.character(duration)]] <- df %>%
    distinct(Behaviour,EventID) %>% count(Behaviour,name='n_events') %>%
    mutate(Duration_s=duration)
  write.csv(df,file.path(output_dir,paste0('predictors_',duration,'s.csv')),
            row.names=FALSE)
  split_idx <- make_grouped_partition(df)
  train <- df[split_idx$train,,drop=FALSE]
  test <- df[split_idx$test,,drop=FALSE]
  if (!all(classes %in% unique(as.character(train$Behaviour)))) {
    stop('Not all behaviours in training split for ',duration,'s')
  }

  for (model_name in names(feature_sets)) {
    cols <- feature_sets[[model_name]]
    settings <- rf_settings[[model_name]]
    message('  ',model_name,': grouped 70/30 and LOSO')
    fitted <- fit_predict(train,test,cols,settings)
    group_metrics <- get_metrics(test$Behaviour,fitted$pred)
    all_overall[[length(all_overall)+1L]] <- group_metrics %>%
      mutate(Duration_s=duration,Model=model_name,
             Validation='Grouped_70_30',HeldOut='Grouped',
             n_train=nrow(train),n_test=nrow(test))
    all_class[[length(all_class)+1L]] <- get_class_metrics(test$Behaviour,fitted$pred) %>%
      mutate(Duration_s=duration,Model=model_name,
             Validation='Grouped_70_30',HeldOut='Grouped')
    all_predictions[[length(all_predictions)+1L]] <- test %>%
      transmute(Duration_s=duration,Model=model_name,
                Validation='Grouped_70_30',HeldOut='Grouped',
                EventID,Subwindow,Truth=as.character(Behaviour),
                Predicted=as.character(fitted$pred))
    imp <- randomForest::importance(fitted$model)
    all_importance[[length(all_importance)+1L]] <- tibble(
      Duration_s=duration,Model=model_name,
      Predictor=rownames(imp),
      MeanDecreaseAccuracy=imp[,'MeanDecreaseAccuracy'])

    for (ind in levels(df$Individual)) {
      train_i <- df %>% filter(Individual != ind)
      test_i <- df %>% filter(Individual == ind)
      if (!nrow(test_i)) next
      fitted_i <- fit_predict(train_i,test_i,cols,settings)
      metrics_i <- get_metrics(test_i$Behaviour,fitted_i$pred)
      all_overall[[length(all_overall)+1L]] <- metrics_i %>%
        mutate(Duration_s=duration,Model=model_name,
               Validation='LOSO',HeldOut=ind,
               n_train=nrow(train_i),n_test=nrow(test_i))
      all_class[[length(all_class)+1L]] <- get_class_metrics(test_i$Behaviour,fitted_i$pred) %>%
        mutate(Duration_s=duration,Model=model_name,
               Validation='LOSO',HeldOut=ind)
      all_predictions[[length(all_predictions)+1L]] <- test_i %>%
        transmute(Duration_s=duration,Model=model_name,
                  Validation='LOSO',HeldOut=ind,
                  EventID,Subwindow,Truth=as.character(Behaviour),
                  Predicted=as.character(fitted_i$pred))
    }
  }
}

# --- Save outputs ---
# Specificity is computed one-vs-rest for each behaviour. The macro mean
# is useful for a single-number summary but is not overall accuracy.
overall <- bind_rows(all_overall)
per_class <- bind_rows(all_class)
importance_df <- bind_rows(all_importance)
counts <- bind_rows(all_counts)
event_counts <- bind_rows(all_event_counts)
predictions <- bind_rows(all_predictions)
# Grouped 70/30 split: accuracy, kappa and macro-average specificity.
# Macro specificity is the arithmetic mean of the five one-vs-rest class
# specificities; the class-level results are also exported separately.
grouped_70_30_summary <- overall %>%
  filter(Validation == 'Grouped_70_30') %>%
  left_join(
    per_class %>%
      filter(Validation == 'Grouped_70_30') %>%
      group_by(Duration_s, Model, Validation, HeldOut) %>%
      summarise(MeanSpecificity = mean(Specificity, na.rm = TRUE),
                MeanSensitivity = mean(Sensitivity, na.rm = TRUE),
                .groups = 'drop'),
    by = c('Duration_s', 'Model', 'Validation', 'HeldOut')
  ) %>%
  select(Duration_s, Model, n_train, n_test, Accuracy, Kappa,
         MeanSensitivity, MeanSpecificity)

# 70/30 specificity and sensitivity for EACH behaviour, rather than
# only their macro-averages.
grouped_70_30_per_class <- per_class %>%
  filter(Validation == 'Grouped_70_30') %>%
  select(Duration_s, Model, Behaviour, n_test, Sensitivity, Specificity)

loso_summary <- overall %>% filter(Validation=='LOSO') %>%
  group_by(Duration_s,Model) %>%
  summarise(n_individuals=n(),
            MeanAccuracy=mean(Accuracy,na.rm=TRUE),
            SDAccuracy=sd(Accuracy,na.rm=TRUE),
            MeanKappa=mean(Kappa,na.rm=TRUE),
            .groups='drop')

write.csv(overall,file.path(output_dir,'all_validation_results.csv'),row.names=FALSE)
write.csv(grouped_70_30_summary,file.path(output_dir,'grouped_70_30_summary.csv'),row.names=FALSE)
write.csv(grouped_70_30_per_class,file.path(output_dir,'grouped_70_30_per_class.csv'),row.names=FALSE)
write.csv(loso_summary,file.path(output_dir,'loso_summary.csv'),row.names=FALSE)
write.csv(per_class,file.path(output_dir,'per_class_sensitivity.csv'),row.names=FALSE)
write.csv(importance_df,file.path(output_dir,'variable_importance.csv'),row.names=FALSE)
write.csv(counts,file.path(output_dir,'window_counts.csv'),row.names=FALSE)
write.csv(event_counts,file.path(output_dir,'event_counts.csv'),row.names=FALSE)
write.csv(predictions,file.path(output_dir,'test_predictions.csv'),row.names=FALSE)
write.csv(bind_rows(lapply(names(feature_sets), function(nm)
  tibble(Model=nm,Predictor=feature_sets[[nm]]))),
  file.path(output_dir,'model_predictors.csv'),row.names=FALSE)

p <- ggplot(loso_summary,aes(x=factor(Duration_s),y=MeanAccuracy,fill=Model)) +
  geom_col(position=position_dodge(width=.75),width=.68) +
  geom_errorbar(aes(ymin=pmax(0,MeanAccuracy-SDAccuracy),
                    ymax=pmin(1,MeanAccuracy+SDAccuracy)),
                position=position_dodge(width=.75),width=.18) +
  scale_y_continuous(limits=c(0,1),labels=function(x) paste0(round(x*100),'%')) +
  labs(x='Fixed window duration (seconds)',y='Mean LOSO accuracy',
       title='Behaviour classification by fixed window duration') +
  theme_bw(base_size=12)
ggsave(file.path(output_dir,'loso_accuracy_by_duration.png'),p,
       width=9,height=5,dpi=300)

print(counts)
print(event_counts)
print(loso_summary)
cat('\nGrouped 70/30: accuracy, kappa and macro specificity/sensitivity\n')
print(grouped_70_30_summary)
cat('\nGrouped 70/30: behaviour-specific sensitivity and specificity\n')
print(grouped_70_30_per_class)
cat('\nResults saved to: ',output_dir,'\n')
cat('Predictor selection: ',predictor_selection,'\n')


# ============================================================================
# FIGURE 4: BEHAVIOURAL EVENT RETENTION AND USABLE WINDOW COUNTS
# APPEND THIS BLOCK TO THE END OF THE EXISTING RF SCRIPT.
# ONE shared legend centred beneath panels A and B (5 behaviours, 2 rows).
# Uses existing: event_counts, counts, output_dir, classes, ggplot2, dplyr, tidyr.
# Original variable-duration analysis: every original event retained, and
# one complete event = one variable-duration modelling observation.
# ============================================================================

# Make sure the original event counts are calculated from the unsegmented
# annotated dataset. In this script `raw` has one row per accelerometer sample.
original_events <- raw %>%
  distinct(Individual, WindowID, Behaviour) %>%
  count(Behaviour, name = 'n_events') %>%
  mutate(Duration = 'Variable')

# Sanity-check event counts. Expected original counts: 40, 81, 41, 35, 38
# (235 total). If different, inspect labelling/filtering before interpreting.
expected_events <- c(BurrowRest=40L, Foraging=81L, Grooming=41L,
                     Diving=35L, SurfaceRest=38L)
observed_events <- setNames(original_events$n_events,
                            as.character(original_events$Behaviour))
if (!identical(as.integer(observed_events[names(expected_events)]),
               as.integer(expected_events))) {
  warning('Original event counts differ from expected 235-event reference. ',
          'Check the event IDs, labels, and original event inclusion.')
}

# A: Retained events at each duration.
event_plot_data <- bind_rows(
  original_events,
  event_counts %>% mutate(Duration = paste0(Duration_s, ' s')) %>%
    select(Behaviour, n_events, Duration)
) %>%
  mutate(Duration = factor(Duration, levels = c('Variable','1 s','2 s','3 s')),
         Behaviour = factor(Behaviour, levels = classes))

# B: Variable duration = one window per original complete event.
# Fixed duration = number of non-overlapping, complete windows.
window_plot_data <- bind_rows(
  original_events %>% transmute(Behaviour, n_windows=n_events, Duration),
  counts %>% mutate(Duration=paste0(Duration_s, ' s')) %>%
    select(Behaviour, n_windows, Duration)
) %>%
  mutate(Duration = factor(Duration, levels = c('Variable','1 s','2 s','3 s')),
         Behaviour = factor(Behaviour, levels = classes))

# Shared behaviour palette for both panels.
behaviour_colors <- c(
  BurrowRest = '#4477AA',
  Foraging = '#228833',
  Grooming = '#CCBB44',
  Diving = '#EE6677',
  SurfaceRest = '#AA3377'
)

# Two side-by-side panels with different count scales. The variable-duration
# category is a reference condition, not a numeric point on the duration axis.
p_events <- ggplot(event_plot_data,
                   aes(x=Duration, y=n_events, fill=Behaviour)) +
  geom_col(width=0.72, color='white', linewidth=0.15) +
  scale_fill_manual(values=behaviour_colors, drop=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(0,0.08))) +
  labs(title='A',
       x='Analytical window duration', y='Number of events', fill='Behaviour') +
  theme_classic(base_size=12) +
  theme(plot.title=element_text(face='bold',size=12),
        axis.text.x=element_text(face='bold'),
        legend.position='bottom')

p_windows <- ggplot(window_plot_data,
                    aes(x=Duration, y=n_windows, fill=Behaviour)) +
  geom_col(width=0.72, color='white', linewidth=0.15) +
  scale_fill_manual(values=behaviour_colors, drop=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(0,0.08)),
                     labels=scales::comma) +
  labs(title='B',
       x='Analytical window duration', y='Number of windows', fill='Behaviour') +
  theme_classic(base_size=12) +
  theme(plot.title=element_text(face='bold',size=12),
        axis.text.x=element_text(face='bold'),
        legend.position='bottom')

# Use identical guides on BOTH plots; patchwork collects them into ONE legend.
# Two rows prevent the fifth behaviour label from being cut off.
shared_legend <- guides(fill=guide_legend(nrow=2, byrow=TRUE, title='Behaviour'))
p_events <- p_events + shared_legend
p_windows <- p_windows + shared_legend

# Combine using patchwork (install once if needed).
if (!requireNamespace('patchwork', quietly=TRUE)) {
  stop('Install patchwork once with install.packages("patchwork")')
}
figure4 <- (p_events + p_windows) +
  patchwork::plot_layout(guides='collect') & theme(legend.position='bottom',
            plot.caption=element_text(size=9,hjust=0),
            legend.text=element_text(size=10),
            legend.key.width=grid::unit(0.6,'cm'),
            legend.spacing.x=grid::unit(0.3,'cm'),
            legend.box.margin=margin(t=6,b=8),
            plot.margin=margin(10,16,16,10))

print(figure3)  # Show in RStudio Plots pane

ggsave(file.path(output_dir,'Figure4_event_and_window_retention.png'),
       figure3, width=12,height=7,dpi=400,bg='white')
ggsave(file.path(output_dir,'Figure4_event_and_window_retention.pdf'),
       figure3, width=12,height=7,bg='white')

# Export exactly the counts used to produce the figure.
write.csv(event_plot_data,
          file.path(output_dir,'Figure4_event_counts.csv'),row.names=FALSE)
write.csv(window_plot_data,
          file.path(output_dir,'Figure4_window_counts.csv'),row.names=FALSE)

cat('\nFIGURE 4: events per duration\n')
print(event_plot_data %>% group_by(Duration) %>%
        summarise(n_events=sum(n_events),.groups='drop'))
cat('\nFIGURE 4: modelling windows per duration\n')
print(window_plot_data %>% group_by(Duration) %>%
        summarise(n_windows=sum(n_windows),.groups='drop'))

