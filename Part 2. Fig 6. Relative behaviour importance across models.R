install.packages("viridis")

library(tidyverse)
library(viridis)
library(ggplot2)
library(stringr)
# --------------------------------------------------------
# 1. Load your manually pasted data from model run in Part 1A 
# --------------------------------------------------------
txt <- "
Model,Variable,BurrowRest,Foraging,Grooming,Diving,SurfaceRest
Summary statistics,Mean_ODBA,37.232180,20.681201,16.6599457,48.107463,1.1407760
Summary statistics,Mean_X,11.336417,11.433138,10.8631737,23.401906,-6.3957405
Summary statistics,SD_X,32.749556,27.559346,34.3658734,23.995528,3.5689092
Summary statistics,Mean_Y,8.960830,-2.881413,-0.9055827,0.424597,0.8689666
Summary statistics,SD_Y,36.993922,33.332271,16.6797553,32.444879,11.9685621
Summary statistics,Mean_Z,9.775073,3.334739,12.6231695,23.748449,1.6405201
Summary statistics,SD_Z,14.173771,42.378179,46.7446897,23.159221,20.8134121

Engineered,SD_Z,10.471764,29.27607,30.3872111,7.347145,12.738766
Engineered,SD_X,25.524499,38.35504,25.746032,1.35234,11.333076
Engineered,Mean_X,30.105948,24.68954,16.3499622,16.208615,11.434323
Engineered,Mean_Z,11.468126,31.47887,21.0167305,14.863516,11.527523
Engineered,Mean_Y,19.223533,20.47951,11.2045694,23.436369,6.582842
Engineered,Mean_ODBA,25.053621,24.34912,15.4375865,24.645813,9.823756
Engineered,Mean_vecMag,24.10616,22.36639,12.8410607,26.613067,8.840618
Engineered,ODBA_rel,-1.881921,15.83878,17.4872183,21.773056,9.051486
Engineered,Roll_mean,3.639396,19.19873,0.9675981,4.363044,-9.973845
Engineered,CV_Y,-2.804002,31.27032,39.5299374,8.650657,12.975487

FFT derived,domF_X,1.9004757,-6.787917,26.0593064,32.358572,8.40294055
FFT derived,specCent_X,11.6647191,9.261443,-1.8470371,7.668218,17.34968416
FFT derived,specEnt_X,8.3007943,16.242261,5.5599815,11.835785,9.23039022
FFT derived,domF_Y,3.2801318,-8.090795,46.497341,39.714989,12.26847633
FFT derived,specEnt_Y,5.9651059,9.063498,10.6092901,6.534104,-3.94907195
FFT derived,domF_Z,0.4662481,-7.799585,29.5532562,28.056443,8.21178466
FFT derived,SD_Z,21.3938697,33.101078,34.5658626,20.392977,23.02031086
FFT derived,SD_X,28.2742549,23.293981,33.552898,21.064451,15.64850697
FFT derived,SD_Y,29.579586,23.846177,18.5055909,26.688325,9.34286601
FFT derived,Mean_X,9.0539793,7.099688,3.3329341,9.507179,-0.25661961
FFT derived,Mean_Z,8.5032456,4.284062,11.4263254,16.686384,1.87020191
FFT derived,Mean_Y,7.9872023,-1.359503,3.3738492,1.197511,4.04132819
FFT derived,Mean_ODBA,28.3695988,15.85701,12.1219566,32.545661,4.86554771
FFT derived,Mean_vecMag,28.1189755,16.295737,11.1387683,29.17339,3.96681779
FFT derived,CV_Y,5.8868758,-2.318346,0.5339605,6.426595,-0.04024126
FFT derived,VertHoriz_SD,12.0140498,6.60453,6.8527179,23.17154,9.09260121
FFT derived,VertHoriz_mean,-0.8123351,6.47484,-1.0789795,6.104924,-7.67745493
"

imp <- read_csv(txt)

# --------------------------------------------------------
# 2. Assign biomechanical families
# --------------------------------------------------------

imp <- imp %>%
  mutate(
    Family = case_when(
      Variable %in% c("Mean_ODBA","SD_ODBA","Mean_vecMag","ODBA_rel") ~ "Movement magnitude",
      Variable %in% c("Mean_X","Mean_Y","Mean_Z","Roll_mean","VertHoriz_SD","VertHoriz_mean") ~ "Posture / orientation",
      Variable %in% c("SD_X","SD_Y","SD_Z","CV_Y","CV_X","CV_Z") ~ "Variability / signal noise",
      Variable %in% c("domF_X","domF_Y","domF_Z","specEnt_X","specEnt_Y","specCent_X","specCent_Y") ~ "Frequency-domain biomechanics",
      TRUE ~ "Other"
    )
  )

# --------------------------------------------------------
# 3. Reshape long + scale importance within each model
# --------------------------------------------------------
imp_long <- imp %>%
  pivot_longer(cols = c(BurrowRest, Foraging, Grooming, Diving, SurfaceRest),
               names_to = "Behaviour",
               values_to = "Importance") %>%
  group_by(Model) %>%
  mutate(Importance_scaled = scales::rescale(Importance)) %>%
  ungroup() %>%
  mutate(
    Model = factor(Model, levels = c("Summary statistics", "Engineered", "FFT derived")),
    Family = factor(Family,
                    levels = rev(c(
                      "Movement magnitude",
                      "Posture / orientation",
                      "Variability / signal noise",
                      "Frequency-domain biomechanics"
                    )))
  )

# --------------------------------------------------------
# 4. Heatmap
# --------------------------------------------------------

imp_long$Family <- factor(
  stringr::str_wrap(as.character(imp_long$Family), width = 18),
  levels = stringr::str_wrap(c(
    "Movement magnitude",
    "Posture / orientation",
    "Variability / signal noise",
    "Frequency-domain biomechanics"
  ), width = 18)
)

ggplot(imp_long,
       aes(x = Behaviour, y = Variable, fill = Importance_scaled)) +
  geom_tile(colour = "grey90", linewidth = 0.3) +
  facet_grid(Family ~ Model, scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_viridis_c(option = "C",
                       name = "Scaled importance",
                       direction = 1) +
  theme_bw() +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      size = 11,
      face = "bold",
      margin = ggplot2::margin(r = 6)
    ),
    strip.background = element_rect(fill = "grey90", colour = "black"),
    strip.text.x = element_text(size = 13, face = "bold"),
    axis.text.x = element_text(size = 11, colour = "black", angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10, colour = "black"),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right"
  )


##ggplot(imp_long,
      ## geom_tile(colour = "grey90", linewidth = 0.3) +
  #facet_grid(Family ~ Model, scales = "free_y", space = "free_y") +
  #scale_fill_viridis(option = "C",
                 #    name = "Scaled importance",
                 #    direction = 1) +
 # theme_bw() +
 # theme(
   # strip.text = element_text(size = 13, face = "bold"),
  #  axis.text.x = element_text(size = 11, colour = "black", angle = 45, hjust = 1),
  #  axis.text.y = element_text(size = 10, colour = "black"),
   # axis.title = element_blank(),
  #  panel.grid = element_blank(),
   # legend.position = "right"
 # )

