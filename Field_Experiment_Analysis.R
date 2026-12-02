# Purpose: Analyze the field experiment data on ant feeding preferences for different quinine treatments and species traits.

# Quining treatments:
# LQ - Low quinine treatment 
# HQ - High quinine treatment


# load libraries  -------------------------------------------------------------
library(tidyverse)
library(ggh4x) # for facet_wrap2
library(car)
library(lme4)
library(lmerTest)
library(ggsignif)
library(glmmTMB)
library(DHARMa)
library(emmeans)

citation()
citation("glmmTMB")
citation("DHARMa")
citation("emmeans")
citation("lme4")
citation("lmerTest")
citation("performance")
citation("car")

sessionInfo()

#------------------------------------------------------------------------------#
# Assign colors to different treatments and species traits for plotting.
# Plot colours - Okabe–Ito colour palette, which is designed to be distinguishable for people with common forms of colour vision deficiency.

# Control vs treatment colors:
col_T_vs_C <- c("#56B4E9", "#E69F00")

# Quinine treatment colors:
cols_Q <-  c("LQ" = "#0072B2", 
             "HQ" = "#CC79A7")

# Species traits colors:
col_sp_traits <- c("Invasive species" = "#F7DFCC", #  "#D55E00", 
                   "Pest species" = "gray", #"#0072B2", 
                   "Key species" = "#CCECE3")# "#009E73")

col_sp_traits_2 <- c("Invasive species" = "#D55E00", 
                   "Pest species" = "gray40", 
                   "Key species" =  "#009E73")


cols_Inv <- c("Non-invasive" = "#009E73",
              "Invasive" = "#D55E00")

cols_ecol_importance <- c("Key species" = "#009E73",
                            "Invasive / pests" = "red")


# 1) Data preprocessing -------------------------------------------------------------

Field_dat <- read_csv("data/Bittering agent acceptance_TFG.csv") %>% 
  rename(
    Treatment = "Low/high quinine treatment",
    Quinine = "Treatment_pair") %>% 
  # create short name for Species
  mutate(
    genus_short  = str_sub(word(Species, 1), 1, 3),
    species_part = word(Species, 2),
    Species_short =   paste0(genus_short, ".", str_sub(species_part, 1, 3)), # two words -> genus.xx
    .after=Species) %>% select(-genus_short, -species_part) %>% 
  #create unique feeder ID
  unite(Species_short,  Replicate, Quinine, Time_min, col = "feeder_id", remove = FALSE) %>% 
  mutate(
    Treatment_short = case_when(Treatment== "LQ" ~ "Treatment",
                                Treatment== "HQ" ~ "Treatment",
                                TRUE ~ Treatment),
    .after=Quinine)

Field_dat %>% 
  print(n=Inf)


## Species traits data ------

Sp_traits_dat <- Field_dat %>% 
  distinct(Species, Species_short) %>% 
  mutate(
    sp_traits = case_when(Species == "Linepithema humile"~ "Invasive species", 
                          Species == "Lasius neglectus" ~ "Invasive species",
                          Species == "Tapinoma darioi" ~ "Invasive species",
                          Species == "Lasius grandis" ~ "Pest species",
                          Species == "Crematogaster scutellaris" ~ "Pest species",
                          TRUE ~ "Key species")) %>% 
  mutate(
    invasive_status = case_when(Species == "Linepithema humile"~ "Invasive", 
                                Species == "Lasius neglectus" ~ "Invasive",
                                Species == "Tapinoma darioi" ~ "Invasive",
                                TRUE ~ "Non-invasive")) %>% 
  mutate(
    ecol_importance = case_when(Species == "Linepithema humile"~ "Invasive / pests", 
                                Species == "Lasius neglectus" ~ "Invasive / pests",
                                Species == "Tapinoma darioi" ~ "Invasive / pests",
                                Species == "Lasius grandis" ~ "Invasive / pests",
                                Species == "Crematogaster scutellaris" ~ "Invasive / pests",
                                TRUE ~ "Key species"))
 
Sp_traits_dat  
  
# write_csv(Sp_traits_dat, "data/Species_traits.csv")

## Long format for plotting ------
Field_dat_long <- Field_dat %>%
   mutate(
    across(
     c(Species_short, Replicate, Quinine, Treatment_short),
      factor),
    Replicate_ID = interaction(Species_short, factor(Replicate)),
    Pair_ID = interaction(Replicate_ID, Quinine),
    Tube_ID = interaction(Pair_ID, Treatment_short),
    Treatment_short = relevel(Treatment_short, ref = "Control")) %>% 
  mutate(Quinine = factor(Quinine, levels = c("LQ", "HQ"))) %>% 
  left_join(Sp_traits_dat %>% 
              select(-Species), by = "Species_short") %>%
  mutate(
    sp_traits = factor(sp_traits, levels = c("Invasive species", "Pest species", "Key species"))) %>% 
  arrange(sp_traits, Species) %>%
  mutate(Species = factor(Species, levels = unique(Species)))

Field_dat_long %>% 
  distinct(Species, Species_short, sp_traits, invasive_status) 

Field_dat_long %>% 
  filter(is.na(sp_traits))

## Wide format for binomial GLMM -----------------------------------------------------------

Field_dat_wide <- Field_dat_long %>% 
  group_by(feeder_id) %>%
  summarise(
    Species = first(Species),
    Species_short = first(Species_short),
    Replicate_ID = first(Replicate_ID),
    Pair_ID = first(Pair_ID),
    Quinine = first(Quinine),
    # Species_short_name = first(Species_short_name),
    Time_min = mean(Time_min),
    Control = Number_ants_feeding[Treatment_short == "Control"],
    Treatment = Number_ants_feeding[Treatment_short == "Treatment"],
    # calculate log response ratio (LRR) for each feeder pair
    # (not used in this analysis, but can be used for plotting)
    LRR = if_else(
      Control + Treatment == 0, NA_real_,
      log((Treatment + 1) / (Control + 1))), 
    .groups = "drop") %>% 
  # random effect   "Time_min :Pair_ID"
  mutate(Pair_ID_Time = interaction(Pair_ID, Time_min),
         .after = Pair_ID)

Field_dat_wide %>% 
  rename(
    Feeder_id = feeder_id) %>%
  select(-LRR) %>%
  write_csv("data/Field_experiment_data.csv")



# 2) Binomial GLMM  ----------------------------------------------------------------------
mod_Bin <- glmmTMB(
  cbind(Treatment, Control) ~ # response variable: T/(T+C) # weighted on the total number of ants feeding on both feeders (T+C)
  Species * Quinine * Time_min + 
  (1 | Replicate_ID) +
  (1 | Pair_ID),
    # (1 | Time_min :Pair_ID),  # potentially can be included to account for unmeasured changes in local conditions during the experiment
  family = binomial(link = "logit"),  # family = betabinomial(link = "logit"), 
  data = Field_dat_wide %>% 
    # filter out when bot control and treatment feeders have 0 ants feeding (i.e., no feeding at all)nd 
    filter(!(Control == 0 & Treatment == 0)))
           

# check time data
class(Field_dat_wide$Time_min)
class(model.frame(mod_Bin)$Time_min)

## 2.1) Assumptions -------------------------------------------------------

# conversion
glmmTMB::diagnose(mod_Bin)

sim_Bin <- simulateResiduals(mod_Bin, n = 1000)
plot(sim_Bin)

# check overdispersion
testDispersion(sim_Bin) 
testUniformity(sim_Bin)

# outliers
testOutliers(sim_Bin, type = 'bootstrap') # not serious problem: only 3 outliers among 557 observations, and the P-value is close to the significance threshold.

# check zero-inflation
testZeroInflation(sim_Bin) 


# model statistics
# R2
performance::r2_nakagawa(mod_Bin)
#Marginal R2	0.320	- Variation explained by fixed effects
#Conditional R2	0.97	- Variation explained by fixed and random effects together


## 2.2) Test fixed effects -----------------------------------------------------
Anova(mod_Bin, type = 3) 
drop1(mod_Bin, test = "Chisq")
#                         Df    AIC    LRT  Pr(>Chi)    
# <none>                      4178.7                     
# Species:Quinine:Time_min  9 4226.9 66.251 8.234e-11 ***





## 2.3) Marginal means | Predictions --------------------------------------


##  Does relative feeding preference differ between LQ and HQ 
# for each ant species at each time point?

Quinine_diff <- emmeans(
  mod_Bin,
  pairwise ~ Quinine | Species * Time_min,
  at = list(Time_min = c(30, 60, 90)),
  type = "response",
  adjust = "holm" # Holm is better than Tukey for arbitrary sets of statistical contrasts. Tukey is better for all pairwise comparisons
) %>%
  pluck("contrasts") %>%
  as.data.frame()%>%
  mutate(
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE           ~ ""
    ) )%>% 
  mutate(Time_min = as.numeric(as.character(Time_min)))


Quinine_diff


Quinine_diff %>% 
  write_csv("results/Quinine_Contrst_Time.Sp_GLMM_Fig1.csv")

### Predictions ----------------------------------------------------------------

# Estimate marginal means for each ant species at each time point and quinine concentration:
emm <- emmeans(
  mod_Bin,
  ~ Quinine | Species * Time_min,
  at = list(Time_min = c(30, 60, 90)))

emm

# Significance of marginal means for each ant species at each time point and quinine concentration:

Avoidance <- test(
  emm,
  null = 0, adjust = "holm") %>%
  as.data.frame() %>%
  mutate(
    Significance = if_else(
      p.value < 0.05,
      "Significant",
      "Non-significant"))

Avoidance

# Predicted probabilities of feeding on quinine for each ant species at each time point and quinine concentration:

Pred <- summary(
  emm,
  type = "response",
  infer = c(TRUE, FALSE)
) %>%
  as.data.frame() %>% 
  # merge with significance results
  left_join(
    Avoidance %>%
      select(Species, Quinine, Time_min,
             p.value, Significance),
    by = c("Species", "Quinine", "Time_min")
  ) %>% 
  # add traits and arrange species
  left_join(Sp_traits_dat, by = "Species") %>%
  mutate(
    sp_traits = factor(sp_traits, levels = c("Invasive species", "Pest species", "Key species"))) %>% 
  arrange(sp_traits, Species) %>%
  mutate(Species = factor(Species, levels = unique(Species))) 


Pred 

str(Pred)
write_csv(Pred, "data/Field_Predicted_probabilities.csv")


### Plot ----------------------

# check time data
class(Pred$Time_min)
class(Quinine_diff$Time_min)

strip_cols_Pred <- Pred %>%
      distinct(Species, sp_traits) %>%
  arrange(Species) %>%
  pull(sp_traits) %>%
  as.character() 

strip_cols_Pred <- unname(col_sp_traits[strip_cols_Pred])

strip_cols_Pred

Plot1 <- Pred %>%
   ggplot(
  aes(x = Time_min,
      y = prob,
      colour = Quinine,
      group = Quinine)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_errorbar(
    aes(ymin = asymp.LCL,
        ymax = asymp.UCL),
    width = 2,
    position = position_dodge(width = 3)
  ) +
  geom_point(
    aes(shape = Significance),
    size = 3,
    stroke = 1.2,
    position = position_dodge(width = 3)
  ) +
  geom_text(
    data = Quinine_diff,
    aes(x = Time_min,
        y = 0.93,
        label = signif),
    inherit.aes = FALSE,
    colour = "black",
    size = 9
  ) +
  facet_wrap2(~Species, ncol = 5, 
              strip = strip_themed(
                background_x = elem_list_rect(
                  fill = strip_cols_Pred, 
                  colour = "black"
                ),
                text_x = elem_list_text(
                  colour = "black",
                  face = "bold",
                  size = 12)
              )) +
 # facet_wrap(~ Species, ncol = 5) +
  scale_colour_manual(values = cols_Q) +
  scale_shape_manual(
    values = c("Significant" = 19,
               "Non-significant" = 1)
  ) +
  scale_x_continuous(
    breaks = c(30, 60, 90)
  ) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  labs(
    x = "Time after feeder deployment (min)",
    y = "Proportion of ants feeding on quinine",
    colour = "Quinine concentration",
    shape = "Difference from control",
    caption = "Significant differences between LQ and HQ: * P < 0.05; ** P < 0.01"
      ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    axis.text = element_text(size = 9, color = "black"),
    strip.text = element_text(face = "bold"),
    plot.caption = element_text(
      hjust = 0.5,
      size = 9,
      colour = "black"
    )
  ) +
  # dummy points for getting legend for species traits
  geom_point( aes(fill = sp_traits),
              shape = 22, size = 0, alpha = 0, color="black") +
  scale_fill_manual(
    name = "Species traits",
    values = col_sp_traits) +
  guides(fill = guide_legend(
    override.aes = list(
      size = 5, alpha = 1))) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(size = 12, color = "black", face = "bold"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 12, color = "black", face = "bold"),
    plot.title = element_text(face = "bold")
  )

 

  
Plot1

## 2.4) Extract results -----------------------------------------

Table_GLMM <- drop1(mod_Bin, test = "Chisq") %>%
  as.data.frame() %>%
  rownames_to_column("Predictor") %>%
  filter(Predictor != "<none>") %>%
  rename(
    Chi2 = LRT,
    p.value = `Pr(>Chi)`
  )

Table_GLMM%>%
  write_csv("results/Table_GLMM.csv")


# 3) Time Averaged  ------------------------------------------------------------
## -> marginalising the model predictions over time

Quinine_diff_2.1 <- emmeans(
  mod_Bin,
  pairwise ~ Quinine | Species, # now time in its mean -> at 60 min
  at = list(Time_min = c(30, 60, 90)),
  type = "response",
  adjust = "holm"
) %>%
  pluck("contrasts") %>%
  as.data.frame()%>%
  mutate(
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE           ~ ""
    )
  )


Quinine_diff_2.1


## Predictions ----------------------------------------------------------------

# Estimate marginal means for each ant species at each time point and quinine concentration:
emm_2.1 <- emmeans(
  mod_Bin,
  ~ Quinine | Species,
  at = list(Time_min = c(30, 60, 90))
)



# Significance of marginal means for each ant species at each time point and quinine concentration:
Avoidance_2.1 <- test(
  emm_2.1,
  null = 0,
  adjust = "holm"
) %>%
  as.data.frame() %>%
  mutate(
    Significance = if_else(
      p.value < 0.05,
      "Significant",
      "Non-significant"
    )
  )

# Predicted probabilities of feeding on quinine for each ant species at each time point and quinine concentration:
Pred_2.1 <- summary(
  emm_2.1,
  type = "response",
  infer = c(TRUE, FALSE)
) %>%
  as.data.frame() %>% 
  # merge with significance results
  left_join(
    Avoidance_2.1 %>%
      select(Species, Quinine,
             p.value, Significance),
    by = c("Species", "Quinine")
  )


Pred_2.1

range(Pred_2.1$prob)
Pred_2.1 %>% 
  select(Species, Quinine, prob) %>%
  mutate(prob=round(prob, 3))

Plot2.1 <- ggplot(
  Pred_2.1,
  aes(x = Species,
      y = prob,
      colour = Quinine,
      group = Quinine)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbar(
    aes(ymin = asymp.LCL,
        ymax = asymp.UCL),
    width = 0.15,
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    aes(shape = Significance),
    size = 3,
    stroke = 1.2,
    position = position_dodge(width = 0.5)
  ) +
  #  geom_text(
  #    data = Quinine_diff,
  #    aes(x = Time_min,
  #        y = 0.97,
  #        label = signif),
  #    inherit.aes = FALSE,
  #    colour = "black",
  #    size = 4
  #  ) +
  #  facet_wrap(~ Species, ncol = 5) +
  scale_colour_manual(values = cols_Q) +
  scale_shape_manual(
    values = c("Significant" = 19,
               "Non-significant" = 1)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  labs(
    x = " ",
    y = "Proportion of ants feeding on quinine",
    colour = "Quinine concentration",
    shape = "Difference from control"
  ) +
  theme_bw() +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 25, hjust = 1, size = 11, color = "black"),
    axis.text.y = element_text(color = "black"),
    strip.text = element_text(face = "bold")
  ) 



Plot2.1




# 4) Metaanalysis -------------------------------

Predicted_probabilities <- read_csv("data/Field_Predicted_probabilities.csv") %>% 
 mutate(model_weight = 1 / SE^2, # to assign greater weight to more precisely estimated probabilities
         model_weight_scaled = model_weight / mean(model_weight)) %>% # rescale the weights so that their mean equals 1
  mutate(sp_traits = factor(sp_traits, 
                            levels = c("Invasive species", 
                                       "Pest species", 
                                       "Key species")))

Predicted_probabilities %>% 
  distinct(Species, ecol_importance, invasive_status)


## 4.1) Model 1 (Invasive/Non-invasive)  -----------------------------
# to test whether invasive species have different feeding preferences than native species

lmm_invas <- lmer(
  prob ~ invasive_status + Quinine +  Time_min +
    (1 | Species), # accounts for the interspecific variation that invasion status does not explain
  data = Predicted_probabilities,
  weights = model_weight_scaled) # to assign greater weight to more precisely estimated probabilities

# assumptions

plot(lmm_invas)
# quantile-quantile plot of residuals:
qqnorm(residuals(lmm_invas))
qqline(residuals(lmm_invas))

# test random effects:
ranova(lmm_invas)

# How much residual variation is associated with species identity?
## Between-species variance:
VarCorr(lmm_invas)
# Species  (Intercept) 0.154274  # Between species (unexplained by fixed effects)
# Residual             0.073671  # Residual (within species)
0.154274/0.073671 # The between-species variance is approximately 2 times larger than the remaining within-species variance

## Intra-class correlation coefficient (ICC)
performance::icc(lmm_invas)
# 81.4% of the unexplained variance is associated with differences among species, after accounting for invasive status, Quinine concentration, and time since feeder deployment.
# strong within-species dependence

# R2
performance::r2_nakagawa(lmm_invas)
#Marginal R2	0.320	- Variation explained by fixed effects
#Conditional R2	0.874	- Variation explained by fixed and random effects together

# Effects of invasion status:
anova(lmm_invas, type = 2, ddf = "Satterthwaite") # (to account for small sample size)
drop1(lmm_invas, test = "F") 
# Sum Sq  Mean Sq NumDF  DenDF F value    Pr(>F)    
# invasive_status 0.026308 0.026308     1  8.028  4.8473 0.0587249 .  
# Quinine         0.067887 0.067887     1 48.102 12.5082 0.0009084 ***
#  Time_min        0.001867 0.001867     1 48.179  0.3441 0.5602327    


# Compare with estimated marginal means:
emm_Inv_Noninv <- emmeans(lmm_invas,
  pairwise ~ invasive_status, 
  lmer.df = "satterthwaite", # default: Kenward–Roger test
  adjust = "Tukey") %>%  # Tukey Specifically designed for all pairwise comparisons among groups
  pluck("contrasts") %>%
  as.data.frame()

emm_Inv_Noninv

### Plots: -------------


#### Effect of invasion status --------------

Pred_Inv_Noninv <- emmeans(
  lmm_invas,
  ~ invasive_status
) %>%
  as.data.frame()

Plot_A <- ggplot(
  Pred_Inv_Noninv,
  aes(x = invasive_status,
      y = emmean,
      colour = invasive_status)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbar(
    aes(ymin = lower.CL,
        ymax = upper.CL),
    width = 0.1
  ) +
  geom_point(size = 4) +
  scale_colour_manual(
    values = cols_Inv
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Invasion status",
    y = "Proportion of ants feeding on quinine"
  ) +
  theme_bw() +
  theme(legend.position = "none")


Plot_A


Plot_B <- Predicted_probabilities %>% 
  ggplot(
    aes(x = invasive_status,
        y = prob,
        colour = invasive_status)
  ) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.1, alpha = 0.5) +
  scale_colour_manual(
    values = cols_Inv
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Invasive traits",
    y = "Proportion of ants feeding on quinine"
  ) +
  theme_bw() +
  theme(legend.position = "none")

Plot_B


Plot_combined <- ggplot(
  Predicted_probabilities,
  aes(x = invasive_status,
      y = prob,
      colour = invasive_status)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  
  # Boxplots of species-specific predictions
  geom_boxplot(
    notch = TRUE,
    outlier.shape = NA,
    alpha = 0.3,
    width = 0.4
  ) +
  
  # Individual predicted probabilities
  geom_point(
    position = position_jitter(width = 0.1, height = 0, seed = 123),
    alpha = 0.5, size = 2) +
  
  # Model-estimated confidence intervals
  geom_errorbar(
    data = Pred_Inv_Noninv,
    aes(x = invasive_status,
        ymin = lower.CL,
        ymax = upper.CL),
    inherit.aes = FALSE,
    width = 0.1,
    linewidth = 0.8,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  # Model-estimated marginal means
  geom_point(
    data = Pred_Inv_Noninv,
    aes(x = invasive_status,
        y = emmean),
    inherit.aes = FALSE,
    size = 4,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  scale_colour_manual(
    values = cols_Inv
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(
    x = "Invasive traits",
    y = "Proportion of ants feeding on quinine",
    caption = "Black points and error bars: estimated marginal means and 95% CI"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10, colour = "black", face = "bold"),
    legend.position = "none",
    plot.caption = element_text(
      hjust = 0.5,
      size = 9))

Plot_combined


library(ggsignif)

Plot_combined +
  geom_signif(
    aes(x = invasive_status, y = prob,
        group = invasive_status),
    xmin = 1.3,
    xmax = 2.3,
    y_position = 0.85,
    annotations = paste0("P = ", round(emm_Inv_Noninv$p.value, 3)),
    tip_length = 0.15,
    textsize = 4.5,
    colour = "black",
    inherit.aes = FALSE
  )


## 4.2) Model 2 (3 groups: Invasive, Pests, Key)  -----------------------------
# to test whether invasive species have different feeding preferences than native species

names(Predicted_probabilities)

lmm_Inv_Pest_Key <- lmer(
  prob ~  sp_traits *  Time_min +  Quinine +
    (1 | Species), # accounts for the interspecific variation that invasion status does not explain
  data = Predicted_probabilities,
  weights = model_weight_scaled) # to assign greater weight to more precisely estimated probabilities

# assumptions

plot(lmm_Inv_Pest_Key)
# quantile-quantile plot of residuals:
qqnorm(residuals(lmm_Inv_Pest_Key))
qqline(residuals(lmm_Inv_Pest_Key))

# test random effects:
ranova(lmm_Inv_Pest_Key)
# model with random effect of species is significantly better than model without random effect of species (P < 0.001)

# How much residual variation is associated with species identity?
## Between-species variance:
VarCorr(lmm_Inv_Pest_Key)
# Species  (Intercept) 0.122987  # Between species (unexplained by fixed effects)
# Residual             0.067286  # Residual (within species)
0.122987/0.067286 # The between-species variance is approximately 1.8 times larger than the remaining within-species variance

## Intra-class correlation coefficient (ICC)
performance::icc(lmm_Inv_Pest_Key)
# 77.5% of the unexplained variance is associated with differences among species, after accounting for invasive status, Quinine concentration, and time since feeder deployment.
# strong within-species dependence

# R2
performance::r2_nakagawa(lmm_Inv_Pest_Key)
#Marginal R2	0.543	- Variation explained by fixed effects
#Conditional R2	0.895	- Variation explained by fixed and random effects together

# Effects of invasion status:
anova(lmm_Inv_Pest_Key, type = 2, ddf = "Satterthwaite") # (to account for small sample size)
drop1(lmm_Inv_Pest_Key, test = "F") 
# Sum Sq  Mean Sq NumDF  DenDF F value    Pr(>F)    
# Quinine            0.061351 0.061351     1 46.142 13.5509 0.0006065 ***
#  sp_traits:Time_min 0.054110 0.027055     2 46.015  5.9758 0.0049301 ** 


# OR
Anova(lmm_Inv_Pest_Key, type = 2, 
      test.statistic = "F") # Kenward–Roger test (to account for small sample size)

# Compare with estimated marginal means:

emm_Inv_Pest_Key <-emmeans(lmm_Inv_Pest_Key,
                           pairwise ~ sp_traits,
                           lmer.df = "satterthwaite",
                           adjust = "Tukey") %>% # Tukey Specifically designed for all pairwise comparisons among groups
  pluck("contrasts") %>%
  as.data.frame()%>%
  mutate(
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE           ~ ""
    ) )

emm_Inv_Pest_Key


### Plots -------------

col_sp_traits_2

Pred_Inv_Pest_Key <- emmeans(
  lmm_Inv_Pest_Key,
  ~ sp_traits
) %>%
  as.data.frame()

Pred_Inv_Pest_Key


Plot_combined_2 <- ggplot(
  Predicted_probabilities,
  aes(x = sp_traits,
      y = prob,
      colour = sp_traits)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  
  # Boxplots of species-specific predictions
  geom_boxplot(
    notch = F,
    outlier.shape = NA,
    alpha = 0.3,
    width = 0.4
  ) +
  
  # Individual predicted probabilities
  geom_point(
    position = position_jitter(width = 0.1, height = 0, seed = 123),
    alpha = 0.5, size = 2) +
  
  # Model-estimated confidence intervals
  geom_errorbar(
    data = Pred_Inv_Pest_Key,
    aes(x = sp_traits,
        ymin = lower.CL,
        ymax = upper.CL),
    inherit.aes = FALSE,
    width = 0.1,
    linewidth = 0.8,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  # Model-estimated marginal means
  geom_point(
    data = Pred_Inv_Pest_Key,
    aes(x = sp_traits,
        y = emmean),
    inherit.aes = FALSE,
    size = 4,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  scale_colour_manual(
    values = col_sp_traits_2
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(
    x = "",
    y = "Proportion of ants feeding on quinine",
    caption = "Black points and error bars: estimated marginal means and 95% CI"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10, colour = "black", face = "bold"),
    legend.position = "none",
    plot.caption = element_text(
      hjust = 0.5,
      size = 9))

Plot_combined_2


library(ggsignif)

Plot_combined_2 +
  geom_signif(
    aes(x = sp_traits, y = prob,
        group = sp_traits),
    xmin = c(1.3, 1.3, 2.3),
    xmax = c(2.3, 3.3, 3.3),
    y_position = c(0.80, 1.05, 0.89),
    annotations = paste0(
      "P = ", round(emm_Inv_Pest_Key$p.value, 2),
      "", emm_Inv_Pest_Key$signif
    ),
    tip_length = 0.05,
    textsize = 3.8,
    colour = "black",
    inherit.aes = FALSE
  ) +
  coord_cartesian(ylim = c(0, 1.15))



#### Plot for supplementary (interaction with time) --------


emm_Inv_Pest_Key_2 <-emmeans(lmm_Inv_Pest_Key,
                           pairwise ~ sp_traits | Time_min,
                           at = list(Time_min = c(30, 60, 90)),
                           type = "response",
                           adjust = "holm" # Holm is better than Tukey for arbitrary sets of statistical contrasts. Tukey is better for all pairwise comparisons
                           ) %>%
  pluck("contrasts") %>%
  as.data.frame()%>%
  mutate(
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE           ~ ""
    ) )%>% 
  mutate(Time_min = as.numeric(as.character(Time_min)))

emm_Inv_Pest_Key_2

# Predicted  
Pred_Inv_Pest_Key_2 <- summary(
  emmeans(
    lmm_Inv_Pest_Key,
    ~ sp_traits | Time_min,
    at = list(Time_min = c(30, 60, 90))),
  type = "response",
  infer = c(TRUE, FALSE)
) %>%
  as.data.frame() 


Pred_Inv_Pest_Key_2


Plot_combined_3 <- ggplot(
  Predicted_probabilities,
  aes(x = sp_traits,
      y = prob,
      colour = sp_traits)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  
  # Boxplots of species-specific predictions
  geom_boxplot(
    notch = F,
    outlier.shape = NA,
    alpha = 0.3,
    width = 0.4
  ) +
  
  # Individual predicted probabilities
  geom_point(
    position = position_jitter(width = 0.1, height = 0, seed = 123),
    alpha = 0.5, size = 2) +
  
  # Model-estimated confidence intervals
  geom_errorbar(
    data = Pred_Inv_Pest_Key_2,
    aes(x = sp_traits,
        ymin = lower.CL,
        ymax = upper.CL),
    inherit.aes = FALSE,
    width = 0.1,
    linewidth = 0.8,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  # Model-estimated marginal means
  geom_point(
    data = Pred_Inv_Pest_Key_2,
    aes(x = sp_traits,
        y = emmean),
    inherit.aes = FALSE,
    size = 4,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  scale_colour_manual(
    values = col_sp_traits_2
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(
    x = "",
    y = "Proportion of ants feeding on quinine",
    caption = "Black points and error bars: estimated marginal means and 95% CI"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10, colour = "black", face = "bold"),
    legend.position = "none",
    plot.caption = element_text(
      hjust = 0.5,
      size = 9)) +
  facet_wrap( ~Time_min,
    nrow = 1,
    labeller = labeller(
      Time_min = function(x) paste(x, "min after feeder deployment")))

Plot_combined_3


group_levels <- levels(Predicted_probabilities$sp_traits)

Signif_dat <- emm_Inv_Pest_Key_2 %>%
  separate_wider_delim(
    contrast,
    delim = " - ",
    names = c("group1", "group2"),
    cols_remove = FALSE
  ) %>%
  mutate(
    xmin = match(group1, group_levels) + 0.3,
    xmax = match(group2, group_levels) + 0.3,
    y_position = 0.80 + (xmax - xmin - 1) * 0.25 +
      (xmin - 1.3) * 0.09,
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""),
    label = paste0("P = ", round(p.value, 2), "", signif))


Plot_combined_3 +
  # Horizontal bracket lines
  geom_segment(
    data = Signif_dat,
    aes(x = xmin, xend = xmax,
        y = y_position, yend = y_position),
    inherit.aes = FALSE
  ) +
  # Left vertical bracket lines
  geom_segment(
    data = Signif_dat,
    aes(x = xmin, xend = xmin,
        y = y_position - 0.06,
        yend = y_position),
    inherit.aes = FALSE
  ) +
  # Right vertical bracket lines
  geom_segment(
    data = Signif_dat,
    aes(x = xmax, xend = xmax,
        y = y_position - 0.06,
        yend = y_position),
    inherit.aes = FALSE
  ) +
  # P-values and significance stars
  geom_text(
    data = Signif_dat,
    aes(x = (xmin + xmax) / 2, 
        y = y_position + 0.02,
        label = label),
    vjust = 0, size = 3.8, colour = "black",
    inherit.aes = FALSE) +
  coord_cartesian(ylim = c(0, 1.15))





## 4.3) Model 3 (Key sp vs. Inv+pests)  -----------------------------
# to test whether invasive species have different feeding preferences than native species
names(Predicted_probabilities)

lmm_invas_3 <- lmer(
  prob ~ ecol_importance + Quinine +  Time_min +
    (1 | Species), # accounts for the interspecific variation that invasion status does not explain
  data = Predicted_probabilities,
  weights = model_weight_scaled) # to assign greater weight to more precisely estimated probabilities

# assumptions

plot(lmm_invas_3)
# quantile-quantile plot of residuals:
qqnorm(residuals(lmm_invas_3))
qqline(residuals(lmm_invas_3))

# test random effects:
ranova(lmm_invas_3)

# How much residual variation is associated with species identity?
## Between-species variance:
VarCorr(lmm_invas_3)
# Species  (Intercept)  0.120110  # Between species (unexplained by fixed effects)
# Residual             0.073682  # Residual (within species)
0.120110/0.073682 # The between-species variance is approximately 1.6 times larger than the remaining within-species variance

## Intra-class correlation coefficient (ICC)
performance::icc(lmm_invas_3)
# 72.7% of the unexplained variance is associated with differences among species, after accounting for invasive status, Quinine concentration, and time since feeder deployment.
# strong within-species dependence

# R2
performance::r2_nakagawa(lmm_invas_3)
#Marginal R2	0.517	- Variation explained by fixed effects
#Conditional R2	 0.868	- Variation explained by fixed and random effects together

# Effects of invasion status:
anova(lmm_invas_3, type = 2, ddf = "Satterthwaite") # (to account for small sample size)
drop1(lmm_invas_3, test = "F") 
#                   Sum Sq  Mean Sq NumDF  DenDF F value    Pr(>F)    
# ecol_importance 0.068146 0.068146     1  7.847 12.5519 0.0078285 ** 
#  Quinine         0.067772 0.067772     1 48.267 12.4832 0.0009159 ***
#  Time_min        0.001676 0.001676     1 48.268  0.3087 0.5810385 

# OR
Anova(lmm_invas_3, type = 2, 
      test.statistic = "F") # Kenward–Roger test (to account for small sample size)

Anova(lmm_invas_3, type = 2) # Type II Wald Chi-2 test - relies on an asymptotic approximation, which is more appropriate for large samples.

# Compare with estimated marginal means:

emm_Key_OherSp <- emmeans(lmm_invas_3,
                          pairwise ~ ecol_importance, 
                          lmer.df = "satterthwaite", # default: Kenward–Roger test
                          adjust = "Tukey") %>%  # Tukey Specifically designed for all pairwise comparisons among groups
  pluck("contrasts") %>%
  as.data.frame() %>% 
  mutate(
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""),
    label = paste0("P = ", round(p.value, 3), "", signif))

emm_Key_OherSp

### Plots: -------------

Pred_Key_OherSp <- emmeans(
  lmm_invas_3,
  ~ ecol_importance
) %>%
  as.data.frame()

Plot_combined_4 <- ggplot(
  Predicted_probabilities,
  aes(x = ecol_importance,
      y = prob,
      colour = ecol_importance)
) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  
  # Boxplots of species-specific predictions
  geom_boxplot(
    notch = TRUE,
    outlier.shape = NA,
    alpha = 0.3,
    width = 0.4
  ) +
  
  # Individual predicted probabilities
  geom_point(
    position = position_jitter(width = 0.1, height = 0, seed = 123),
    alpha = 0.5, size = 2) +
  
  # Model-estimated confidence intervals
  geom_errorbar(
    data = Pred_Key_OherSp,
    aes(x = ecol_importance,
        ymin = lower.CL,
        ymax = upper.CL),
    inherit.aes = FALSE,
    width = 0.1,
    linewidth = 0.8,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  # Model-estimated marginal means
  geom_point(
    data = Pred_Key_OherSp,
    aes(x = ecol_importance,
        y = emmean),
    inherit.aes = FALSE,
    size = 4,
    colour = "black",
    position = position_nudge(x = 0.3)
  ) +
  
  scale_colour_manual(
    values = cols_ecol_importance
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(
    x = "",
    y = "Proportion of ants feeding on quinine",
    caption = "Black points and error bars: estimated marginal means and 95% CI"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 10, colour = "black", face = "bold"),
    legend.position = "none",
    plot.caption = element_text(
      hjust = 0.5,
      size = 9))

Plot_combined_4



Plot_combined_4 +
  geom_signif(
    aes(x = ecol_importance, y = prob,
        group = ecol_importance),
    xmin = 1.3,
    xmax = 2.3,
    y_position = 0.85,
    annotations =  emm_Key_OherSp$label,
    tip_length = 0.15,
    textsize = 4,
    colour = "black",
    inherit.aes = FALSE
  )



## 4.4) Extract results -----------------------------------------

extract_LMM <- function(model, model_name) {
  
  anova(model, type = 2, ddf = "Satterthwaite") %>%
    as.data.frame() %>%
    rownames_to_column("Predictor") %>%
    mutate(Model = model_name, .before = 1) %>%
    rename(
      F_value = `F value`,
      p.value = `Pr(>F)`
    ) %>%
    select(Model, Predictor, NumDF, DenDF,
           F_value, p.value)
}


Table_LMM <- bind_rows(
  extract_LMM(lmm_invas, "Invasion status"),
  extract_LMM(lmm_Inv_Pest_Key, "Species group"),
  extract_LMM(lmm_invas_3, "Ecological importance")
)

Table_LMM %>% 
  mutate(
    p.value = round(p.value, 4),
    F_value = round(F_value, 2),
    DenDF = round(DenDF, 2)) %>%
  write_csv("results/Table_LMM.csv")

# Supplementary ----------------------------------------------------------
# S.1. Data exploration -----------------------------------------------------------------

strip_cols <- Field_dat_long %>%
  distinct(Species, sp_traits) %>%
  arrange(Species) %>%
  pull(sp_traits) %>%
  as.character() 

strip_cols <- unname(col_sp_traits[strip_cols])



## 30 min after feeder deployment -----
Field_dat_long %>% 
  filter(Time_min == 30) %>% 
  ggplot(aes(x=Quinine, y=Number_ants_feeding,  fill = Treatment_short)) +
  geom_boxplot(outliers = F) +
  geom_point(pch=21,
             position = position_jitterdodge(jitter.width = 0.2,
                                             dodge.width = 0.75),
             alpha = 0.5, size=1) +
  facet_wrap2(~Species, nrow = 2, scales = "free_y",
              strip = strip_themed(
                background_x = elem_list_rect(
                  fill = strip_cols, 
                  colour = "black"
                ),
                text_x = elem_list_text(
                  colour = "black",
                  face = "bold")
              )) +
  theme_bw() +
  scale_fill_manual(values = col_T_vs_C) +
  labs(x = "Quinine treatment", y = "Number of ants feeding",
       fill = "Control vs treatment", title = "30 min after feeder deployment") +
  geom_point( aes(color = sp_traits),
              shape = 15, size = 0, alpha = 0) +
  scale_color_manual(
    name = "Species traits",
    values = col_sp_traits) +
  guides(color = guide_legend(
    override.aes = list(
      size = 5, alpha = 1))) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(size = 12, color = "black", face = "bold"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 12, color = "black", face = "bold"),
    plot.title = element_text(face = "bold")
  )

## 60 min after feeder deployment -----
Field_dat_long %>% 
  filter(Time_min == 60) %>% 
  ggplot(aes(x=Quinine, y=Number_ants_feeding,  fill = Treatment_short)) +
  geom_boxplot(outliers = F) +
  geom_point(pch=21,
             position = position_jitterdodge(jitter.width = 0.2,
                                             dodge.width = 0.75),
             alpha = 0.5, size=1) +
  facet_wrap2(~Species, nrow = 2, scales = "free_y",
              strip = strip_themed(
                background_x = elem_list_rect(
                  fill = strip_cols, 
                  colour = "black"
                ),
                text_x = elem_list_text(
                  colour = "black",
                  face = "bold")
              )) +
  theme_bw() +
  scale_fill_manual(values = col_T_vs_C) +
  labs(x = "Quinine treatment", y = "Number of ants feeding",
       fill = "Control vs treatment", title = "60 min after feeder deployment") +
  geom_point( aes(color = sp_traits),
              shape = 15, size = 0, alpha = 0) +
  scale_color_manual(
    name = "Species traits",
    values = col_sp_traits) +
  guides(color = guide_legend(
    override.aes = list(
      size = 5, alpha = 1))) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(size = 12, color = "black", face = "bold"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 12, color = "black", face = "bold"),
    plot.title = element_text(face = "bold")
  )


## 90 min after feeder deployment ----------
Field_dat_long %>% 
  filter(Time_min == 90) %>% 
  ggplot(aes(x=Quinine, y=Number_ants_feeding,  fill = Treatment_short)) +
  geom_boxplot(outliers = F) +
  geom_point(pch=21,
             position = position_jitterdodge(jitter.width = 0.2,
                                             dodge.width = 0.75),
             alpha = 0.5, size=1) +
  facet_wrap2(~Species, nrow = 2, scales = "free_y",
              strip = strip_themed(
                background_x = elem_list_rect(
                  fill = strip_cols, 
                  colour = "black"
                ),
                text_x = elem_list_text(
                  colour = "black",
                  face = "bold")
              )) +
  theme_bw() +
  scale_fill_manual(values = col_T_vs_C) +
  labs(x = "Quinine treatment", y = "Number of ants feeding",
       fill = "Control vs treatment", title = "90 min after feeder deployment") +
  geom_point( aes(color = sp_traits),
              shape = 15, size = 0, alpha = 0) +
  scale_color_manual(
    name = "Species traits",
    values = col_sp_traits) +
  guides(color = guide_legend(
    override.aes = list(
      size = 5, alpha = 1))) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(size = 12, color = "black", face = "bold"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 12, color = "black", face = "bold"),
    plot.title = element_text(face = "bold")
  )

# S.2. Test whether temporal trends differ between LQ and HQ  -----------------

emtrends(
  mod_Bin,
  pairwise ~ Quinine | Species,
  var = "Time_min",
  adjust = "holm"
)


# Test whether ants avoid quinine
emm <- emmeans(
  mod_Bin,
  ~ Species * Quinine * Time_min,
  at = list(Time_min = c(30, 60, 90))
)

test(
  emm,
  null = 0,
  type = "response",
  adjust = "holm"
)



#--------------------------------------------------------------------------#

# Figure S2. Temporal trends in relative feeding preference  ------------

# Extract temporal slopes:

Trends <- emtrends(
  mod_Bin,
  ~ Species * Quinine,
  var = "Time_min"
) %>%
  summary(infer = TRUE, adjust = "none") %>%
  as.data.frame() %>%
  mutate(
    p_adj = p.adjust(p.value, method = "holm"),
    Significance = if_else(
      p_adj < 0.05,
      "Significant",
      "Non-significant"
    )
  )

# Plot temporal slopes

Plot.S2a <- ggplot(
  Trends,
  aes(x = Species,
      y = Time_min.trend,
      colour = Quinine,
      group = Quinine)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbar(
    aes(ymin = asymp.LCL,
        ymax = asymp.UCL),
    width = 0.2,
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    aes(shape = Significance),
    size = 3,
    stroke = 1.2,
    position = position_dodge(width = 0.5)
  ) +
  scale_colour_manual(values = cols_Q) +
  scale_shape_manual(
    values = c("Significant" = 19,
               "Non-significant" = 1)
  ) +
  coord_flip() +
  labs(
    x = "Ant species",
    y = "Temporal slope", #  (logit scale per min)
    colour = "Quinine concentration",
    shape = NULL
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(colour = "black", face = "bold", size = 10),
    legend.position = "bottom"
  )

Plot.S2a



# Figure S3: Compare temporal slopes  ------------------------

# Compare temporal slopes
Trends_diff <- emtrends(
  mod_Bin,
  ~ Quinine | Species,
  var = "Time_min"
) %>%
  contrast(method = "revpairwise") %>%
  summary(infer = TRUE, adjust = "none") %>%
  as.data.frame() %>%
  mutate(
    p_adj = p.adjust(p.value, method = "holm"),
    Significance = if_else(
      p_adj < 0.05,
      "Significant",
      "Non-significant"
    )
  )

unique(Trends_diff$contrast)

# Plot differences in temporal slopes


Plot.S2b <- ggplot(
  Trends_diff,
  aes(x = Species,
      y = estimate)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbar(
    aes(ymin = asymp.LCL,
        ymax = asymp.UCL),
    width = 0.2
  ) +
  geom_point(
    aes(shape = Significance),
    size = 3,
    stroke = 1.2
  ) +
  scale_shape_manual(
    values = c("Significant" = 19,
               "Non-significant" = 1)
  ) +
  coord_flip() +
  labs(
    x = "Ant species",
    y = "Difference in temporal slopes (HQ - LQ)",
    shape = NULL
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(colour = "black", face = "bold", size = 10),
    legend.position = "bottom"
  )

Plot.S2b


library(patchwork)


Plot.S2a <- Plot.S2a + labs(title = "A") + 
  scale_x_discrete(limits = rev)

Plot.S2b <- Plot.S2b + labs(title = "B")+ 
  scale_x_discrete(limits = rev)

Plot.S2a + Plot.S2b +
  plot_layout(
    ncol = 2,
    axes = "collect_y",
    axis_titles = "collect_y",
    guides = "collect") &
  theme(
    legend.position = "right",
    plot.title.position = "panel",
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0))& guides(
        shape = guide_legend(
          override.aes = list(colour = "gray50")))


