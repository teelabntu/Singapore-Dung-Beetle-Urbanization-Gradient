####### From Singapore’s forests to parks: impacts of urbanization on dung beetle communities in a tropical island city
####### Author: Xin Rui Ong
####### (3) Performing Statistical Analyses

# Description ----
## This script presents our statistical models for determining the impacts of urbanization and trap types on:
## -- Dung beetle taxonomic diversity: Generalised linear models and linear models
## -- Dung beetle community composition: Canonical correspondence analysis (CCA)
## Codes for creating plots of model predictions and CCA are presented at the bottom.

# Setup: Load packages ----
library(readxl)
library(tidyverse)
library(car)
library(ggeffects)
library(vegan)

# Read data ----
complete <- read_xlsx("data/site_survey_data.xlsx", sheet = "complete")
glimpse(complete)

# Perform Analyses ----
## (1) Total Abundance ----
abundance_model <- glm(abundance ~ trapType + deg_urban_pc + trapType:deg_urban_pc,
                       family = poisson, data = complete)
Anova(abundance_model, type = "2")
abundance_model$df.residual

## Extract model's predictions
abundance_model_predictions <- predict_response(abundance_model, terms = c("deg_urban_pc", "trapType"))

## (2) Species Richness ----
richness_model <- glm(richness ~ trapType + deg_urban_pc + trapType:deg_urban_pc,
                       family = poisson, data = complete)
Anova(richness_model, type = "2") # No significant interaction

richness_model_final <- glm(richness ~ trapType + deg_urban_pc,
                            family = poisson, data = complete)
Anova(richness_model_final, type = "2")
richness_model_final$df.residual

## Extract model's predictions
richness_model_final_predictions_trapType <- 
  predict_response(richness_model_final, terms = c("trapType"))
richness_model_final_predictions_deg_urban_pc <- 
  predict_response(richness_model_final, terms = c("deg_urban_pc"))

## (3) Shannon's Diversity ----
shannon_model <- lm(shannon ~ trapType + deg_urban_pc + trapType:deg_urban_pc,
                    data = complete)
Anova(shannon_model, type = "2") # No significant interaction

shannon_model_final <- lm(shannon ~ trapType + deg_urban_pc,
                          data = complete)
Anova(shannon_model_final, type = "2")

## Extract model's predictions
shannon_model_final_predictions <- 
  predict_response(shannon_model_final, terms = c("deg_urban_pc"))

## (4) Community Composition ----
species_traits <- read_xlsx("data/site_survey_data.xlsx", sheet = "species_traits")

# Extract community matrix selecting for species with total abundance > 5 (i.e. starts with N) and traps with total abundance > 0
db_community_data <- 
  complete %>% 
  mutate(abundance2 = select(., starts_with("N")) %>% rowSums()) %>%
  filter(abundance2 > 0)

# Extract site data
db_site_data <-
  db_community_data %>%
  select(siteTrap, trapType, deg_urban_pc)

# Extract final community matrix for CCA
db_cca_matrix <-
  db_community_data %>%
  select(starts_with("N", ignore.case = F))

# Run CCA
set.seed(123)
# As the sums of squares of main effects in a CCA are partitioned sequentially,
## we determined the significance of main effects by placing each term last in the CCA model
db_cca_trap <- cca(db_cca_matrix ~ db_site_data$deg_urban_pc + db_site_data$trapType, db_site_data)
db_cca_deg <- cca(db_cca_matrix ~ db_site_data$trapType + db_site_data$deg_urban_pc, db_site_data)

# Both trap type and the degree of urbanization are significant
anova(db_cca_deg, by = "term") 
anova(db_cca_trap, by = "term")

# Extract CCA site scores for plotting
db_cca_scores <- scores(db_cca_trap, scaling = 2)
db_cca_site_scores <- db_cca_scores$sites
db_cca_matrix2 <- cbind(db_site_data,db_cca_site_scores)

# Extract CCA species scores for plotting
db_cca_species_scores <- as.data.frame(db_cca_scores$species)
db_cca_species_scores_final<- cbind(db_cca_species_scores,
                                    species_traits) # Append species traits information

# Extract CCA biplot scores
db_cca_biplot <- as.data.frame(db_cca_scores$biplot)
db_cca_biplot <- slice(db_cca_biplot, 1:1)
db_cca_biplot$env <- c("Degree of Urbanisation")

# Plots ----
## (1) Total Abundance ----
abundance_plot <-
  ggplot() +
    geom_ribbon(data = abundance_model_predictions,
                aes(x = x,
                    ymin = conf.low,
                    ymax = conf.high,
                    fill = group), alpha = 0.3) +
    geom_line(data = abundance_model_predictions,
              aes(y = predicted,
                  x = x,
                  colour = group),
              linewidth = 1,
              show.legend = F) +
    geom_point(data = complete,
               aes(y = abundance,
                   x = deg_urban_pc,
                   colour = trapType)) +
    scale_color_manual(values = c("#F9B641FF",
                                  "#440154"),
                       labels = c("Dung-baited PFT",
                                  "Flight interception trap")) +
    scale_fill_manual(values = c("#F9B641FF",
                                 "#440154"),
                      labels = c("Dung-baited PFT",
                                 "Flight interception trap")) +
    labs(x="Degree of Urbanization", 
         y="Dung Beetle Abundance",
         fill = "Trap Type",
         colour = "Trap Type") +
    theme_minimal() +
    theme(legend.position = "none")
abundance_plot

## (2) Species Richness ----
richness_trapType_plot <-
  m2_plot_1 <- ggplot() +
  geom_point(data = richness_model_final_predictions_trapType,
             aes(x = x,
                 y = predicted,
                 colour = x),
             size = 2) +
  geom_errorbar(data = richness_model_final_predictions_trapType,
                aes(x = x,
                    ymin = conf.low,
                    ymax = conf.high,
                    colour = x),
                linewidth = 1,
                width = 0.3) +
  geom_jitter(data = complete,
              aes(y = richness,
                  x = trapType,
                  colour = trapType),
              alpha = 0.7,
              width = 0.25) +
  scale_color_manual(values = c("#F9B641FF",
                                "#440154")) +
  scale_fill_manual(values = c("#F9B641FF",
                               "#440154")) +
  scale_x_discrete(labels = c("Dung-baited PFT",
                              "Flight interception trap")) +
  labs(x="", 
       y="Dung Beetle Richness") +
  theme_minimal() +
  theme(legend.position = "none")
richness_trapType_plot

richness_deg_urban_plot <-
  ggplot() +
  geom_ribbon(data = richness_model_final_predictions_deg_urban_pc,
              aes(x = x,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = 0.3) +
  geom_line(data = richness_model_final_predictions_deg_urban_pc,
            aes(y = predicted,
                x = x),
            linewidth = 1,
            show.legend = F) +
  geom_jitter(data = complete,
              aes(y = richness,
                  x = deg_urban_pc),
              alpha = 0.7,
              width = 0.25) +
  labs(x="Degree of Urbanization", 
       y="Dung Beetle Richness") +
  theme_minimal() +
  theme(legend.position = "none")
richness_deg_urban_plot

## (3) Shannon's Diversity ----
shannon_plot <-
  ggplot() +
  geom_ribbon(data = shannon_model_final_predictions,
              aes(x = x,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = 0.3) +
  geom_line(data = shannon_model_final_predictions,
            aes(y = predicted,
                x = x),
            linewidth = 1,
            show.legend = F) +
  geom_jitter(data = complete,
              aes(y = shannon,
                  x = deg_urban_pc),
              alpha = 0.7,
              width = 0.25) +
  labs(x="Degree of Urbanization", 
       y="Dung Beetle Diversity") +
  theme_minimal() +
  theme(legend.position = "none")
shannon_plot

## (4) Community Composition ----
CCA_plot <-
  ggplot() + 
  stat_ellipse(data = db_cca_matrix2,
               aes(x = CCA1,
                   y = CCA2,
                   colour = trapType,
                   fill = trapType),
               alpha = 0.3,
               type = "norm",
               geom = "polygon") +
  #geom_text(data = db_cca_matrix2,
  #            aes(x = CCA1,
  #               y = CCA2,
  #              label = siteTrap),
  #      size = 2) +
  scale_color_manual(values = c("#F9B641FF",
                                "#440154"),
                     labels = c("Dung-baited PFT",
                                "Flight interception trap")) +
  scale_fill_manual(values = c("#F9B641FF",
                               "#440154"),
                    labels = c("Dung-baited PFT",
                               "Flight interception trap")) +
  geom_point(data = db_cca_species_scores_final,
             aes(x = CCA1,
                 y = CCA2,
                 shape = combined),
             size = 2) +
  ggrepel::geom_text_repel(data = db_cca_species_scores_final,
                           aes(x = CCA1,
                               y = CCA2,
                               label = name),
                           size = 2.5) +
  geom_segment(data = db_cca_biplot,
               aes(x = 0, y = 0,
                   xend = CCA1,
                   yend = CCA2),
               arrow = arrow(length = unit(0.25, "cm"))) +
  ggrepel::geom_text_repel(data = db_cca_biplot,
                           aes(x = CCA1,
                               y = CCA2,
                               label = env),
                           size = 3.5) +
  labs(colour = "Trap Type",
       fill = "Trap Type",
       shape = "Dung Beetle Functional Group") +
  theme_minimal()+
  theme(legend.position="bottom",
        legend.box="vertical")
CCA_plot