####### From Singapore’s forests to parks: impacts of urbanization on dung beetle communities in a tropical island city
####### Author: Xin Rui Ong
####### (2) Plotting species accumulation curves and calculating taxonomic metrics and beta diversity

# Description ----
## This script is for plotting species accummulation curves for each trap type (DBPT & FIT) and each site. 
## 3 taxonomic metrics are calculated for each trap: (1) total abundance, (2) species richness, (3) Shannon’s diversity
## Note: We amalgamated the data from the 3 DBPTs in each site, resulting in a total of 11 FITs and 12 DBPTs (amalgamated) analysed.
## Beta diversity (i.e. nestedness and turnover) was determined after combining the data from the DBPTs and FITs in each site.

# Setup: Load packages ----
library(readxl)
library(tidyverse)
library(iNEXT)
library(vegan)
library(betapart)

# Read dung beetle community survey data ----
survey_data <- read_xlsx("data/site_survey_data.xlsx", sheet = "survey")
glimpse(survey_data)

# (A) Species Accumulation Curves ----
### By Trap Type ----
sac_data <- 
  survey_data %>% 
  select(trapType| starts_with(c("N", "X"), ignore.case = FALSE))

# Create separate matrices for trap type
sac_matrix <- sac_data %>% 
  pivot_longer(!trapType, names_to = "species", values_to = "abundance") %>%
  group_by(trapType, species) %>%
  summarise(total = sum(abundance)) %>%
  pivot_wider(names_from = trapType, values_from = total, values_fill = 0) %>%
  column_to_rownames(var = "species")

# Run SAC
db_SAC <- iNEXT(sac_matrix, datatype = "abundance", q = 0, nboot = 999)
db_SAC_richness <- fortify(db_SAC, type=1)

db_SAC_richness2 <- 
  db_SAC_richness %>%
    group_by(Assemblage) %>%
    mutate(label = if_else(x == max(x), as.character(Assemblage), NA_character_)) %>%
    mutate(label2 = case_when(label == "FIT48" ~ "Flight interception trap",
                              label == "DPFT" ~"Dung-baited PFT"))

# View sampling coverage
db_sc <- db_SAC$iNextEst$size_based 
db_sc %>% filter(Method == "Observed")

# Plot SAC
db_sac_richness_plot <- 
    db_SAC_richness2 %>%  
    ggplot(aes(x=x,
               y=y)) +
    geom_line(aes(linetype = Method,
                  colour = Assemblage),
              linewidth = 1) +
    geom_ribbon(aes(ymin = y.lwr,
                    ymax = y.upr,
                    colour = Assemblage,
                    fill = Assemblage),
                alpha = 0.4) +
    scale_color_manual(values = c("#F9B641FF",
                                  "#440154")) +
    scale_fill_manual(values = c("#F9B641FF",
                                 "#440154")) +
    scale_linetype_manual(values=c("dashed", "solid", "solid")) +
    labs(x="Number of Beetles", 
         y="Dung Beetle Richness") +
    theme_minimal() +
    theme(legend.position = "bottom")
db_sac_richness_plot

### By Site ----
sac_data_site <- 
  survey_data %>% 
  select(site| starts_with(c("N", "X"), ignore.case = FALSE))

# Create separate matrices for each site
sac_matrix_site <- sac_data_site %>% 
  pivot_longer(!site, names_to = "species", values_to = "abundance") %>%
  group_by(site, species) %>%
  summarise(total = sum(abundance)) %>%
  pivot_wider(names_from = site, values_from = total, values_fill = 0) %>%
  column_to_rownames(var = "species")

# Run SAC
db_SAC_site <- iNEXT(sac_matrix_site, datatype = "abundance", q = 0, nboot = 99)
db_SAC_site_richness <- fortify(db_SAC_site, type=1)

db_SAC_site_richness2 <- 
  db_SAC_site_richness %>%
    group_by(Assemblage) %>%
    mutate(label = if_else(x == max(x), as.character(Assemblage), NA_character_))

# View sampling coverage
db_sc_site <- db_SAC_site$iNextEst$size_based
db_sc_site %>% filter(Method == "Observed")

# Plot SAC
site_richness_p <- 
  db_SAC_site_richness2 %>% 
  ggplot(aes(x=x,
             y=y)) +
  geom_line(aes(linetype = Method),
            linewidth = 1,
            colour = "#184e77") +
  geom_ribbon(aes(ymin = y.lwr,
                  ymax = y.upr),
              alpha = 0.4,
              colour = "#184e77",
              fill = "#184e77") +
  scale_linetype_manual(values=c("dashed", "solid", "solid")) +
  labs(x="Number of Beetles", 
       y="Dung Beetle Richness") +
  facet_wrap(~Assemblage, nrow = 4) +
  theme_minimal() +
  theme(legend.position = "bottom")
site_richness_p

# (B) Taxonomic Metrics ----
# Select community data
community_data <- 
  survey_data %>% 
  select(starts_with(c("N", "X"), ignore.case = FALSE))

abundance <- rowSums(community_data) ## (1) Total abundance
richness <- specnumber(community_data) ## (2) Species richness
shannon <- diversity(community_data, index = "shannon") ## (3) Shannon's diversity

# Combine with main dataset
complete <- cbind(survey_data, abundance, richness, shannon)
complete <- 
  complete %>% 
  relocate(trapID, site, trapType, siteTrap, deg_urban_pc, abundance, richness, shannon)
glimpse(complete)

# (C) Beta Diversity ----
beta_diversity <- read_xlsx("data/site_survey_data.xlsx", sheet = "beta_diversity")

site_beta_matrix <-
  beta_diversity %>%
  column_to_rownames(var = "site")

beta.multi(site_beta_matrix)