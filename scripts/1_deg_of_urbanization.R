####### From Singapore’s forests to parks: impacts of urbanization on dung beetle communities in a tropical island city
####### Author: Xin Rui Ong
####### (1) Characterizing the degree of urbanization of each study site

# Description ----
## This script is for calculating three land cover proportion metrics within the 500 m radius buffer area: 
## - proportion of surrounding unmanaged green spaces
## - surrounding managed green spaces
## - surrounding grey spaces
## Singapore's land cover raster layer needs to be downloaded from: Gaw, L.Y.-F., Yee, A.T.K. & Richards, D.R. (2019). 
## A High-Resolution Map of Singapore’s Terrestrial Ecosystems. Data, 4, 116. https://doi.org/10.3390/data4030116.

## A composite index that represents the three land cover proportion metrics was calculated using a
## Principal Components Analysis and used to represent the degree of urbanization.

# Setup: Load packages ----
library(readxl)
library(tidyverse)
library(sf)
library(terra)
library(FactoMineR)
library(factoextra)

## Read site data and spatial layers ----
sites <- read_xlsx("data/site_survey_data.xlsx", sheet = "site_coordinates")
land_cover <- rast('data/figure1.tif')

# View info of spatial layers
land_cover # CRS = 32648

# Calculate the three land cover proportion metrics ----

# Convert site coordinates to sf object and transform to CRS: 32648 projection
sites_sf <- st_as_sf(sites,
                     coords = c("centroidLong", "centroidLat"),
                     crs = 4326)
sites_sf_2 <- st_transform(sites_sf, crs = 32648)

# Create buffer layer of 500m around site coords
sites_buffer_500m <- st_buffer(sites_sf_2, dist = 500)
sites_buffer_500m_info <- as.data.frame(sites_buffer_500m)
sites_buffer_500m_info <- 
  sites_buffer_500m_info %>%
  mutate(ID = 1:n())

# Extract land cover data based on buffer area
# Run this line of code if you have RAM issues: terraOptions(memfrac = 0.4, verbose = TRUE)
land_cover_buffer <- extract(land_cover, sites_buffer_500m)

# Append site information
land_cover_buffer_info <- 
  plyr::join(land_cover_buffer,
             sites_buffer_500m_info,
             by = "ID") %>%
  select(-geometry) %>%
  rename(mapClass = figure1) 

glimpse(land_cover_buffer_info)

# Reclassify original land cover into grey, green-managed, green-managed, and others
land_cover_buffer_info2 <- 
  land_cover_buffer_info %>%
  mutate(layerType = 
           case_when(
             mapClass < 3 ~ 'grey',
             between(mapClass, 4, 5) ~ "green_unmanaged",
             between(mapClass, 6, 7) ~ "green_managed",
             between(mapClass, 8, 9) ~ "green_unmanaged",
             mapClass > 9 ~ "others"))

glimpse(land_cover_buffer_info2)

# Calculate proportion of the different land covers for each site
land_cover_summary <-
  land_cover_buffer_info2 %>%
  group_by(Site, layerType) %>%
  summarise(cell_count = n()) %>%
  group_by(Site) %>%
  mutate(prop_count = (cell_count/sum(cell_count))*100) %>%
  pivot_wider(names_from = layerType,
              values_from = c(cell_count, prop_count)) %>%
  replace(is.na(.), 0) %>%
  select(Site, prop_count_green_unmanaged, prop_count_green_managed, prop_count_grey)

glimpse(land_cover_summary)

# Perform Principal Components Analysis to derive degree of urbanization ----
env_PCA <- land_cover_summary %>% column_to_rownames(var = "Site")
res.pca <- PCA(env_PCA, scale.unit = TRUE, ncp = 5, graph = FALSE)

res.pca$eig # PC1 explains highest amount of variance

## Visualize PCA
PCA <- fviz_pca_biplot(res.pca, col.var="cos2", label ="none",
                       ggtheme = theme_minimal()) +
  labs(x = "PCA1 (82.4%)",
       y = "PCA2 (16%)",
       colour = "Quality of\nRepresentation",
       title = "")
PCA

# Obtain PC1 values for each site to represent degree of urbanization
res.pca$ind$coord
