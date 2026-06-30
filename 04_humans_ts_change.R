### This script is meant to conduct an analysis of the number of people living near lakes
### of a given trophic state in the contiguous United States. This script was created to support the project
### "Processes Driving Patterns of Lake Water Color in the Contiguous United States". 
### This script was created by Michael Meyer (mfmeyer@usgs.gov). 

### This visualization is produced in a series of steps described below: 
### Step 0: Load necessary packages
### Step 1: Load the necessary data
### Step 3: Load Level 12 Hyrobasins for spatial locations
### Step 4: Create HexGrid
### Step 5: Join and Summarize Population Data
### Step 6: Join and Summarize Lake Trophic State Data
### Step 7: Plot the data
### Step 8: Calculate basin-level summary statistics

# Step 0: Load necessary packages -----------------------------------------

library(tidyverse)     ## 2.0.0
library(sf)            ## 1.0.19
library(data.table)    ## 1.16.2
library(ggpubr)        ## 0.6.0
library(maps)          ## 3.4.2.1
library(patchwork)     ## 1.3.0
library(hexbin)        ## 1.28.5
library(rnaturalearth) ## 1.0.1
library(grid)          ## 4.4.2
library(biscale)       ## 1.0.0
library(cowplot)       ## 1.1.3

# Step 1: Load the necessary data -----------------------------------------

## Read in Global Lake area, Climate and Population Dataset

lake_ts_change <- read_csv("../data/derived_products/end_state_epa_enhanced_lm_test_run.csv") %>%
  select(dys_slope, eumixo_slope, oligo_slope, Hylak_id, HYBAS_ID)

lts_abudance <- read_csv("../data/inputs/ensemble_predictions_download_20250728.csv") %>%
  filter(!year %in% c(1991:1995),
         !is.na(categorical_ts)) %>%
  group_by(Hylak_id) %>%
  summarize(across(.cols = c(mean_prob_dys, mean_prob_eumixo, mean_prob_oligo), 
                   .fns = ~ median(.x, na.rm = TRUE))) %>%
  mutate(categorical_ts = ifelse(test = rowSums(across(contains("mean"))) == 0, 
                                 yes = NA, 
                                 no = names(across(contains("mean")))[max.col(across(contains("mean")), 
                                                                              "first")]),
         categorical_ts = gsub(pattern = "mean_prob_", 
                               replacement = "", 
                               x = categorical_ts),
         categorical_ts = ifelse(test = categorical_ts == "eumixo",
                                 yes = "eu/mixo",
                                 no = categorical_ts)) %>%
  select(Hylak_id, categorical_ts)
  

glcp <- data.table::fread("../data/inputs/North_America_wo_Canada_glcp_extended.csv",
                          integer64 = "character") %>%
  select(Hylak_id, HYBAS_ID) %>%
  unique() %>%
  filter(Hylak_id %in% unique(lts_abudance$Hylak_id)) %>%
  left_join(x = lts_abudance, 
            y = .)

## Import world countries shapefile
## This shapefile has been downloaded from Esri
## https://hub.arcgis.com/datasets/2b93b06dc0dc4e809d3c8db5cb96ba69/explore
usa <- sf::st_as_sf(map_data("usa"), 
                    coords = c("long", "lat"),
                    crs = "NAD83") %>%
  group_by(group) %>% 
  summarize(do_union=FALSE) %>%
  st_cast("POLYGON") %>% 
  ungroup() %>%
  st_transform('+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs')

hydrolakes <- st_read("../data/inputs/HydroLAKES_polys_v10_shp/HydroLAKES_polys_v10.shp") %>%
  filter(Hylak_id %in% unique(lts_abudance$Hylak_id)) %>%
  st_centroid() %>%  
  st_transform('+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs') %>%
  left_join(x = .,
            y = lts_abudance) 

## Depending on the machine that this script is being run on, you may need to 
## switch spherical geometry to "TRUE".
sf_use_s2(FALSE)
## Calculate centroids for each of the HydroLAKES in a sf object
hydrolakes_centroids <- st_read("../data/inputs/HydroLAKES_polys_v10_shp/HydroLAKES_polys_v10.shp") %>%
  filter(Hylak_id %in% unique(lts_abudance$Hylak_id)) %>%
  st_centroid() %>%
  st_transform("ESRI:102003")

## Load population data. Data are aggregated within Level 12 HydroBASINS globally. 
population <- map_df(.x = list.files(pattern = "popsum_area_hybas_lev12.csv", 
                                     path = "../data/inputs/", full.names = TRUE),
                     .f = ~ data.table::fread(.x,
                                integer64 = "character") %>%
                       select(HYBAS_ID,
                              "pop_sum" = "population-count")) 

# Step 3: Load Level 12 Hyrobasins for spatial locations ------------------

## Load shapefiles for all Level 12 HydroBASINS 
hybas_shp <- map_df(.x = list.files(pattern = "_lev12_v1c.shp",
                                    path = "../data/",
                                    full.names = TRUE, 
                                    recursive = TRUE)[c(13)],
                    .f = ~sf::st_read(.x)) %>%
  st_transform('+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs')

## Join HydroBASINS level 12 shapefiles with 2015 population data. 

hybas_shp <- inner_join(x = hybas_shp  %>%
                          mutate(HYBAS_ID = as.character(HYBAS_ID)),
                        y = population) %>%
  .[usa, ] 


# Step 4: Create HexGrid --------------------------------------------------

## Create hexagon grid for the entire world and intersect with the 
## world shapefile. 
hex_grid <- st_make_grid(
  usa %>% st_transform(., crs = "ESRI:102003"),
  n = c(100, 100), # grid granularity
  crs = "ESRI:102003",
  what = "polygons",
  flat_topped = T,
  square = F) %>%
  st_as_sf() %>%
  rownames_to_column("index") %>%
  st_transform('+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs')


# Step 5: Join and Summarize Population Data ------------------------------

## Intersect the hexagon grid with the population of the world, and then 
## sum up the number of people living within a hexagon. 
hybas_shp <- st_make_valid(hybas_shp)
hex_grid <- st_make_valid(hex_grid)

## Here, we weight the number of people counted within a hexgrid by the 
## proportion of that basin falling in a hexgrid. 
area_hexes <- st_intersection(hex_grid, hybas_shp) %>%
  ungroup() %>%
  cbind(.,
        area_included = st_area(.)) %>% 
  mutate(pop_density = pop_sum / SUB_AREA,
         weighted_pop = pop_density * area_included) %>%
  group_by(index) %>%
  summarize(sum_pop = sum(weighted_pop, na.rm = TRUE))


hex_lakes <- st_intersection(y = hex_grid, x = hydrolakes) %>%
  group_by(index, categorical_ts) %>%
  count() %>%
  st_drop_geometry() %>%
  ungroup %>%
  group_by(index) %>%
  mutate(prop = n / sum(n)) %>%
  select(-n) %>%
  pivot_wider(names_from = categorical_ts, values_from = prop) 

# Step 6: Join and Summarize Lake Trophic state Data --------------------------------

## Join the human population data, trophic state categories, and hexagon grids all 
## together into one large spatial dataframe. 
area_hexes_avg <- left_join(hex_grid, 
                          area_hexes %>% st_drop_geometry(), 
                          by = "index") %>%
  left_join(x = .,
            y = hex_lakes %>% st_drop_geometry(),
            by = "index") %>%
  mutate(sum_pop = as.double(sum_pop)) %>%
  replace_na(list(`eu/mixo` = 0.001,
                  oligo = 0.001, 
                  dys = 0.001,
                  sum_pop = 0.001))

## Test it out
ggplot(area_hexes_avg) + geom_sf(aes(fill = dys))

# Step 7: Plot the data ---------------------------------------------------

## Create maps with oligotrophic lakes

area_hexes_avg_cut <- bi_class(area_hexes_avg[usa,] %>% 
                             mutate(sum_pop = log10(sum_pop+1),
                                    oligo = log10(oligo+1)),
                              x = oligo, y = sum_pop, 
                           dim =3, style = "fisher", dig_lab = 20,
                           keep_factors = TRUE) %>%
  st_as_sf(geometry = x) 

## Remove hexbins that extend beyond the edge of the world shapefile.

## Plot the world. 
map_lakes <-ggplot() + 
  geom_sf(data = usa %>%
            st_transform(crs = '+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs') %>%
            st_make_valid(),
          lwd = 0.1, color = "black") +
  geom_sf(data = area_hexes_avg_cut %>%
            st_transform(crs = '+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs'), color = NA, lwd = NA,
          aes(fill = bi_class), inherit.aes = F,
          show.legend = FALSE)+
  ggtitle("Oligotrophic Lakes") + 
  xlab('') + ylab('') +
  bi_scale_fill(pal = 'DkBlue2') +
  bi_theme()

## Create the bivariate legend. 
legend <- bi_legend(pal = "DkBlue2",
                    xlab = "Higher Lakes",
                    ylab = "Higher Population ",
                    size = 12, dim = 3)

## Draw the plot, where the legend is in the bottom left of the map. 
oligo_plot <- ggdraw() +
  draw_plot(map_lakes, 0, 0, 1, 1) +
  draw_plot(legend, 0.02, 0.15, 0.3, 0.3)

## Create maps with eutrophic lakes

area_hexes_avg_cut <- bi_class(area_hexes_avg[usa,] %>% 
                                 mutate(sum_pop = log10(sum_pop+1),
                                        oligo = log10(`eu/mixo`+1)),
                               x = oligo, y = sum_pop, 
                               dim =3, style = "fisher", dig_lab = 20,
                               keep_factors = TRUE) %>%
  st_as_sf(geometry = x) %>%
  st_transform('NAD83') 

## Remove hexbins that extend beyond the edge of the world shapefile.

## Plot the world. 
map_lakes <-ggplot() + 
  geom_sf(data = usa %>%
            st_transform(crs = '+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs') %>%
            st_make_valid(),
          lwd = 0.1, color = "black") +
  geom_sf(data = area_hexes_avg_cut %>%
            st_transform(crs = '+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs'), color = NA, lwd = NA,
          aes(fill = bi_class), inherit.aes = F,
          show.legend = FALSE)+
  ggtitle("Eutrophic Lakes") + 
  xlab('') + ylab('') +
  bi_scale_fill(pal = 'DkBlue2') +
  bi_theme()

## Create the bivariate legend. 
legend <- bi_legend(pal = "DkBlue2",
                    xlab = "Higher Lakes",
                    ylab = "Higher Population ",
                    size = 12, dim = 3)

## Draw the plot, where the legend is in the bottom left of the map. 
eumixo_plot <- ggdraw() +
  draw_plot(map_lakes, 0, 0, 1, 1) 

## Create maps with dystrophic lakes

area_hexes_avg_cut <- bi_class(area_hexes_avg[usa,] %>% 
                                 mutate(sum_pop = log10(sum_pop+1),
                                        oligo = log10(dys+1)),
                               x = oligo, y = sum_pop, 
                               dim =3, style = "fisher", dig_lab = 20,
                               keep_factors = TRUE) %>%
  st_as_sf(geometry = x) %>%
  st_transform('NAD83') 

## Remove hexbins that extend beyond the edge of the world shapefile.

## Plot the world. 
map_lakes <-ggplot() + 
  geom_sf(data = usa %>%
            st_transform(crs = '+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs') %>%
            st_make_valid(),
          lwd = 0.1, color = "black") +
  geom_sf(data = area_hexes_avg_cut %>%
            st_transform(crs = '+proj=aea +lat_0=23 +lon_0=-96 +lat_1=29.5 +lat_2=45.5 +x_0=0 +y_0=0 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs +type=crs'), color = NA, lwd = NA,
          aes(fill = bi_class), inherit.aes = F,
          show.legend = FALSE)+
  ggtitle("Dystrophic Lakes") + 
  xlab('') + ylab('') +
  bi_scale_fill(pal = 'DkBlue2') +
  bi_theme()

## Create the bivariate legend. 
legend <- bi_legend(pal = "DkBlue2",
                    xlab = "Higher Lakes",
                    ylab = "Higher Population ",
                    size = 12, dim = 3)

## Draw the plot, where the legend is in the bottom left of the map. 
dys_plot <- ggdraw() +
  draw_plot(map_lakes, 0, 0, 1, 1)

aggregated_plots <- ggpubr::ggarrange(plotlist = list(oligo_plot, eumixo_plot, dys_plot), 
                                      ncol = 3, nrow = 1, align = "hv")

ggsave(filename = "../pop_ts_plots.png", plot = aggregated_plots, 
       device = "png", width = 18, height = 8, units = "in", bg = "white")


# Step 8: Basin Level Summaries -------------------------------------------


