### This script is meant to generate a series of mean and trend plots for a set of trophic states. 
### This script was created to support the project
### "Processes Driving Patterns of Lake Water Color in the Contiguous United States". 
### This script was created by Michael Meyer (mfmeyer@usgs.gov). 


# Step 0: Load necessary libraries. ---------------------------------------

library(tidyverse)     ## 2.0.0
library(sf)            ## 1.0.19
library(data.table)    ## 1.16.2
library(ggpubr)        ## 0.6.0
library(scico)         ## 1.5.0
library(trend)         ## 1.1.6
library(ggtext)        ## 0.1.2

sf::sf_use_s2(FALSE)

hybas_na_all <- map_df(.x = list.files(path = "../data/inputs/hybas_na_lev01-12_v1c/", 
                                       pattern = ".shp$", full.names = TRUE)[c(7:12)],
                       .f = ~ read_sf(.x))


glcp <- fread("../data/inputs/glcp.csv", integer64 =  "character") %>%
  select(HYBAS_ID, bsn_lvl) %>%
  unique()

end_state_epa_full <- read_csv("../data/derived_products/end_state_epa_enhanced_lm_test_run.csv") %>%
  filter(!is.na(mean_so4_kg_per_ha)) %>%
  mutate_all( ~ replace(., is.na(.), 0)) %>%
  select(precip_slope, temp_slope, WSA9_NAME, total_km2, Hylak_id,
         pdsi_mean, pdsi_slope,
         mean_temp_k, mean_precip_mm,
         mean_so4_kg_per_ha, mean_nh4_kg_per_ha, 
         mean_no3_kg_per_ha, mean_splusn_kg_per_ha,
         mean_hplus_kg_per_ha,
         so4_slope, nh4_slope, no3_slope, spn_slope,
         hplus_slope,
         total_slope,
         seas_perm_ratio, seas_perm_slope,
         total_km2,
         woody_wetland, mixed_forest,
         deciduous_forest, cultivated_crops,
         evergreen_forest, herbaceous_wetland,
         woody_wetland_slope, mixed_forest_slope, deciduous_forest_slope,       
         cultivated_crops_slope, evergreen_forest_slope,  
         herbaceous_wetland_slope, zm_slope,
         soil_organic_carbon_kg_per_m2, zm_presence,
         qm_presence, qm_slope,
         soil_phosphorus_mg_per_kg,
         Dmax_use_m, med_evap, evap_slope,
         Shore_dev, Vol_total, Depth_avg, 
         Res_time, Elevation, Slope_100, Wshd_area, 
         ice_slope, snow_slope, 
         ice_cover_binary_mean, snow_mean, HYBAS_ID, 
         dys_slope, eumixo_slope, oligo_slope,
         dys_mean, eumixo_mean, oligo_mean) %>%
  unique() %>%
  mutate(forest = evergreen_forest + mixed_forest + deciduous_forest,
         wetland = woody_wetland + herbaceous_wetland)

end_state_epa <- read_csv("../data/derived_products/end_state_epa_enhanced_lm_test_run.csv") %>%
  filter(!is.na(mean_so4_kg_per_ha)) %>%
  mutate_all( ~ replace(., is.na(.), 0)) %>%
  select(precip_slope, temp_slope, WSA9_NAME, total_km2,
         pdsi_mean, pdsi_slope,
         mean_temp_k, mean_precip_mm,
         mean_so4_kg_per_ha, mean_nh4_kg_per_ha, 
         mean_no3_kg_per_ha, mean_splusn_kg_per_ha,
         mean_hplus_kg_per_ha,
         so4_slope, nh4_slope, no3_slope, spn_slope,
         hplus_slope,
         total_slope,
         seas_perm_ratio, seas_perm_slope,
         total_km2,
         woody_wetland, mixed_forest,
         deciduous_forest, cultivated_crops,
         evergreen_forest, herbaceous_wetland,
         woody_wetland_slope, mixed_forest_slope, deciduous_forest_slope,       
         cultivated_crops_slope, evergreen_forest_slope,  
         herbaceous_wetland_slope, zm_slope,
         soil_organic_carbon_kg_per_m2, zm_presence,
         qm_presence, qm_slope,
         soil_phosphorus_mg_per_kg,
         Dmax_use_m, med_evap, evap_slope,
         Shore_dev, Vol_total, Depth_avg, 
         Res_time, Elevation, Slope_100, Wshd_area, 
         ice_slope, snow_slope, 
         ice_cover_binary_mean, snow_mean, HYBAS_ID, 
         dys_slope, eumixo_slope, oligo_slope,
         dys_mean, eumixo_mean, oligo_mean) %>%
  unique() %>%
  mutate(forest = evergreen_forest + mixed_forest + deciduous_forest,
         wetland = woody_wetland + herbaceous_wetland) %>%
  group_by(WSA9_NAME, HYBAS_ID) %>%
  summarize(across(.cols = c(precip_slope, temp_slope, total_km2,
                             mean_temp_k, mean_precip_mm,
                             mean_so4_kg_per_ha, mean_nh4_kg_per_ha, 
                             mean_no3_kg_per_ha, mean_splusn_kg_per_ha,
                             mean_hplus_kg_per_ha,
                             so4_slope, nh4_slope, no3_slope, spn_slope, hplus_slope,
                             total_slope, pdsi_mean, pdsi_slope,
                             seas_perm_ratio, seas_perm_slope,
                             total_km2,
                             woody_wetland, mixed_forest,
                             deciduous_forest, cultivated_crops,
                             evergreen_forest, herbaceous_wetland,
                             woody_wetland_slope, mixed_forest_slope, deciduous_forest_slope,       
                             cultivated_crops_slope, evergreen_forest_slope,  
                             herbaceous_wetland_slope, zm_slope,
                             soil_organic_carbon_kg_per_m2, zm_presence,
                             qm_presence, qm_slope,
                             soil_phosphorus_mg_per_kg,
                             Dmax_use_m, med_evap, evap_slope,
                             Shore_dev, Vol_total, Depth_avg, 
                             Res_time, Elevation, Slope_100, Wshd_area, 
                             ice_slope, snow_slope, 
                             ice_cover_binary_mean, snow_mean, forest, wetland,
                             dys_slope, eumixo_slope, oligo_slope,
                             dys_mean, eumixo_mean, oligo_mean),
                   .fns = ~ mean(.x, na.rm = TRUE))) 

end_state_epa %>%
  inner_join(x = .,
             y = glcp %>% mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
  group_by(bsn_lvl) %>%
  count() %>%
  ungroup() %>%
  mutate(prop = n / sum(n))

end_state_epa_small <- end_state_epa %>%
  inner_join(x = .,
             y = glcp %>% mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
  filter(bsn_lvl %in% c("lev12")) %>%
  mutate(mean_temp_k = mean_temp_k - 273.15)

# Step 1: Calculate National Scale Statstics ------------------------------

lts_orig <- read_csv("../data/inputs/ensemble_predictions_download_20250728.csv") %>%
  filter(Hylak_id %in% unique(end_state_epa_full$Hylak_id)) %>%
  filter(!is.na(categorical_ts)) %>%
  select(Hylak_id, year, categorical_ts) %>%
  left_join(x = .,
            y = end_state_epa_full %>%
              select(Hylak_id, WSA9_NAME)) %>%
  filter(!year %in% c(1992:1995)) %>%
  mutate(decade = ifelse(year < 1990, "1980s", NA),
         decade = ifelse(year >= 1990 & year < 2000, "1990s", decade),
         decade = ifelse(year >= 2000 & year < 2010, "2000s", decade),
         decade = ifelse(year >= 2010, "2010s", decade))


lts_orig %>%
  group_by(year, categorical_ts) %>%
  count() %>%
  ungroup() %>%
  group_by(year) %>%
  mutate(prop = n / sum(n)) %>%
  select(- n) %>%
  ungroup() %>%
  group_by(categorical_ts) %>%
  summarize(mean = mean(prop, na.rm = TRUE))


lts_orig %>%
  group_by(year, categorical_ts) %>%
  count() %>%
  ungroup() %>%
  group_by(year) %>%
  mutate(prop = n / sum(n)) %>%
  select(- n) %>%
  ungroup() %>%
  group_by(categorical_ts) %>%
  nest() %>%
  mutate(lm_ts = map(.x = data,
                     .f = ~ sens.slope(.x$prop)$estimates[[1]]),
         tau = map(.x = data,
                     .f = ~ mk.test(.x$prop)$estimates[[3]]),
         pval = map(.x = data,
                     .f = ~ sens.slope(.x$prop)$p.value[[1]])) %>%
  select(-data) %>%
  unnest(cols = c(lm_ts, tau, pval)) 

eco_slope <- lts_orig %>%
  group_by(year, WSA9_NAME, categorical_ts) %>%
  count() %>%
  ungroup() %>%
  group_by(year, WSA9_NAME) %>%
  mutate(prop = n / sum(n)) %>%
  select(- n) %>%
  ungroup() %>%
  group_by(WSA9_NAME, categorical_ts) %>%
  nest() %>%
  mutate(lm_ts = map(.x = data,
                     .f = ~ sens.slope(.x$prop)$estimates[[1]]),
         tau = map(.x = data,
                   .f = ~ mk.test(.x$prop)$estimates[[3]]),
         pval = map(.x = data,
                    .f = ~ sens.slope(.x$prop)$p.value[[1]])) %>%
  select(-data) %>%
  unnest(cols = c(lm_ts, tau, pval))

write_csv(eco_slope, file = "../slope_ecoregions.csv")

### Make the plots

# Step 2: Make plots for means and trends ---------------------------------

dys_slope_plot <- ggplot(hybas_na_all %>%
         st_centroid() %>%
         inner_join(x = .,
                    end_state_epa %>%
                      mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
         filter(!is.na(dys_slope))) +
  geom_sf(aes(color = dys_slope), alpha = 0.5) +
  geom_sf(data = st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)),
          alpha = 0) +
  coord_sf(crs = 'epsg:2163') +
  scale_color_scico(palette = "broc", limits = c(-0.075, 0.075), name = "Proportion yr<sup>-1</sup>") +
  ggtitle("Dystrophic Lake Trends") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 24),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_markdown(size = 16),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

dys_mean_plot <- ggplot(hybas_na_all %>%
         st_centroid() %>%
         inner_join(x = .,
                    end_state_epa %>%
                      mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
         filter(!is.na(dys_mean))) +
  geom_sf(aes(color = dys_mean), alpha = 0.2) +
  geom_sf(data = st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)),
          alpha = 0) +
  scale_color_gradient2(low = "white", mid = "#E1D5CD",
                        high = "#925527", limits = c(0, 0.3), name = "Proportion",
                        midpoint = 0.1) +
  coord_sf(crs = 'epsg:2163') +
  ggtitle("Dystrophic Lake Abundance") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 24),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_markdown(size = 16),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.6, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

oligo_slope_plot <- ggplot(hybas_na_all %>%
         st_centroid() %>%
         inner_join(x = .,
                    end_state_epa %>%
                      mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
         filter(!is.na(oligo_slope))) +
  geom_sf(aes(color = oligo_slope), alpha = 0.5) +
  geom_sf(data = st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)),
          alpha = 0) +
  coord_sf(crs = 'epsg:2163') +
  scale_color_scico(palette = "broc", limits = c(-0.075, 0.075), name = "Proportion yr<sup>-1</sup>") +
  ggtitle("Oligotrophic Lake Trends") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 24),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_markdown(size = 16),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.4, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

oligo_mean_plot <- ggplot(hybas_na_all %>%
         st_centroid() %>%
         inner_join(x = .,
                    end_state_epa %>% 
                      mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
         filter(!is.na(oligo_mean))) +
  geom_sf(aes(color = oligo_mean), alpha = 0.2) +
  geom_sf(data = st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)),
          alpha = 0) +
  ggtitle("Oligotrophic Lake Abundance") +
  scale_color_gradient2(low = "white", mid = "#C7D5E1",
                        high = "#055493", limits = c(0, 1), name = "Proportion",
                        midpoint = 0.5) +
  coord_sf(crs = 'epsg:2163') +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 24),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_markdown(size = 16),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())


eumixo_slope_plot <- ggplot(hybas_na_all %>%
         st_centroid() %>%
         inner_join(x = .,
                    end_state_epa %>% 
                      mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
         filter(!is.na(eumixo_slope))) +
  geom_sf(aes(color = eumixo_slope), alpha = 0.5) +
  geom_sf(data = st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)),
          alpha = 0) +
  coord_sf(crs = 'epsg:2163') +
  scale_color_scico(palette = "broc", limits = c(-0.075, 0.075), name = "Proportion yr<sup>-1</sup>") +
  ggtitle("Eutrophic Lake Trends") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 24),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_markdown(size = 16),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

eumixo_mean_plot <- ggplot(hybas_na_all %>%
         st_centroid() %>%
         inner_join(x = .,
                    end_state_epa %>% 
                      mutate(HYBAS_ID = as.double(HYBAS_ID))) %>%
         filter(!is.na(eumixo_mean))) +
  geom_sf(aes(color = eumixo_mean), alpha = 0.2) +
  geom_sf(data = st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)),
          alpha = 0) +
  scale_color_gradient2(low = "white", mid = "#CED9D1",
                        high = "#2b663b", limits = c(0, 1), name = "Proportion",
                        midpoint = 0.5) +
  coord_sf(crs = 'epsg:2163') +
  ggtitle("Eutrophic Lake Abundance") +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size = 24),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_markdown(size = 16),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

slope_plots <- ggarrange(plotlist = list(eumixo_slope_plot, oligo_slope_plot, dys_slope_plot), 
                         ncol = 3, nrow = 1, align = "hv", 
                         common.legend = TRUE, legend = "right")

mean_plots <- ggarrange(plotlist = list(eumixo_mean_plot, oligo_mean_plot, dys_mean_plot), 
                        ncol = 3, nrow = 1, align = "hv")

combined_plots <- ggarrange(plotlist = list(mean_plots, slope_plots),
                            ncol = 1, nrow = 2, align = "hv")

ggsave(filename = "../figures_outdated/combined_mean_slopes.png",
       plot = combined_plots, device = "png", 
       width = 18, height = 9, units = "in", bg = "white")
