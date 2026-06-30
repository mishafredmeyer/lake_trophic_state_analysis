### This script is meant to aggregate data from disparate data sources to eventually feed the 
### final model products for the data analysis. This script was created to support the project
### "Processes Driving Patterns of Lake Water Color in the Contiguous United States". 
### This script was created by Michael Meyer (mfmeyer@usgs.gov). 


# Step 0: Load libraries --------------------------------------------------

library(tidyverse)     ## 2.0.0
library(sf)            ## 1.0.19
library(data.table)    ## 1.16.2
library(lubridate)     ## 1.9.3
library(trend)         ## 1.1.6
library(broom)         ## 1.0.7
library(rstatix)       ## 0.7.2


# Step 1: Load in the data ------------------------------------------------

## LTS-US original product from EDI
## https://doi.org/10.6073/pasta/212a3172ac36e8dc6e1862f9c2522fa4
lts_orig <- read_csv("../data/inputs/ensemble_predictions_download_20250728.csv")

## Hydrolakes
hydrolakes <- st_read("../data/inputs/HydroLAKES_polys_v10_shp/HydroLAKES_polys_v10.shp")

## Hydrolakes --> extra copy to retain all information
hydrolakes_sf <- st_read("../data/inputs/HydroLAKES_polys_v10_shp/HydroLAKES_polys_v10.shp")

## Extended GLCP
glcp <- fread("../data/inputs/North_America_wo_Canada_glcp_extended.csv", integer64 = "character")

## Aggregated Omernik Level III Ecoregions
epa_ecoregions <- sf::st_read("../data/inputs/Aggr_Ecoregions_2015/Aggr_Ecoregions_2015.shp") %>%
  st_transform('WGS84')

# Step 2: Define some safe functions --------------------------------------

posslm = possibly(.f = lm, otherwise = NULL)
possmk = possibly(.f = mk.test, otherwise = NULL)
possSens = possibly(.f = sens.slope, otherwise = NULL)
posstidy = possibly(.f = tidy, otherwise = NULL)

# Step 3: Process GLCP data ----------------------------------------------

## The GLCP is a compendium of lake surface areas and climatological data
## for more than 1.42 million lakes globally 1995-2020. 
## The extended GLCP can be downloaded from the Environmental Data Initiative:
## https://doi.org/10.6073/pasta/e0bf4571ca6cbfb81c3ed7caefc85fc6

unique_lakes <- glcp %>%
  filter(Hylak_id %in% unique(lts_orig$Hylak_id)) %>%
  select(Hylak_id, HYBAS_ID) %>%
  unique()

glcp_median <- glcp %>%
  filter(Hylak_id %in% unique_lakes$Hylak_id,
         (seasonal_km2+permanent_km2) > 0,
         !Hylak_id %in% c(1048540, 110982)) %>%
  mutate(seas_perm_ratio = (seasonal_km2+0.0001) / (permanent_km2+0.0001),
         total_km2 = seasonal_km2 + permanent_km2) %>%
  group_by(HYBAS_ID, Hylak_id) %>%
  summarize(across(.cols = c(mean_temp_k, mean_precip_mm,
                             seas_perm_ratio, total_km2, 
                             ice_cover_binary_mean, snow_mean), 
                   .fns = ~mean(.x, na.rm = TRUE))) 

glcp_trends <- glcp %>%
  filter(Hylak_id %in% unique_lakes$Hylak_id,
         (seasonal_km2+permanent_km2) > 0,
         !Hylak_id %in% c(1048540, 110982)) %>%
  mutate(ice_cover_binary_mean = ifelse(mean_temp_k >= 273.15, 0, ice_cover_binary_mean),
         total_km2 = seasonal_km2 + permanent_km2) %>%
  group_by(HYBAS_ID, Hylak_id, year) %>%
  summarize(across(.cols = c(mean_temp_k, mean_precip_mm,
                             total_km2, 
                             ice_cover_binary_mean, snow_mean), 
                   .fns = ~mean(.x, na.rm = TRUE))) %>%
  ungroup() %>%
  group_by(Hylak_id, HYBAS_ID) %>%
  mutate(across(.cols = c(mean_temp_k, mean_precip_mm,
                          total_km2,
                          ice_cover_binary_mean, snow_mean), 
                .fns = ~ scale(.x) %>% as.vector())) %>%
  nest() %>%
  mutate(temp_slope = map(.x = data,
                          .f = ~ posslm(.x$mean_temp_k ~ .x$year)$coefficients[[2]]),
         precip_slope = map(.x = data,
                            .f = ~ posslm(.x$mean_precip_mm ~ .x$year)$coefficients[[2]]),
         total_slope = map(.x = data,
                           .f = ~ posslm(.x$total_km2 ~ .x$year)$coefficients[[2]]),
         ice_slope = map(.x = data,
                         .f = ~ posslm(.x$ice_cover_binary_mean ~ .x$year)$coefficients[[2]]),
         snow_slope = map(.x = data,
                          .f = ~ posslm(.x$snow_mean ~ .x$year)$coefficients[[2]])) %>%
  unnest(c(temp_slope, precip_slope, total_slope, 
           ice_slope, snow_slope))


seas_perm_ratio <- glcp %>%
  filter(Hylak_id %in% unique_lakes$Hylak_id) %>%
  mutate(seas_perm_ratio = (seasonal_km2+0.0001) / (permanent_km2+0.0001)) %>%
  select(Hylak_id, year, seas_perm_ratio) %>%
  group_by(Hylak_id) %>%
  mutate(seas_perm_ratio = scale(seas_perm_ratio) %>% as.vector()) %>%
  nest() %>%
  mutate(seas_perm_slope = map(.x = data,
                               .f = ~ posslm(.x$seas_perm_ratio ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest(cols = c(seas_perm_slope))
  

# Step 4: Process Atmospheric Deposition Data -----------------------------

## The following code processes data from the NADP. Data from NADP were aggregated
## in Google Earth Engine. Aggregated NADP data can be accessed from the following
## files on the Environmental Data Initiative:
## https://doi.org/10.6073/pasta/fafd540964e4aa6bbe457899b7dc2b4b

so4_data <- fread("../data/derived_products/so4_outputs_all.csv",
                  integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(mean_so4_kg_per_ha = mean(mean_so4_kg_per_ha, na.rm = TRUE))

no3_data <- fread("../data/derived_products/no3_outputs_all.csv",
                  integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(mean_no3_kg_per_ha = median(mean_no3_kg_per_ha, na.rm = TRUE)) 
 

nh4_data <- fread("../data/derived_products/nh4_outputs_all.csv",
                  integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(mean_nh4_kg_per_ha = mean(mean_nh4_kg_per_ha, na.rm = TRUE)) 

spn_data <- fread("../data/derived_products/spn_outputs_all.csv",
                  integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(mean_splusn_kg_per_ha = mean(mean_splusn_kg_per_ha, na.rm = TRUE)) 

hplus_data <- fread("../data/derived_products/hplus_outputs_all.csv",
                  integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(mean_hplus_kg_per_ha = mean(mean_hplus_kg_per_ha, na.rm = TRUE)) 

so4_trends <- data.table::fread("../data/derived_products/so4_outputs_all.csv",
                                integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  mutate(mean_so4_kg_per_ha = scale(mean_so4_kg_per_ha) %>% as.vector()) %>%
  nest() %>%
  mutate(so4_slope = map(.x = data,
                         .f = ~ posslm(.x$mean_so4_kg_per_ha ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()

no3_trends <- fread("../data/derived_products/no3_outputs_all.csv",
                    integer64 = "character") %>%
  filter(year != 2019) %>%
  group_by(HYBAS_ID) %>%
  mutate(mean_no3_kg_per_ha = scale(mean_no3_kg_per_ha) %>% as.vector()) %>%
  nest() %>%
  mutate(no3_slope = map(.x = data,
                         .f = ~ posslm(.x$mean_no3_kg_per_ha ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()


nh4_trends <- fread("../data/derived_products/nh4_outputs_all.csv",
                    integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  mutate(mean_nh4_kg_per_ha = scale(mean_nh4_kg_per_ha) %>% as.vector()) %>%
  nest() %>%
  mutate(nh4_slope = map(.x = data,
                         .f = ~ posslm(.x$mean_nh4_kg_per_ha ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()

hplus_trends <- fread("../data/derived_products/hplus_outputs_all.csv",
                      integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  mutate(mean_hplus_kg_per_ha = scale(mean_hplus_kg_per_ha) %>% as.vector()) %>%
  nest() %>%
  mutate(hplus_slope = map(.x = data,
                           .f = ~ posslm(.x$mean_hplus_kg_per_ha ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()

spn_trends <- fread("../data/derived_products/spn_outputs_all.csv",
                      integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  mutate(mean_spn_kg_per_ha = scale(mean_splusn_kg_per_ha) %>% as.vector()) %>%
  nest() %>%
  mutate(spn_slope = map(.x = data,
                         .f = ~ posslm(.x$mean_splusn_kg_per_ha ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()


# Step 5: Process Landcover Data ------------------------------------------

## The following code processes data from the NLCD. Data from NLCD were aggregated
## in Google Earth Engine. Aggregated NLCD data can be accessed from the following
## files on the Environmental Data Initiative:
## https://doi.org/10.6073/pasta/822321408d28f8183b2fab8cb4de639b

nlcd <- fread("../data/derived_products/nlcd_proportions.csv",
              integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(across(.cols = c(woody_wetland, mixed_forest,
                             deciduous_forest, cultivated_crops,
                             evergreen_forest, herbaceous_wetland,
                             shrub_scrub, grassland_herbaceous, 
                             pasture_hay, evergreen_forest),
                   .fns = ~ mean(.x, na.rm = TRUE)))

nlcd_trends <- fread("../data/derived_products/nlcd_proportions.csv",
                     integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  mutate(across(.cols = c(woody_wetland, mixed_forest,
                          deciduous_forest, cultivated_crops,
                          evergreen_forest, herbaceous_wetland),
                .fns = ~ scale(.x) %>% as.vector())) %>%
  nest() %>%
  mutate(woody_wetland_slope = map(.x = data,
                                   .f = ~ posslm(.x$woody_wetland ~ .x$year)$coefficients[[2]]),
         mixed_forest_slope = map(.x = data,
                                  .f = ~ posslm(.x$mixed_forest ~ .x$year)$coefficients[[2]]),
         deciduous_forest_slope = map(.x = data,
                                      .f = ~ posslm(.x$deciduous_forest ~ .x$year)$coefficients[[2]]),
         cultivated_crops_slope = map(.x = data,
                                      .f = ~ posslm(.x$cultivated_crops ~ .x$year)$coefficients[[2]]),
         evergreen_forest_slope = map(.x = data,
                                      .f = ~ posslm(.x$evergreen_forest ~ .x$year)$coefficients[[2]]),
         herbaceous_wetland_slope = map(.x = data,
                                        .f = ~ posslm(.x$herbaceous_wetland ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest(cols = c(woody_wetland_slope, mixed_forest_slope, deciduous_forest_slope,
                  cultivated_crops_slope, evergreen_forest_slope, 
                  herbaceous_wetland_slope))

# Step 6: Process Soil Chemistry Data -------------------------------------

## The following code processes data from the NLCD. Data from NLCD were aggregated
## in Google Earth Engine. Aggregated NLCD data can be accessed from the following
## files on the Environmental Data Initiative:
## https://doi.org/10.6073/pasta/13a1e71c2f865dcbbc6d692c238061d7

soc <- fread("../data/derived_products/soil_organic_carbon_kg_per_m2.csv",
             integer64 = "character")

phos <- fread("../data/derived_products/soil_phosphorus_mg_per_kg.csv",
              integer64 = "character")


# Step 7: Load Max Depth Data ---------------------------------------------

## GLOBathy data can be accessed via FigShare: 
## https://doi.org/10.6084/m9.figshare.c.5243309.v1

globathy <- fread("../data/inputs/GLOBathy_basic_parameters(ALL_LAKES).csv",
                  integer64 = "character")


# Step 8: Process Evaporation Data ----------------------------------------

## The following code processes data from the GLEV. GLEV data can be accessed from 
## files on Zenodo: https://doi.org/10.5281/zenodo.4646621

evaporation <- fread("../data/inputs/2_evaporation_volume.csv", 
                     integer64 = "character") %>%
  filter(Hylak_id %in% lts_orig$Hylak_id) %>%
  pivot_longer(cols = c("1985-01-01":"2018-12-01"), 
               names_to = "date", 
               values_to = "volumetric_evaporation") %>%
  mutate(year = year(ymd(date))) %>%
  group_by(Hylak_id, year) %>%
  summarize(evaporation_thouscubicmeters = sum(volumetric_evaporation)) %>%
  ungroup() %>%
  group_by(Hylak_id) %>%
  summarize(med_evap = mean(evaporation_thouscubicmeters,
                            na.rm = TRUE))

evap_trends <- fread("../data/inputs/2_evaporation_volume.csv", 
                     integer64 = "character") %>%
  filter(Hylak_id %in% lts_orig$Hylak_id) %>%
  pivot_longer(cols = c("1985-01-01":"2018-12-01"), 
               names_to = "date", 
               values_to = "volumetric_evaporation") %>%
  mutate(year = year(ymd(date))) %>%
  group_by(Hylak_id, year) %>%
  summarize(evaporation_thouscubicmeters = sum(volumetric_evaporation)) %>%
  ungroup() %>%
  group_by(Hylak_id) %>%
  mutate(evaporation_thouscubicmeters = scale(evaporation_thouscubicmeters) %>% as.vector()) %>%
  nest() %>%
  mutate(evap_slope = map(.x = data,
                          .f = ~ posslm(.x$evaporation_thouscubicmeters ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()

# Step 9: Process Drought Data --------------------------------------------

## The following code processes data from the GridMet. Data from GridMet were aggregated
## in Google Earth Engine. Aggregated PDSI data can be accessed from the following
## files on the Environmental Data Initiative:
## https://doi.org/10.6073/pasta/46b40abd9d67bc81736da1ad78dd5a40

pdsi_mean <- fread("../data/derived_products/pdsi_outputs_all.csv",
                   integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  summarize(pdsi_mean = mean(pdsi_mean, na.rm = TRUE)) 

pdsi_trends <- fread("../data/derived_products/pdsi_outputs_all.csv",
                   integer64 = "character") %>%
  group_by(HYBAS_ID) %>%
  mutate(pdsi_mean = scale(pdsi_mean) %>% as.vector()) %>%
  nest() %>%
  mutate(pdsi_slope = map(.x = data,
                         .f = ~ posslm(.x$pdsi_mean ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest()


# Step 10: Process Mussel Data --------------------------------------------

zebra_basins <- read_csv("../data/derived_products/zebra_basins.csv")
  
quagga_basins <- read_csv("../data/derived_products/quagga_basins.csv")

# Step 11: Aggregate LTS-US Data ------------------------------------------

lts_condensed <- lts_orig %>%
  mutate(year_group = cut(year, 4)) %>%
  filter(!year %in% c(1992, 1993, 1994, 1995)) %>%
  group_by(year_group, Hylak_id) %>%
  summarize(across(.cols = c(mean_prob_dys, 
                             mean_prob_eumixo, 
                             mean_prob_oligo), 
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
                                 no = categorical_ts)) 

na_hylakid <- lts_condensed %>%
  filter(is.na(categorical_ts)) %>%
  ungroup() %>%
  select(Hylak_id) %>%
  unique() 

end_state <- lts_condensed %>%
  filter(!Hylak_id %in% na_hylakid$Hylak_id) %>% 
  select(year_group, Hylak_id, categorical_ts) %>%
  pivot_wider(names_from = year_group, values_from = categorical_ts) %>% 
  mutate(across(.cols = c(`(1.98e+03,1.99e+03]`,
                          `(1.99e+03,2e+03]`,
                          `(2e+03,2.01e+03]`,
                          `(2.01e+03,2.02e+03]`), 
                .fns = as.factor)) %>%
  mutate(combined_transition = paste(`(1.98e+03,1.99e+03]`,
                                     `(1.99e+03,2e+03]`,
                                     `(2e+03,2.01e+03]`,
                                     `(2.01e+03,2.02e+03]`, 
                                     sep = "_")) %>%
  left_join(x = .,
             y = glcp_median) %>%
  left_join(x = .,
               y = glcp_trends) %>%
  left_join(x = .,
            y = seas_perm_ratio) %>%
  left_join(x = .,
             y = so4_data) %>%
  left_join(x = .,
             y = no3_data) %>%
  left_join(x = .,
            y = nh4_data) %>%
  left_join(x = .,
            y = spn_data) %>%
  left_join(x = .,
            y = so4_trends) %>%
  left_join(x = .,
            y = no3_trends) %>%
  left_join(x = .,
            y = nh4_trends) %>%
  left_join(x = .,
            y = spn_trends) %>%
  left_join(x = .,
            y = hplus_data) %>%
  left_join(x = .,
            y = hplus_trends) %>%
  left_join(x = .,
             y = nlcd) %>%
  left_join(x = .,
            y = nlcd_trends) %>%
  left_join(x = .,
             y = soc) %>%
  left_join(x = .,
            y = phos) %>%
  left_join(x = .,
             y = globathy) %>%
  left_join(x = .,
            y = evaporation) %>%
  left_join(x = .,
            y = zebra_basins) %>%
  left_join(x = .,
            y = quagga_basins) %>%
  left_join(x = .,
            y = evap_trends) %>%
  left_join(x = .,
            y = pdsi_mean) %>%
  left_join(x = .,
            y = pdsi_trends) %>%
  merge(x = .,
             y = hydrolakes_sf %>% st_centroid(),
        by= "Hylak_id") %>%
  st_as_sf()



# Step 12: Read in HydroBASINS data  --------------------------------------

lts_trends <- inner_join(x = lts_orig,
                         y = glcp_median %>%
                           select(Hylak_id, HYBAS_ID) %>%
                           unique()) %>%
  filter(!is.na(categorical_ts),
         !year %in% c(1992:1995)) %>%
  group_by(HYBAS_ID, year, categorical_ts) %>%
  count() %>%
  ungroup() %>%
  group_by(HYBAS_ID, year) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  group_by(HYBAS_ID) %>%
  select(-n) %>%
  pivot_wider(names_from = categorical_ts, values_from = prop) %>%
  replace_na(list('eu/mixo' = 0,
                  oligo = 0,
                  dys = 0)) %>%
  mutate(across(.cols = c(`eu/mixo`, oligo, dys), .fns = ~ scale(.x) %>% as.vector())) %>%
  nest() %>%
  mutate(oligo_slope = map(.x = data,
                           .f = ~ posslm(.x$oligo ~ .x$year)$coefficients[[2]]),
         eumixo_slope = map(.x = data,
                            .f = ~ posslm(.x$'eu/mixo' ~ .x$year)$coefficients[[2]]),
         dys_slope = map(.x = data,
                         .f = ~ posslm(.x$dys ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest(cols = c(oligo_slope, eumixo_slope, dys_slope)) 

lts_means <- inner_join(x = lts_orig,
                        y = glcp_median %>%
                          select(Hylak_id, HYBAS_ID) %>%
                          unique()) %>%
  filter(!is.na(categorical_ts),
         !year %in% c(1992:1995)) %>%
  group_by(HYBAS_ID, year, categorical_ts) %>%
  count() %>%
  ungroup() %>%
  group_by(HYBAS_ID, year) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  group_by(HYBAS_ID) %>%
  select(-n) %>%
  pivot_wider(names_from = categorical_ts, values_from = prop) %>%
  replace_na(list('eu/mixo' = 0,
                  oligo = 0,
                  dys = 0)) %>%
  summarize(eumixo_mean = mean(`eu/mixo`, na.rm = TRUE), 
            oligo_mean = mean(oligo, na.rm = TRUE),
            dys_mean = mean(dys, na.rm = TRUE))


lts_sp_trend <- map_df(.x = unique(epa_ecoregions$WSA9_NAME), 
                       .f = ~ end_state[epa_ecoregions[epa_ecoregions$WSA9_NAME == .x, ], ] %>%
                         mutate(WSA9_NAME = paste(.x))) %>% 
  st_drop_geometry() %>%
  select(Hylak_id, HYBAS_ID, WSA9_NAME) %>%
  left_join(x = .,
        y = lts_orig %>%
          filter(!is.na(categorical_ts),
                 !year %in% c(1992:1995))) %>%
  group_by(WSA9_NAME, HYBAS_ID, year, categorical_ts) %>%
  count() %>%
  ungroup() %>%
  group_by(WSA9_NAME, HYBAS_ID, year) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  group_by(WSA9_NAME, HYBAS_ID) %>%
  select(-n) %>%
  pivot_wider(names_from = categorical_ts, values_from = prop) %>%
  replace_na(list('eu/mixo' = 0,
                  oligo = 0,
                  dys = 0)) %>%
  mutate(across(.cols = c(`eu/mixo`, oligo, dys), .fns = ~ scale(.x) %>% as.vector())) %>%
  nest() %>%
  mutate(oligo_slope = map(.x = data,
                           .f = ~ posslm(.x$oligo ~ .x$year)$coefficients[[2]]),
         eumixo_slope = map(.x = data,
                            .f = ~ posslm(.x$'eu/mixo' ~ .x$year)$coefficients[[2]]),
         dys_slope = map(.x = data,
                         .f = ~ posslm(.x$dys ~ .x$year)$coefficients[[2]])) %>%
  select(-data) %>%
  unnest(cols = c(oligo_slope, eumixo_slope, dys_slope)) %>% 
  left_join(x = .,
        y = epa_ecoregions) 


end_state_epa <- map_df(.x = unique(epa_ecoregions$WSA9_NAME), 
                       .f = ~ end_state[epa_ecoregions[epa_ecoregions$WSA9_NAME == .x, ], ] %>%
                        mutate(WSA9_NAME = paste(.x))) %>% 
  mutate(across(.cols = c("woody_wetland", "mixed_forest",                 
                          "deciduous_forest", "cultivated_crops",             
                          "evergreen_forest", "herbaceous_wetland",           
                          "shrub_scrub", "grassland_herbaceous",         
                          "pasture_hay", "Res_time"), ~replace(.x, is.nan(.x), 0)),
         zm_presence = ifelse(is.na(zm_presence), 0, zm_presence),
         zm_slope = ifelse(zm_presence == 0, 0, zm_slope),
         qm_presence = ifelse(is.na(qm_presence), 0, qm_presence),
         qm_slope = ifelse(qm_presence == 0, 0, qm_slope),
         LW = Lake_area / Wshd_area) %>%
  left_join(x = .,
             y = lts_sp_trend,
             by = c("HYBAS_ID", "WSA9_NAME")) %>%
  left_join(x= .,
             y = lts_means, 
             by = "HYBAS_ID")

write_csv(x = end_state_epa %>%
            st_drop_geometry() %>%
            select(-contains("geometry"),
                   -contains(".x"),
                   -contains(".y")), 
          file = "../data/derived_products/end_state_epa_enhanced_lm_test_run.csv")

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

## Examine distributions of slopes from the trends in a given basin

ggplot(end_state_epa) + 
  geom_density(aes(x = dys_slope), fill = "#925527", alpha = 0.5) + 
  geom_density(aes(x = oligo_slope), fill = "#055493", alpha = 0.5) +
  geom_density(aes(x = eumixo_slope), fill = "#2b663b", alpha = 0.5) +
  geom_vline(data = end_state_epa %>% summarise(vline = median(dys_slope)),
             aes(xintercept = vline), color = "#925527") +
  geom_vline(data = end_state_epa %>% summarise(vline = median(oligo_slope)),
             aes(xintercept = vline), color = "#055493") +
  geom_vline(data = end_state_epa %>% summarise(vline = median(eumixo_slope)),
             aes(xintercept = vline), color = "#2b663b") +
  facet_wrap(~WSA9_NAME, scales = "free_y") +
  theme_bw()
  

# Step 13: Assess Correlation Structure -----------------------------------

corr_matrix <- end_state_epa %>% ungroup() %>% st_drop_geometry() %>%
                                 select(precip_slope, temp_slope, total_km2,
                                        mean_temp_k, mean_precip_mm,
                                        mean_so4_kg_per_ha, mean_nh4_kg_per_ha, 
                                        mean_no3_kg_per_ha, mean_splusn_kg_per_ha,
                                        so4_slope, nh4_slope, no3_slope, spn_slope,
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
                                        ice_cover_binary_mean, snow_mean) %>%
  cor_mat()

corr_matrix %>% 
  cor_gather() %>%
  filter(cor >= 0.5 | cor <= -0.5,
         var1 != var2) %>%
  View()

end_state_epa_small %>% ungroup() %>%
  select(mean_precip_mm, ## Not strongly cross-correlated with other variables
  mean_hplus_kg_per_ha, ## Strongly cross-correlated iwth other NADP variables + hypothesis-based mechanism
  mean_temp_k, ## Strong cross-correlated with temperature and ice
  pdsi_mean, ## Not strongly cross-correlated with other variables
  soil_organic_carbon_kg_per_m2, ## Cross-correlated with soil phosphorus
  total_km2, ## Largely correlated with other lake morphometric parameters
  seas_perm_ratio, ## Largely independent of other variables
  wetland, cultivated_crops, forest, ## Three LC classes. Some degree of correlation, but each could contribute to dystrophication
  zm_presence, ## Cross-correlated with quagga mussel presence
  Res_time, ## More independent of lake area than volume, so retained in the model
  Wshd_area) %>%
  pivot_longer(cols = everything(), names_to = "variable", values_to = "value") %>%
  mutate(variable = case_when(variable == "cultivated_crops" ~ "Crop Cover",
                              variable == "forest" ~ "Forest Cover",
                              variable == "mean_hplus_kg_per_ha" ~ "H+ Deposition",
                              variable == "mean_precip_mm" ~ "Mean Precipitation",
                              variable == "mean_temp_k" ~ "Mean Temperature",
                              variable == "pdsi_mean" ~ "Mean PDSI",
                              variable == "Res_time" ~ "Residence Time",
                              variable == "seas_perm_ratio" ~ "Seas:Perm",
                              variable == "soil_organic_carbon_kg_per_m2" ~ "SOC",
                              variable == "total_km2" ~ "Total Area", 
                              variable == "wetland" ~ "Wetland Cover",
                              variable == "Wshd_area" ~ "Watershed Area",
                              variable == "zm_presence" ~ "Zebra Mussel Presence")) %>%
  ggplot() +
  geom_density(aes(x = value)) +
  facet_wrap(~variable, scales = "free") +
  theme_bw() +
  theme(axis.title.x = element_blank())
