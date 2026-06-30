### This script is meant to conduct a series of random forest models that support   
### regression tree models. This script was created to support the project
### "Processes Driving Patterns of Lake Water Color in the Contiguous United States". 
### This script was created by Michael Meyer (mfmeyer@usgs.gov). 

# Section 0: Load the necessary packages ----------------------------------

library(tidyverse)     ## 2.0.0
library(sf)            ## 1.0.19
library(data.table)    ## 1.16.2
library(randomForest)  ## 4.7.1.2
library(rpart)         ## 4.1.23
library(ggparty)       ## 1.0.0
library(ggpubr)        ## 0.6.0
library(kneedle)       ## 1.0.0

sf_use_s2(FALSE) ## This might need to be set to TRUE for some operating systems.

# Step 1: Match basins with basin level -----------------------------------

glcp <- fread("../data/inputs/glcp.csv", integer64 =  "character") %>%
  select(HYBAS_ID, bsn_lvl) %>%
  unique()

## Read in basin information

hybas_na_all <- map_df(.x = list.files(path = "../data/inputs/hybas_na_lev01-12_v1c/",
                                       pattern = ".shp$", full.names = TRUE)[c(7:12)],
                       .f = ~ read_sf(.x))

# Step 2: Read in and format data -----------------------------------------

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


# Step 3: Random Forest for Dystrophic Lakes ------------------------------

dys_model <- randomForest(dys_mean ~ mean_precip_mm + ## Not strongly cross-correlated with other variables
                            mean_hplus_kg_per_ha + ## Strongly cross-correlated iwth other NADP variables + hypothesis-based mechanism
                            mean_temp_k + ## Strong cross-correlated with temperature and ice
                            pdsi_mean + ## Not strongly cross-correlated with other variables
                            soil_organic_carbon_kg_per_m2 + ## Cross-correlated with soil phosphorus
                            total_km2 + ## Largely correlated with other lake morphometric parameters
                            seas_perm_ratio + ## Largely independent of other variables
                            wetland + cultivated_crops + forest + ## Three LC classes. Some degree of correlation, but each could contribute to dystrophication
                            zm_presence + ## Cross-correlated with quagga mussel presence
                            Res_time + ## More independent of lake area than volume, so retained in the model
                            Wshd_area,
                          data = end_state_epa_small) 
                         

r_squared <- data.frame(r_squared = mean(dys_model$rsq))

write.csv(x = r_squared, file = paste0("../model_outputs/dys_r_squared_mean.csv"))

importance <- dys_model$importance %>% 
  data.frame() %>%
  rownames_to_column("variable") %>%
  mutate(variable = fct_reorder(variable, IncNodePurity, .desc = TRUE))

knee <- kneedle(x = as.numeric(as.factor(importance$variable)), 
                y = importance$IncNodePurity, decreasing = TRUE, 
                concave = TRUE, sensitivity = 1) %>%
  tibble()

most_imp_vars <- importance %>%
  filter(as.numeric(as.factor(importance$variable)) <= knee[[1, 1]])


write.csv(x = importance, file = paste0("../model_outputs/dys_importance_mean.csv"))

plot_list <- list()

for(v in 1:length(unique(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable))){
  
  pplot <- partialPlot(x = dys_model, 
                       x.var = paste(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v]),
                       pred.data = end_state_epa_small %>%
                         data.frame())
  
  plot_list[[v]] <- ggplot(data = data.frame(pplot),
         aes(x = x, y = y)) +
    geom_point() + geom_line() +
    ggtitle(paste(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v])) +
    theme_bw()
  
  plot_list[v]
  
  ggsave(filename = paste0("../model_outputs/dys_partialplot_mean_", 
                           most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v], ".png"), 
         width = 6, height = 6, units = "in")
  
  cat(paste0("../model_outputs/dys_partialplot_mean_", 
             most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v], ".png"), "complete\n")
  
}

dys_imp_plot <- ggplot(data = importance, 
       aes(x = fct_reorder(variable, IncNodePurity), 
           y = IncNodePurity)) +
  geom_point(size = 3) +
  ylab("Variable Importance Factor") +
  coord_flip() +
  theme_bw() +
  theme(axis.title.y = element_blank(),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12))

ggarrange(plotlist = list(dys_imp_plot, plot_list[[1]],
                       plot_list[[2]], plot_list[[3]],
                       plot_list[[4]], plot_list[[5]]), ncol = 2, nrow = 3)

ggsave(filename = "../figures_outdated/random_forest_results_combined_dys.png", device = "png", 
       width = 10, height = 10, units = "in")


# Step 4: Random Forest for Eutrophic Lakes -------------------------------

eumixo_model <- randomForest(eumixo_mean ~ mean_precip_mm + ## Not strongly cross-correlated with other variables
                               mean_hplus_kg_per_ha + ## Strongly cross-correlated iwth other NADP variables + hypothesis-based mechanism
                               mean_temp_k + ## Strong cross-correlated with temperature and ice
                               pdsi_mean + ## Not strongly cross-correlated with other variables
                               soil_organic_carbon_kg_per_m2 + ## Cross-correlated with soil phosphorus
                               total_km2 + ## Largely correlated with other lake morphometric parameters
                               seas_perm_ratio + ## Largely independent of other variables
                               wetland + cultivated_crops + ## Three LC classes. Some degree of correlation, but each could contribute to dystrophication
                               zm_presence + ## Cross-correlated with quagga mussel presence
                               Res_time + ## More independent of lake area than volume, so retained in the model
                               Wshd_area,
                             data = end_state_epa_small)

r_squared <- data.frame(r_squared = mean(eumixo_model$rsq))

write.csv(x = r_squared, file = paste0("../model_outputs/eumixo_r_squared_mean.csv"))

importance <- eumixo_model$importance %>% 
  data.frame() %>%
  rownames_to_column("variable") %>%
  mutate(variable = fct_reorder(variable, IncNodePurity, .desc = TRUE))

knee <- kneedle(x = as.numeric(as.factor(importance$variable)), 
                y = importance$IncNodePurity, decreasing = TRUE, 
                concave = TRUE, sensitivity = 1) %>%
  tibble()

most_imp_vars <- importance %>%
  filter(as.numeric(as.factor(importance$variable)) <= knee[[1, 1]])


write.csv(x = importance, file = paste0("../model_outputs/eumixo_importance_mean.csv"))

plot_list <- list()

for(v in 1:length(unique(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable))){
  
  pplot <- partialPlot(x = eumixo_model, 
                       x.var = paste(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v]),
                       pred.data = end_state_epa_small %>%
                         data.frame())
  
  plot_list[[v]] <- ggplot(data = data.frame(pplot),
                           aes(x = x, y = y)) +
    geom_point() + geom_line() +
    ggtitle(paste(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v])) +
    theme_bw()
  
  plot_list[v]
  
  ggsave(filename = paste0("../model_outputs/eumixo_partialplot_mean_", 
                           most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v], ".png"), 
         width = 6, height = 6, units = "in")
  
  cat(paste0("../model_outputs/eumixo_partialplot_mean_", 
             most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v], ".png"), "complete\n")
  
}

eu_imp_plot <- ggplot(data = importance, 
                      aes(x = fct_reorder(variable, IncNodePurity), 
                          y = IncNodePurity)) +
  geom_point(size = 3) +
  ylab("Variable Importance Factor") +
  coord_flip() +
  theme_bw() +
  theme(axis.title.y = element_blank(),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12))

ggarrange(plotlist = list(eu_imp_plot, plot_list[[1]],
                          plot_list[[2]], plot_list[[3]],
                          plot_list[[4]], plot_list[[5]]), ncol = 2, nrow = 3)

ggsave(filename = "../figures_outdated/random_forest_results_combined_eu.png", device = "png", 
       width = 10, height = 10, units = "in")


# Step 5: Random Forest for Oligotrophic Lakes ----------------------------

oligo_model <- randomForest(oligo_mean ~ mean_precip_mm + ## Not strongly cross-correlated with other variables
                              mean_hplus_kg_per_ha + ## Strongly cross-correlated iwth other NADP variables + hypothesis-based mechanism
                              mean_temp_k + ## Strong cross-correlated with temperature and ice
                              pdsi_mean + ## Not strongly cross-correlated with other variables
                              soil_organic_carbon_kg_per_m2 + ## Cross-correlated with soil phosphorus
                              total_km2 + ## Largely correlated with other lake morphometric parameters
                              seas_perm_ratio + ## Largely independent of other variables
                              wetland + forest + ## Three LC classes. Some degree of correlation, but each could contribute to dystrophication
                              zm_presence + ## Cross-correlated with quagga mussel presence
                              Res_time + ## More independent of lake area than volume, so retained in the model
                              Wshd_area,
                            data = end_state_epa_small)

r_squared <- data.frame(r_squared = mean(oligo_model$rsq))

write.csv(x = r_squared, file = paste0("../model_outputs/oligo_r_squared_mean.csv"))

importance <- oligo_model$importance %>% 
  data.frame() %>%
  rownames_to_column("variable") %>%
  mutate(variable = fct_reorder(variable, IncNodePurity, .desc = TRUE))

knee <- kneedle(x = as.numeric(as.factor(importance$variable)), 
                y = importance$IncNodePurity, decreasing = TRUE, 
                concave = TRUE, sensitivity = 1) %>%
  tibble()

most_imp_vars <- importance %>%
  filter(as.numeric(as.factor(importance$variable)) <= knee[[1, 1]])


write.csv(x = importance, file = paste0("../model_outputs/oligo_importance_mean.csv"))

plot_list <- list()

for(v in 1:length(unique(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable))){
  
  pplot <- partialPlot(x = oligo_model, 
                       x.var = paste(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v]),
                       pred.data = end_state_epa_small %>%
                         data.frame())
  
  plot_list[[v]] <- ggplot(data = data.frame(pplot),
                           aes(x = x, y = y)) +
    geom_point() + geom_line() +
    ggtitle(paste(most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v])) +
    theme_bw()
  
  plot_list[v]
  
  ggsave(filename = paste0("../model_outputs/oligo_partialplot_mean_", 
                           most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v], ".png"), 
         width = 6, height = 6, units = "in")
  
  cat(paste0("../model_outputs/oligo_partialplot_mean_", 
             most_imp_vars[order(-most_imp_vars$IncNodePurity), ]$variable[v], ".png"), "complete\n")
  
}

oligo_imp_plot <- ggplot(data = importance, 
                      aes(x = fct_reorder(variable, IncNodePurity), 
                          y = IncNodePurity)) +
  geom_point(size = 3) +
  ylab("Variable Importance Factor") +
  coord_flip() +
  theme_bw() +
  theme(axis.title.y = element_blank(),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12))

ggarrange(plotlist = list(oligo_imp_plot, plot_list[[1]],
                          plot_list[[2]], plot_list[[3]],
                          plot_list[[4]], plot_list[[5]]), ncol = 2, nrow = 3)

ggsave(filename = "../figures_outdated/random_forest_results_combined_oligo.png", device = "png", 
       width = 10, height = 12, units = "in")
