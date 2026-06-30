### This script is meant to conduct a series of regression trees for the  
### for the data analysis. This script was created to support the project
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


# Part 1: Dystrophic Mean  ------------------------------------------------

dys_tree <- rpart(dys_mean ~ mean_precip_mm + ## Not strongly cross-correlated with other variables
                    mean_hplus_kg_per_ha + ## Strongly cross-correlated iwth other NADP variables + hypothesis-based mechanism
                    mean_temp_k + ## Strong cross-correlated with temperature and ice
                    pdsi_mean + ## Not strongly cross-correlated with other variables
                    soil_organic_carbon_kg_per_m2 + ## Cross-correlated with soil phosphorus
                    total_km2 + ## Largely correlated with other lake morphometric parameters
                    seas_perm_ratio + ## Largely independent of other variables
                    wetland + cultivated_crops + forest + ## Three LC classes. Some degree of correlation, but each could contribute to dystrophication
                    zm_presence + ## Cross-correlated with quagga mussel presence
                    Res_time + ## More independent of lake area than volume, so retained in the model
                    Wshd_area, ## Largely independent of lake area and potentially related to dystrophication
                  data = end_state_epa_small, 
                  control = rpart.control(cp = 0.008))

printcp(dys_tree)

best <- dys_tree$cptable[which.min(dys_tree$cptable[,"xerror"]),"CP"]

#produce a pruned tree based on the best cp value
pruned_tree <- prune(dys_tree, cp=best)

tree <- partykit::as.party(dys_tree)


end_state_epa_small$node_group <- predict(object = tree,
                                         data = end_state_epa_small, 
                                         type = "node")

plotcp(dys_tree)

dys_party_plot <- ggparty(tree, terminal_space = 0.5,
        add_vars = list(mean_oligo = function(data, node) round(mean(node$data$dys_mean), 2),
                        prop = function(data, node) round(nrow(node$data) / 13427 * 100, 2)),
        # id specifies node; x and y values need to be between 0 and 1
        layout = data.frame(id = c(1, 2),
                            x = c(0.7, 0.3),
                            y = c(1, 0.9))
)+
  geom_edge() +
  geom_edge_label(aes(label = prettyNum(breaks_label,  digits = 4)), size = 4) +
  geom_node_splitvar() +
  geom_node_plot(gglist = list(geom_violin(aes(x = "", y = dys_mean, 
                                               color = as.factor(id)), 
                                           fill = "white",
                                            show.legend = FALSE),
                               geom_boxplot(aes(x = "", y = dys_mean, fill = as.factor(id)), 
                                            width = 0.2, outlier.colour = NA,
                                            show.legend = FALSE),
                               scale_fill_viridis_d(option = "turbo"),
                               scale_color_viridis_d(option = "turbo"),
                               ylab("Proportion of Dystriphic Lakes"),
                               theme_bw(),
                               theme(axis.text.x = element_blank(),
                                     axis.title.x = element_blank(),
                                     axis.text.y = element_text(size = 12),
                                     axis.title.y = element_text(size = 12),
                                     panel.grid.major = element_blank(),
                                     panel.grid.minor = element_blank(),
                                     axis.ticks = element_blank())),
                 # draw individual legend for each plot
                 shared_legend = FALSE
  ) +
  geom_node_label(aes(label = paste0(prop, "%", sep = "")),
                  fontface = "bold",
                  ids = "terminal",
                  size = 3, nudge_x = )

hybas_12_plot <- inner_join(x = end_state_epa_small, y = hybas_na_all) 

dys_party_map <- ggplot(hybas_12_plot %>%
         st_as_sf() %>%
         st_centroid()) +
  geom_sf(aes(color = as.factor(node_group)), alpha = 0.5, show.legend = FALSE) +
  coord_sf(xlim = c(-130, -65), ylim = c(23, 50)) +
  scale_color_viridis_d(option = "turbo", name = "Lake Groups") +
  coord_sf(crs = 'epsg:2163') +
  guides(color = guide_legend(override.aes = list(size = 6))) +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_blank(),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_blank(),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

ggsave(filename = "../figures/boxplots/dys/dys_map.png", 
       device = "png", plot = dys_party_map,
       width = 9, height = 12.9, units = "in", bg = "white", dpi = 200)

combined_plot <- ggarrange(plotlist = list(dys_party_plot, dys_party_map), 
                           ncol = 1)

annotate_figure(combined_plot, top = text_grob("Dystrophic Lakes", 
                                               face = "bold", size = 50, hjust = 0,
                                               x = unit(5.5, "pt")))

ggsave(filename = "../dys_combined_regression.png", 
       device = "png",
       width = 20, height = 20, units = "in", bg = "white")

### output individual boxplots

all_nodes <- sort(as.numeric(as.character(unique(hybas_12_plot$node_group))))

for(n in 1:length(all_nodes)){
  
 if(n == 1){
   
   plot_full <- ggplot(hybas_12_plot %>%
            filter(node_group == all_nodes[[n]])) +
     geom_violin(aes(x = "", y = dys_mean, color = as.factor(node_group)), 
                 fill = "white", 
                 show.legend = FALSE) +
     geom_boxplot(aes(x = "", y = dys_mean, fill = as.factor(node_group)), 
                  width = 0.2, outlier.colour = NA, 
                  show.legend = FALSE)+
     scale_color_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
     scale_fill_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
     scale_y_continuous(limits = c(0,1)) +
     theme_bw() +
     theme(axis.text.x = element_blank(),
           axis.title.x = element_blank(),
           axis.text.y = element_blank(),
           axis.title.y = element_blank(),
           panel.grid.major = element_blank(),
           panel.grid.minor = element_blank(),
           axis.ticks = element_blank())
   
   ggsave(filename = paste("group", n, "dys.png", sep = "_"), plot = plot_full, 
          device = "png", path = "../figures/boxplots/dys/", height = 2, width = 1, units = "in", dpi = 200)
 } else {
   
   plot_full <- ggplot(hybas_12_plot %>%
                         filter(node_group == all_nodes[[n]])) +
     geom_violin(aes(x = "", y = dys_mean, color = as.factor(node_group)), 
                 fill = "white", 
                 show.legend = FALSE) +
     geom_boxplot(aes(x = "", y = dys_mean, fill = as.factor(node_group)), 
                  width = 0.2, outlier.colour = NA, 
                  show.legend = FALSE)+
     scale_color_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
     scale_fill_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
     scale_y_continuous(limits = c(0,1)) +
     theme_bw() +
     theme(axis.text.x = element_blank(),
           axis.title.x = element_blank(),
           axis.text.y = element_blank(),
           axis.title.y = element_blank(),
           panel.grid.major = element_blank(),
           panel.grid.minor = element_blank(),
           axis.ticks = element_blank())
   
   ggsave(filename = paste("group", n, "dys.png", sep = "_"), plot = plot_full, 
          device = "png", path = "../figures/boxplots/dys/", height = 2, width = 1, units = "in", dpi = 200)
 }
  
}

# Part 2: Oligotrophic Mean  ------------------------------------------------

oligo_tree <- rpart(oligo_mean ~ #precip_slope + temp_slope + 
                      mean_precip_mm + 
                      #so4_slope + 
                      mean_hplus_kg_per_ha +
                      mean_temp_k +
                      pdsi_mean + 
                      total_km2 + soil_organic_carbon_kg_per_m2 +
                      #seas_perm_slope + 
                      seas_perm_ratio +
                      forest + wetland + 
                      zm_presence +
                      # woody_wetland_slope + mixed_forest_slope + deciduous_forest_slope +
                      # cultivated_crops_slope + evergreen_forest_slope +
                      # herbaceous_wetland_slope + zm_slope  +
                      Res_time + Wshd_area, ## Largely independent of lake area and potentially related to dystrophication
                  data = end_state_epa_small, 
                  control = rpart.control(cp = 0.01))

printcp(oligo_tree)

best <- oligo_tree$cptable[which.min(oligo_tree$cptable[,"xerror"]),"CP"]

#produce a pruned tree based on the best cp value
pruned_tree <- prune(oligo_tree, cp=best)

tree <- partykit::as.party(oligo_tree)


end_state_epa_small$node_group <- predict(object = tree,
                                          data = end_state_epa_small, 
                                          type = "node")

plotcp(oligo_tree)

oligo_party_plot <- ggparty(tree, terminal_space = 0.5,
                          add_vars = list(mean_oligo = function(data, node) round(mean(node$data$oligo_mean), 2),
                                          prop = function(data, node) round(nrow(node$data) / 13427 * 100, 2)),
                          # id specifies node; x and y values need to be between 0 and 1
                          layout = data.frame(id = c(1, 2),
                                              x = c(0.7, 0.3),
                                              y = c(1, 0.9))
)+
  geom_edge() +
  geom_edge_label(aes(label = prettyNum(breaks_label,  digits = 4)), size = 4) +
  geom_node_splitvar() +
  geom_node_plot(gglist = list(geom_violin(aes(x = "", y = oligo_mean, 
                                               color = as.factor(id)), 
                                           fill = "white",
                                           show.legend = FALSE),
                               geom_boxplot(aes(x = "", y = oligo_mean, fill = as.factor(id)), 
                                            width = 0.2, outlier.colour = NA,
                                            show.legend = FALSE),
                               scale_fill_viridis_d(option = "turbo"),
                               scale_color_viridis_d(option = "turbo"),
                               ylab("Proportion of Oligotrophic Lakes"),
                               theme_bw(),
                               theme(axis.text.x = element_blank(),
                                     axis.title.x = element_blank(),
                                     axis.text.y = element_text(size = 14),
                                     axis.title.y = element_text(size = 12),
                                     panel.grid.major = element_blank(),
                                     panel.grid.minor = element_blank(),
                                     axis.ticks = element_blank())),
                 # draw individual legend for each plot
                 shared_legend = FALSE
  ) +
  geom_node_label(aes(label = paste0(prop, "%", sep = "")),
                  fontface = "bold",
                  ids = "terminal",
                  size = 3,
                  nudge_y = 0.01)

hybas_12_plot <- inner_join(x = end_state_epa_small, y = hybas_na_all)

oligo_party_map <- ggplot(hybas_12_plot %>%
                          st_as_sf() %>%
                          st_centroid()) +
  geom_sf(aes(color = as.factor(node_group)), alpha = 0.5, show.legend = FALSE) +
  coord_sf(xlim = c(-130, -65), ylim = c(23, 50)) +
  scale_color_viridis_d(option = "turbo", name = "Lake Groups") +
  coord_sf(crs = 'epsg:2163') +
  guides(color = guide_legend(override.aes = list(size = 6))) +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_blank(),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_blank(),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

ggsave(filename = "../figures/boxplots/oligo/oligo_map.png", 
       device = "png", plot = oligo_party_map,
       width = 9, height = 12.9, units = "in", bg = "white", dpi = 200)

combined_plot <- ggarrange(plotlist = list(oligo_party_plot, oligo_party_map), 
                           ncol = 1)

annotate_figure(combined_plot, top = text_grob("Oligotrophic Lakes", 
                 face = "bold", size = 50, hjust = 0,
                 x = unit(5.5, "pt")))

ggsave(filename = "../oligo_combined_mean_regression.png", 
       device = "png",
       width = 20, height = 20, units = "in", bg = "white")

### output individual boxplots

all_nodes <- sort(as.numeric(as.character(unique(hybas_12_plot$node_group))))

for(n in 1:length(all_nodes)){
  
  if(n == 1){
    
    plot_full <- ggplot(hybas_12_plot %>%
                          filter(node_group == all_nodes[[n]])) +
      geom_violin(aes(x = "", y = oligo_mean, color = as.factor(node_group)), 
                  fill = "white", 
                  show.legend = FALSE) +
      geom_boxplot(aes(x = "", y = oligo_mean, fill = as.factor(node_group)), 
                   width = 0.2, outlier.colour = NA, 
                   show.legend = FALSE)+
      scale_color_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_fill_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_y_continuous(limits = c(0,1)) +
      theme_bw() +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank(),
            axis.text.y = element_blank(),
            axis.title.y = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.ticks = element_blank())
    
    ggsave(filename = paste("group", n, "oligo.png", sep = "_"), plot = plot_full, 
           device = "png", path = "../figures/boxplots/oligo/", height = 2, width = 1, units = "in", dpi = 200)
  } else {
    
    plot_full <- ggplot(hybas_12_plot %>%
                          filter(node_group == all_nodes[[n]])) +
      geom_violin(aes(x = "", y = oligo_mean, color = as.factor(node_group)), 
                  fill = "white", 
                  show.legend = FALSE) +
      geom_boxplot(aes(x = "", y = oligo_mean, fill = as.factor(node_group)), 
                   width = 0.2, outlier.colour = NA, 
                   show.legend = FALSE)+
      scale_color_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_fill_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_y_continuous(limits = c(0,1)) +
      theme_bw() +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank(),
            axis.text.y = element_blank(),
            axis.title.y = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.ticks = element_blank())
    
    ggsave(filename = paste("group", n, "oligo.png", sep = "_"), plot = plot_full, 
           device = "png", path = "../figures/boxplots/oligo/", height = 2, width = 1, units = "in", dpi = 200)
  }
  
}


# Part 3: Eutrophic Mean  ------------------------------------------------

eumixo_tree <- rpart(eumixo_mean ~ mean_precip_mm + ## Not strongly cross-correlated with other variables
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
                    data = end_state_epa_small, 
                    control = rpart.control(cp = 0.01))

printcp(eumixo_tree)

best <- eumixo_tree$cptable[which.min(eumixo_tree$cptable[,"xerror"]),"CP"]

#produce a pruned tree based on the best cp value
pruned_tree <- prune(eumixo_tree, cp=best)

tree <- partykit::as.party(eumixo_tree)


end_state_epa_small$node_group <- predict(object = tree,
                                          data = end_state_epa_small, 
                                          type = "node")

plotcp(eumixo_tree)

eumixo_party_plot <- ggparty(tree, terminal_space = 0.5,
                            add_vars = list(mean_oligo = function(data, node) round(mean(node$data$eumixo_mean), 2),
                                            prop = function(data, node) round(nrow(node$data) / 13427 * 100, 2)),
                            # id specifies node; x and y values need to be between 0 and 1
                            layout = data.frame(id = c(1, 2),
                                                x = c(0.7, 0.3),
                                                y = c(1, 0.9))
)+
  geom_edge() +
  geom_edge_label(aes(label = prettyNum(breaks_label,  digits = 4)), size = 4) +
  geom_node_splitvar() +
  geom_node_plot(gglist = list(geom_violin(aes(x = "", y = eumixo_mean, 
                                               color = as.factor(id)), 
                                           fill = "white",
                                           show.legend = FALSE),
                               geom_boxplot(aes(x = "", y = eumixo_mean, fill = as.factor(id)), 
                                            width = 0.2, outlier.colour = NA,
                                            show.legend = FALSE),
                               scale_fill_viridis_d(option = "turbo"),
                               scale_color_viridis_d(option = "turbo"),
                               ylab("Proportion of Eutrophic Lakes"),
                               theme_bw(),
                               theme(axis.text.x = element_blank(),
                                     axis.title.x = element_blank(),
                                     axis.text.y = element_text(size = 14),
                                     axis.title.y = element_text(size = 12),
                                     panel.grid.major = element_blank(),
                                     panel.grid.minor = element_blank(),
                                     axis.ticks = element_blank())),
                 # draw individual legend for each plot
                 shared_legend = FALSE
  ) +
  geom_node_label(aes(label = paste0(prop, "%", sep = "")),
                  fontface = "bold",
                  ids = "terminal",
                  size = 3,
                  nudge_y = 0.01)

hybas_12_plot <- inner_join(x = end_state_epa_small, y = hybas_na_all)

eumixo_party_map <- ggplot(hybas_12_plot %>%
                            st_as_sf() %>%
                            st_centroid()) +
  geom_sf(aes(color = as.factor(node_group)), alpha = 0.5, show.legend = FALSE) +
  coord_sf(xlim = c(-130, -65), ylim = c(23, 50)) +
  scale_color_viridis_d(option = "turbo", name = "Lake Groups") +
  coord_sf(crs = 'epsg:2163') +
  guides(color = guide_legend(override.aes = list(size = 6))) +
  theme_minimal() +
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_blank(),
        legend.text = element_text(size = 18, family = 'Open Sans'),
        legend.title = element_blank(),
        legend.key.height = unit(0.65, "in"),
        legend.key.width = unit(0.5, "in"),
        legend.spacing.y = unit(0.25, "cm"),
        legend.position = "right",
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank())

ggsave(filename = "../figures/boxplots/eumixo/eumixo_map.png", 
       device = "png", plot = eumixo_party_map,
       width = 9, height = 12.9, units = "in", bg = "white", dpi = 200)

combined_plot <- ggarrange(plotlist = list(eumixo_party_plot, eumixo_party_map), 
                           ncol = 1)

annotate_figure(combined_plot, top = text_grob("Eutrophic Lakes", 
                                               face = "bold", size = 50, hjust = 0,
                                               x = unit(5.5, "pt")))

ggsave(filename = "../eumixo_combined_mean_regression.png", 
      device = "png",
       width = 20, height = 20, units = "in", bg = "white")

### output individual boxplots

all_nodes <- sort(as.numeric(as.character(unique(hybas_12_plot$node_group))))

for(n in 1:length(all_nodes)){
  
  if(n == 1){
    
    plot_full <- ggplot(hybas_12_plot %>%
                          filter(node_group == all_nodes[[n]])) +
      geom_violin(aes(x = "", y = eumixo_mean, color = as.factor(node_group)), 
                  fill = "white", 
                  show.legend = FALSE) +
      geom_boxplot(aes(x = "", y = eumixo_mean, fill = as.factor(node_group)), 
                   width = 0.2, outlier.colour = NA, 
                   show.legend = FALSE)+
      scale_color_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_fill_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_y_continuous(limits = c(0,1)) +
      theme_bw() +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank(),
            axis.text.y = element_blank(),
            axis.title.y = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.ticks = element_blank())
    
    ggsave(filename = paste("group", n, "eumixo_mean.png", sep = "_"), plot = plot_full, 
           device = "png", path = "../figures/boxplots/eumixo_mean/", height = 2, width = 1, units = "in", dpi = 200)
  } else {
    
    plot_full <- ggplot(hybas_12_plot %>%
                          filter(node_group == all_nodes[[n]])) +
      geom_violin(aes(x = "", y = eumixo_mean, color = as.factor(node_group)), 
                  fill = "white", 
                  show.legend = FALSE) +
      geom_boxplot(aes(x = "", y = eumixo_mean, fill = as.factor(node_group)), 
                   width = 0.2, outlier.colour = NA, 
                   show.legend = FALSE)+
      scale_color_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_fill_manual(values = viridis::turbo(length(unique(hybas_12_plot$node_group)))[[n]]) +
      scale_y_continuous(limits = c(0,1)) +
      theme_bw() +
      theme(axis.text.x = element_blank(),
            axis.title.x = element_blank(),
            axis.text.y = element_blank(),
            axis.title.y = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.ticks = element_blank())
    
    ggsave(filename = paste("group", n, "eumixo_mean.png", sep = "_"), plot = plot_full, 
           device = "png", path = "../figures/boxplots/eumixo_mean/", height = 2, width = 1, units = "in", dpi = 200)
  }
  
}

