
##### packages
packages=c('tidyverse','knitr','lubridate','rEDM',
           'doParallel','foreach','ggplot2', 'ggpubr', 'ggthemes', 'cowplot',
           'patchwork', 'grid', 'gridExtra','maps', 'scales', 'ggridges')

lapply(packages, require, character.only=T)


cores_all=detectCores()
cores=ifelse(cores_all<9,4,cores_all-7)
core_type='PSOCK'


num_sample=100
num_surr=100


##### calculating the mean causal effect, which estimated by multivariate S-map
smap_RData_path <- "S_map_save_path/CHL_affect_Nd"

smap_RData_files <- list.files(smap_RData_path, pattern = "\\.RData$", full.names = TRUE)
  
positive_values <- list()
negative_values <- list()
mean_medium_values <- list()


##### integrated results
for(num in seq_along(smap_RData_files)){
  
  load(smap_RData_files[num])
  
  
  positive_data = C_out  %>% filter(effect > 0)
  negative_data = C_out  %>% filter(effect < 0)
  
  
  # calculating the mean values and median values
  mean_medium_data = C_out %>% group_by(tp_value) %>%
    summarise(mean_effect = mean(effect, na.rm = TRUE),
              medium_effect = median(effect, na.rm = TRUE),
              plt = unique(plt), dis = unique(dis),
              group_id = unique(id),
              .groups = "drop")


  positive_values[[num]] <- positive_data
  negative_values[[num]] <- negative_data
  mean_medium_values[[num]] <- mean_medium_data
  
  
}

CHL_effect_Nd_positive <- bind_rows(positive_values)
CHL_effect_Nd_negative <- bind_rows(negative_values)
CHL_effect_Nd_mean <- bind_rows(mean_medium_values)


save(CHL_effect_Nd_positive, CHL_effect_Nd_negative, CHL_effect_Nd_mean, 
     file = "S_map_save_path/CHL_affects_Nd_smap_all.RData")


