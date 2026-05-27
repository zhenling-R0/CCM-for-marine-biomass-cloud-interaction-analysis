
# packages
packages=c('tidyverse','knitr','lubridate','rEDM',
           'doParallel','foreach','ggplot2', 'ggpubr', 'ggthemes', 'cowplot',
           'patchwork', 'grid', 'gridExtra','maps', 'scales', 'ggridges')

lapply(packages, require, character.only=T)


cores_all=detectCores()
cores=ifelse(cores_all<9,4,cores_all-7)
core_type='PSOCK'


num_sample=100
num_surr=100


##### load data
load("save data file path/predata for nonlinearity data.RData")


##### Filter grid cells which pass the Nonlinearity test & Filter best theta: prepare for estimating causal effects by multivariate S-map
RData_path_chl <- "nonlinearity results file path/CHL/"  # changes according to the RData file names

chl_RData_files <- list.files(RData_path_chl, pattern = "\\.RData$", full.names = TRUE)

chl_nonlinear_sig_results <- list()
chl_theta_results <- list()


for(num in seq_along(chl_RData_files)){
  
  load(chl_RData_files[num])
  
  theta_raw <- theta_out  %>% filter(i==1) 
  theta_raw = theta_raw %>% group_by(dis, group_id) %>% dplyr::mutate(delta_rho = rho-rho[which(theta==0)])
  
  theta_surr <- theta_out %>% filter(!i==1)
  theta_surr = theta_surr %>% group_by(i, group_id, dis) %>% dplyr::mutate(delta_rho = rho-rho[which(theta==0)])
  
  
  
  best_theta=theta_raw %>%
    group_by(dis, group_id) %>%
    filter(rho==max(rho)) %>%
    filter(rho>0 & theta >0) %>%
    as.data.frame()
  
  
  theta_surr_useful <- theta_surr %>% semi_join(best_theta, by= "group_id")
  
  
  
  theta_surr_95th <- theta_surr_useful %>% group_by(dis, group_id, theta) %>% arrange(delta_rho) %>% dplyr::slice(ceiling(n() * 0.95)) %>%
    as.data.frame() %>% ungroup()
  
  
  theta_surr_95th <- theta_surr_95th %>% dplyr::group_by(group_id) %>% dplyr::mutate(max_surr95th_delta_rho = max(delta_rho)) %>% ungroup()
  theta_surr_95th_info <- distinct(theta_surr_95th, group_id, max_surr95th_delta_rho)
  
  nonlinear_group <- best_theta %>% left_join(theta_surr_95th_info, by = "group_id")
  
  nonlinearity_condition <- unique(nonlinear_group$group_id)
  
  standard_data <- df_smapc %>% filter(group_id %in% nonlinearity_condition)
  
  
  chl_nonlinear_sig_results[[num]] <- standard_data
  
  chl_theta_results[[num]] <- best_theta
  
}


##### grid cell's data show significant nonlinearity
standard_CHL_data <- bind_rows(chl_nonlinear_sig_results)
best_theta_CHL <- bind_rows(chl_theta_results)



RData_path_Nd <- "nonlinearity results file path/Nd/"

##### other variable: Nd
Nd_RData_files <- list.files(RData_path_Nd, pattern = "\\.RData$", full.names = TRUE)

Nd_nonlinear_sig_results <- list()
Nd_theta_results <- list()


for(num in seq_along(Nd_RData_files)){
  
  
  load(Nd_RData_files[num])
  
  theta_raw <- theta_out  %>% filter(i==1) 
  theta_raw = theta_raw %>% group_by(dis, group_id) %>% dplyr::mutate(delta_rho = rho-rho[which(theta==0)])
  
  theta_surr <- theta_out %>% filter(!i==1)
  theta_surr = theta_surr %>% group_by(i, group_id, dis) %>% dplyr::mutate(delta_rho = rho-rho[which(theta==0)])
  
  
  
  best_theta=theta_raw %>%
    group_by(dis, group_id) %>%
    filter(rho==max(rho)) %>%
    filter(rho>0 & theta >0) %>%
    as.data.frame()
  
  
  theta_surr_useful <- theta_surr %>% semi_join(best_theta, by= "group_id")
  
  
  
  theta_surr_95th <- theta_surr_useful %>% group_by(dis, group_id, theta) %>% arrange(delta_rho) %>% dplyr::slice(ceiling(n() * 0.95)) %>%
    as.data.frame() %>% ungroup()
  
  
  theta_surr_95th <- theta_surr_95th %>% dplyr::group_by(group_id) %>% dplyr::mutate(max_surr95th_delta_rho = max(delta_rho)) %>% ungroup()
  theta_surr_95th_info <- distinct(theta_surr_95th, group_id, max_surr95th_delta_rho)
  
  nonlinear_group <- best_theta %>% left_join(theta_surr_95th_info, by = "group_id")
  
  nonlinearity_condition <- unique(nonlinear_group$group_id)
  
  standard_data <- df_smapc %>% filter(group_id %in% nonlinearity_condition)
  
  
  Nd_nonlinear_sig_results[[num]] <- standard_data
  
  Nd_theta_results[[num]] <- best_theta
  
}


standard_Nd_data <- bind_rows(Nd_nonlinear_sig_results)
best_theta_Nd <- bind_rows(Nd_theta_results)



##### filter through nonlinearity test group data

nonlinear_test_info <- Reduce(intersect, list(standard_CHL_data$group_id, standard_Nd_data$group_id))

standard_nonlinear_data <- df_smapc %>% filter(group_id %in% nonlinear_test_info)


save(lib_n, E_smapc, sd_data_cloud_chl, standard_nonlinear_data,
     file = "data file path/predata_for_CCM_data.RData")


##### best theta for estimating causal effects
save(best_theta_CHL, best_theta_Nd, file = "data file path/best_theta.RData")






