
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


load("/share/home/zhenl/CCM/Dataset/predata for nonlinearity CHL and Nd_sciadv_range_new_filterSAZ.RData")


############################################################ 筛选出significant and  seasonal group ##################################################

RData_path_chl <- "/share/home/zhenl/CCM/nonlinearity/CHL/"

# 获取所有NC文件的列表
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



standard_CHL_data <- bind_rows(chl_nonlinear_sig_results)
best_theta_CHL <- bind_rows(chl_theta_results)



RData_path_Nd <- "/share/home/zhenl/CCM/nonlinearity/Nd/"

# 获取所有NC文件的列表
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
     file = "/share/home/zhenl/CCM/Dataset/predata_for_CCM_sciadv_range_new.RData")



save(best_theta_CHL, best_theta_Nd, file = "/share/home/zhenl/CCM/Dataset/best_theta_result_sciadv_range_new.RData")






