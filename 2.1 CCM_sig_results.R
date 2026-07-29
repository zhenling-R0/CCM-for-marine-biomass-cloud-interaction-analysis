
##### packages
packages=c('tidyverse','knitr','lubridate','rEDM',
           'doParallel','foreach','ggplot2', 'ggpubr', 'ggthemes', 'cowplot',
           'patchwork', 'grid', 'gridExtra','maps', 'scales', 'ggridges')

lapply(packages, require, character.only=T)


##### parallel computing parameters
cores_all=detectCores()
cores=ifelse(cores_all<9,4,cores_all)
core_type='PSOCK'

num_sample=100
num_surr=100


##### Filter grid cells which pass CCM test and significant
RData_path <- "CCM results save path/obs"

RData_files <- list.files(RData_path, pattern = "\\.RData$", full.names = TRUE)
  
sig_results <- list()

  
for(num in seq_along(RData_files)){
    
    load(RData_files[num])
    
    # separate raw data result and surrogate data results
    ccm_out_raw = ccm_out  %>% filter(i==1)
    ccm_out_surr = ccm_out %>% filter(!i==1)
    
    
    ccm_out_raw_final <- ccm_out_raw %>%
      as.data.frame() %>% group_by(group_id, dis, plt, tp_value) %>% 
      dplyr::mutate(delta_rho = rho[which(lib==max(lib))] - rho[which(lib==min(lib))])
    
    ccm_out_surr_final <- ccm_out_surr %>% as.data.frame() 
    
    surr_95th <- ccm_out_surr_final %>%  group_by(lib,plt,group_id, tp_value) %>% 
      arrange(rho) %>% dplyr::slice(ceiling(n() * 0.95)) %>% as.data.frame()

           
    # seasonal significant test
    ccm_rawe_result_delta_rho <- ccm_out_raw_final %>% filter(delta_rho > 0)
    
    ccm_result_sig_surr <- surr_95th %>% dplyr::group_by(group_id, plt, tp_value) %>% 
      dplyr::mutate(surr_rho = max(rho)) %>% ungroup()
    
    surr_95th_max_rho <- ccm_result_sig_surr %>% 
      dplyr::select(group_id, surr_rho, plt, tp_value) %>% unique()
    
    ccm_result_significant_test <- ccm_rawe_result_delta_rho %>% 
      left_join(surr_95th_max_rho, by = c("group_id", "plt", "tp_value"))
    
    ccm_sig_data <- ccm_result_significant_test %>% 
      dplyr::mutate(sig_test = rho - surr_rho) %>% filter(sig_test > 0)
    
    cause_sig_convergence <- ccm_sig_data %>% distinct(plt, delta_rho, tp_value)
    
    
    sig_results[[num]] <- cause_sig_convergence
    
    
    }


CHL_cause_Nd_sig <- bind_rows(sig_results)


##### tp filter: max_rho in which tp values
tp_results <- list()

for(num in seq_along(RData_files)){
  
  
  load(RData_files[num])
  
  # calculate delta rho
  ccm_out_raw = ccm_out  %>% filter(i==1) %>% 
    group_by(group_id, dis, plt, tp_value) %>%
    dplyr::mutate(delta_rho = rho[which(lib==max(lib))] - rho[which(lib==min(lib))]) %>% 
    ungroup()
  
  #filter best tp value
  best_tp <- ccm_out_raw %>% group_by(group_id, dis, plt) %>% 
    filter(rho==max(rho)) %>% as.data.frame()
  
  tp_results[[num]] <- best_tp
  
  
}


CHL_cause_Nd_best_tp <- bind_rows(tp_results)
CHL_cause_Nd_best_tp_final <- CHL_cause_Nd_best_tp %>% filter(tp_value <= 0)


##### CCM group for significant and tp<=0
CHL_cause_Nd_group <- inner_join(CHL_cause_Nd_sig, CHL_cause_Nd_best_tp_final, 
  by =c("group_id", "dis", "plt", "delta_rho", "tp_value"))


save(CHL_cause_Nd_group, file = "CCM_results_save_path/significant group CHL cause Nd and best tp data.RData")





