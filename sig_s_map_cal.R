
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


#指定文件夹路径
smap_RData_path <- "/share/home/zhenl/CCM/CCM_results/S_map/CHL_affect_Nd"

# 获取所有NC文件的列表
smap_RData_files <- list.files(smap_RData_path, pattern = "\\.RData$", full.names = TRUE)
  
positive_values <- list()
negative_values <- list()
mean_medium_values <- list()



#######################################################################  一对一变量  ###############################################################################################

#历遍文件

for(num in seq_along(smap_RData_files)){
  
  load(smap_RData_files[num])
  
  
  #筛选正负值数据集
  positive_data = C_out  %>% filter(effect > 0)
  negative_data = C_out  %>% filter(effect < 0)
  
  
  #计算均值，中位数
  
  mean_medium_data = C_out %>% group_by(tp_value) %>%
    summarise(mean_effect = mean(effect, na.rm = TRUE),
              medium_effect = median(effect, na.rm = TRUE),
              plt = unique(plt), dis = unique(dis),
              group_id = unique(id),
              .groups = "drop")


  
  #导入列表
  positive_values[[num]] <- positive_data
  negative_values[[num]] <- negative_data
  mean_medium_values[[num]] <- mean_medium_data
  
  
}

CHL_effect_Nd_positive <- bind_rows(positive_values)
CHL_effect_Nd_negative <- bind_rows(negative_values)
CHL_effect_Nd_mean <- bind_rows(mean_medium_values)


save(CHL_effect_Nd_positive, CHL_effect_Nd_negative, CHL_effect_Nd_mean, 
     file = "/share/home/zhenl/CCM/CCM_results/S_map/CHL_affects_Nd_smap_sciadv_range new.RData")


