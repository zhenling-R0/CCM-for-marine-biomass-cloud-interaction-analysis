
# packages
packages=c('tidyverse','knitr','lubridate','rEDM',
           'doParallel','foreach','ggplot2', 'ggpubr', 'ggthemes', 'cowplot',
           'patchwork', 'grid', 'gridExtra','maps', 'scales', 'ggridges')

lapply(packages, require, character.only=T)


# parallel computing parameters
cores_all=detectCores()
cores=ifelse(cores_all<9,4,cores_all)
core_type='PSOCK'

num_sample=100
num_surr=100



load("/share/home/zhenl/CCM/Dataset/predata_for_CCM_sciadv_range_new.RData")
load("/share/home/zhenl/CCM/Dataset/best_theta_result_sciadv_range_new.RData")

load("/share/home/zhenl/CCM/CCM_results/significant group CHL cause Nd and best tp sciadv range new filterSAZ.RData")



######################################################### rbind E and theta ##############################################################################

E_smapc <- rename(E_smapc, group_id = id)


CHL_E <- E_smapc %>% filter(dis == 'mean_chl_a')
Nd_E <- E_smapc %>% filter(dis == 'Nd')

CHL_cause_Nd_ccm_info <- unique(CHL_cause_Nd_group$group_id)


standard_CHL_cause_Nd <- standard_nonlinear_data %>% filter(group_id %in% CHL_cause_Nd_ccm_info)


CHL_effect_Nd_smap_data <- standard_CHL_cause_Nd %>% left_join(Nd_E, by = "group_id") %>% left_join(best_theta_Nd, by = "group_id") %>% 
  dplyr::select(c('date', 'lon_bin', 'lat_bin', 'group_id', 'mean_chl_a', 'Nd', 'E', 'theta'))




save(CHL_effect_Nd_smap_data, E_smapc, lib_n, best_theta_CHL, best_theta_Nd,
     file = "/share/home/zhenl/CCM/CCM_results/S_map/prepare for s_map data CHL long trends impact Nd sciadv range.RData")




############################################################## Effect strength ################################################################################
best_theta <- best_theta_Nd


fn_n_lib = function(data){
  
  df = data
  
  n <- nrow(df)
  
  lib_out <- data.frame(lib_out=n) %>%
    dplyr::mutate(lib = floor(lib_out/2), pred = lib+2, star = 1)
  
  return(lib_out)
  
}


fn_smapc=function(data,id,plt,dis,tp_value){
  
  E=E_smapc[E_smapc[,'group_id']==id & E_smapc[,'dis']==dis,'E']
  
  df=data %>% filter(group_id==id) %>%
    dplyr::mutate(plt_tp = lag(.data[[plt]], -tp_value)) %>%
    filter(!(is.na(plt_tp))) %>%
    select(date,all_of(dis),plt_tp) %>%
    na.omit()
  
  df <- df[order(df$date), ]
  
  M <- nrow(df)
  
  embed_1=Embed(dataFrame = df, E = E, tau = -1, columns = dis )
  
  dataFrame = cbind(df[E:M, 'date'],df[E:M, dis],
                    embed_1[E:M, 1:(E-1)], df[E:M, 'plt_tp'] ) %>% as.data.frame()
  
  names(dataFrame)=c('date',dis,letters[1:(E-1)],plt)
  
  dataFrame <- dataFrame[order(dataFrame$date), ]
  
  columns = paste(paste(letters[1:(E-1)],collapse =' '), plt ,
                  sep=' ')
  
  m <- nrow(dataFrame)
  
  lib = fn_n_lib(data = dataFrame)  %>% dplyr::select(c("star", "lib"))
  pred = fn_n_lib(data = dataFrame) %>% dplyr::select(c("pred", "lib_out"))
  
  
  theta = best_theta[best_theta$group_id==id & best_theta$dis==dis, "theta"]
  
  smap = SMap(dataFrame = dataFrame,
              embedded = TRUE,
              columns = columns,
              target = dis,
              lib = lib,
              pred=pred,
              theta=theta,
              Tp = 1,
              E = E)
  smapc_df=smap$coefficients[c(1,2+E)]
  
  names(smapc_df)=c('date','effect')
  smapc_df=smapc_df %>%
    mutate(date=lubridate::as_date(date,
                                   origin = lubridate::origin)) %>%
    mutate(dis=dis,id=id, plt=plt,E=E, tp_value=tp_value)
  
  return(smapc_df)
  
}



group_info <- unique(CHL_effect_Nd_smap_data$group_id)


for(group in group_info){
  
  A_data = CHL_effect_Nd_smap_data %>% filter(group_id==group)
  
  plist=list(data=list(A_data),
             id=unique(A_data$group_id),
             dis=c('Nd'),
             plt=c('mean_chl_a'),
             tp_value = -2:0) %>% cross_df()
  
  
  
  cl <- makeCluster(cores[1],type = core_type)
  registerDoParallel(cl)
  
  output_path <- "/share/home/zhenl/CCM/CCM_results/S_map/CHL_affect_Nd/"
  
  C_out=foreach(i = 1:nrow(plist),
                .packages = c("rEDM","tidyverse","lubridate"),
                .combine=rbind,
                .export='best_theta',
                .inorder=FALSE)  %dopar% {
                  C_out=plist[i,] %>% pmap_df(fn_smapc)
                }
  
  file_name <- paste0("Group_", group, "_", "CHL_affect_Nd_smap_sciadv_range", ".RData")
  save(C_out, file = file.path(output_path, file_name))
  
  rm(C_out, plist, A_data)
  gc()
  NULL
  
  stopCluster(cl)
  
}







