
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


#读取数据

load("/share/home/zhenl/CCM/Dataset/predata for nonlinearity CHL and Nd_sciadv_range_new_filterSAZ.RData")



#################################################################### S-map 检验非线性 #############################################################################

#surrogate data

fn_surr_data=function(data,id,plts, tp_value){
  df=data %>%
    filter(group_id==id) %>%
    mutate(plt=lag(.data[[plts]],-tp_value)) %>%
    filter(!(is.na(plt))) %>%
    dplyr::select(date,"plt")
  
  df<- df[order(df$date), ]
  
  alpha=sd_data_cloud_chl %>% filter(id==id & plt==plts) %>%
    dplyr::select(sd) %>% pull()
  
  set.seed(2024)
  surr_data=
    SurrogateData(unlist(df[,"plt"]), 
                  method = "seasonal",
                  T_period = 7,
                  num_surr = num_surr,
                  alpha = alpha) %>%
    as.data.frame()
  
  df=df %>% dplyr::select(-"plt")
  surrA=bind_cols(df,surr_data)
}



fn_theta_justY_surr=function(data, id, dis, theta){
  
  E=E_smapc[E_smapc[,'id']==id & E_smapc[,'dis']==dis,'E']
  
  df=data %>%
    filter(group_id==id) %>%
    dplyr::select(date,dis)
  
  df<- df[order(df$date), ]
  
  
  lib = lib_n %>%
    filter(group_id==id) %>%
    dplyr::select(c("star", "lib"))
  
  pred = lib_n %>%
    filter(group_id==id) %>%
    dplyr::select(c("pred", "lib_out"))
  
  surr_data <- fn_surr_data(data,id,dis,0)
  
  all_data <- df %>% left_join(surr_data,by="date") %>% arrange(date)
  
  names(all_data) = c("date", "V1", paste0("V", 2:(num_surr+1)))
  
  
  m=nrow(all_data) %>% as.data.frame()
  
  
  theta_surr <- NULL
  
  for (i in 1:(num_surr+1)) {
    targetCol = paste("V", i, sep = "")
      rho_theta = PredictNonlinear(dataFrame = all_data,
                               embedded = FALSE,
                               columns = targetCol,
                               target = 'V1',
                               Tp=1,
                               theta=theta,
                               lib=lib,
                               pred=pred,
                               showPlot = FALSE,
                               E = E)
      test1=mutate(rho_theta,i=i, dis=dis, group_id=id, theta=theta)

    theta_surr= rbind(theta_surr, test1)
    
    
  }
  
  theta_surr
  
}



group_info <- unique(chl_group$group_id)

for (group in group_info) {
  
  
  df <- chl_group %>% filter(group_id == group)
  
  df<- df[order(df$date), ]
  
  plist=list(data=list(df),id=unique(df$group_id),
             dis=c('mean_chl_a'),
             theta=c(0, 0.01, 0.1, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4,
                     5, 6, 7, 8, 9)) %>% cross_df()
  
  cl <- makeCluster(cores[1],type = core_type)
  registerDoParallel(cl)
  
  output_path <- "/share/home/zhenl/CCM/nonlinearity/CHL/"
  
  #将寻theta函数历遍全数据
  theta_out=foreach(j = 1:nrow(plist),
                    .packages = c("rEDM","tidyverse",'lubridate'),
                    .combine=rbind,
                    .inorder=FALSE)  %dopar% {
                      theta_out=plist[j,] %>% pmap_df(fn_theta_justY_surr)
                    }
  
  file_name <- paste0("Group_", group, "_", "CHL", ".RData")
  save(df, theta_out, file = file.path(output_path, file_name))
  
  rm(theta_out, plist, df)
  gc()
  NULL
  
  stopCluster(cl)
  
}
  
  
  









