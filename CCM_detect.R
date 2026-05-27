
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

load("/share/home/zhenl/CCM/Dataset/predata_for_CCM_sciadv_range_new.RData")


################################################################# surrogate data ###############################################################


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





#加载数据
df_smapc = standard_nonlinear_data


# 加载生成surrogate数据的变量（扣除果变量）
dfB_smapc <- df_smapc %>% dplyr::select(-c('Nd'))



################################################################ surrugate CCM ####################################################################################


#CCM 寻tp

fn_surr_ccm=function(data,id,x,y,tp_value){
  
  df=data %>%
    filter(group_id==id) %>%
    dplyr::select(date,x,y)
  
  df <- df[order(df$date), ]
  
  E=E_smapc[E_smapc[,'id']==id & E_smapc[,'dis']==y,'E']
  
  surr_data <- fn_surr_data(B_data,id,x,0)
  
  all_data <- df %>% left_join(surr_data,by="date")
  
  names(all_data) = c("date", 'V1', y, paste0("V", 2:(num_surr+1)))
  
  
  m=nrow(all_data) %>% as.data.frame()
  
  
  rho_surr <- NULL
  
  for (i in 1:(num_surr+1)) {
    targetCol = paste("V", i, sep = "")
    ccm_out = CCM(dataFrame = all_data, E = E, Tp = tp_value,
                  columns = y,
                  target = targetCol,
                  libSizes = "10 120 10",
                  random=T,
                  sample = num_sample,
                  seed=2024)
    col = paste(y, ":", targetCol, sep = "")  #串联两个字符
    dat=ccm_out %>% dplyr::select(LibSize,col)
    names(dat)=c("lib","rho")
    test1=mutate(dat,i=i,dis=y,plt=x,E=E,
                 tp_value=tp_value,group_id=id)
    rho_surr <- rbind(rho_surr,test1)
    
  }
  rho_surr
}



group_info <- unique(df_smapc$group_id)

for(group in group_info){
  
  A_data = df_smapc %>% filter(group_id==group)
  B_data = A_data %>% dplyr::select(-c('Nd'))

plist=list(data=list(A_data),
           id=unique(A_data$group_id),
           y=c('Nd'),
           x=c('mean_chl_a'), 
           tp_value=-2:2) %>% cross_df()


#原始数据+surrogate数据的结果

cl <- makeCluster(cores[1],type = core_type)
registerDoParallel(cl)


output_path <- "/share/home/zhenl/CCM/CCM_results/obs_1323/"

ccm_out=foreach(j = 1:nrow(plist),
                .packages = c("rEDM","tidyverse"),
                .combine=rbind,
                # .export='num_sample',
                .inorder=FALSE)  %dopar% {
                  ccm_out=plist[j,] %>% pmap_df(fn_surr_ccm)
                }

file_name <- paste0("Group_", group, "_", "Nd", ".RData")
save(ccm_out, file = file.path(output_path, file_name))


rm(ccm_out, plist, A_data, B_data)
gc()
NULL

stopCluster(cl)

}


