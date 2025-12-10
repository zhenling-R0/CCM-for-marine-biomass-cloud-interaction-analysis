
setwd("D://ZL/CCM/marine surface bio and SST/code/SO chl and cloud/nonlinearity result")

##### packages
packages=c('tidyverse','knitr','lubridate','rEDM','metap',
           'doParallel','foreach','imputeTS', "kableExtra",
           'ggplot2', 'ggpubr', 'ggthemes', 'cowplot',
           'customLayout', 'patchwork', 'grid', 'gridExtra',
           'usmap', 'maps', 'metap', 'scales', 'ggridges',
           'ggforce', 'ggbeeswarm')

lapply(packages, require, character.only=T)



##### parallel computing parameters
cores_all=detectCores()
cores=ifelse(cores_all<9,4,cores_all-8)
core_type='PSOCK'

num_sample=100
num_surr=100


##### load data

load("D:/ZL/CCM/marine surface bio and SST/code/SO chl and cloud/Dataset/full_SWO_cloud_chl_data_03_to_23_gapfree.RData")


data = full_SWO_cloud_chl_data_final_gapfree %>% dplyr::select("date", "lon_bin", "lat_bin", "group_id", "mean_chl_a", everything()) %>%  filter(!date == "2024-01-01")

df <- data
df$date <- format(df$date, format = "%Y-%m-%d")
df$date <- as.Date(df$date, format = "%Y-%m-%d")


dfA=df

##### normalization of variables

normFunc=function(x){(x-mean(x, na.rm = T))/sd(x, na.rm = T)}

df_smapc=dfA %>% dplyr::group_by(group_id) %>%
  mutate_at(5:ncol(.),normFunc) %>%
  ungroup()

# cloud properties data

df <- dfA

##### normalization of variables 

dfB=df
dfB_smapc=dfB %>% dplyr::group_by(group_id) %>%
  mutate_at(5:ncol(.),normFunc) %>%
  ungroup()

##### select variables for calculating theta

df_cloud_chl <- dfB_smapc %>% 
  mutate_at(vars(mean_chl_a,cloud_fraction, cloud_effective_radius, cloud_top_temperature, cloud_optical_thickness), ~{attributes(.) <- NULL; .}) %>%
  gather(key, value, -c(date, lon_bin, lat_bin,group_id))  #转为长表格



##### Function: Calculating Libsize

fn_n_lib = function(data, id){
  
  df = data %>%
    filter(group_id == id) %>%
    na.omit()
  
  n <- nrow(df)
  
  lib_out <- data.frame(group_id = id, lib_out=n) %>%
    dplyr::mutate(lib = floor(lib_out/2), pred = lib+2, star = 1)
  
  return(lib_out)
  
}

plist=list(data=list(df_smapc), id=unique(dfA$group_id)) %>%
  cross_df()

lib_n=plist %>% pmap_df(fn_n_lib)


##### Function: Determine optimal E for the system by each grid cell

fn_E_smapc=function(data,id,y){
  
  df=data %>%
    filter(group_id == id) %>%
    dplyr::select(date, y) %>%
    na.omit()
  
  df <- df[order(df$date), ]
  
  lib = lib_n %>%
    filter(group_id == id) %>%
    dplyr::select(c("star", "lib"))
  
  pred = lib_n %>%
    filter(group_id == id) %>%
    dplyr::select(c("pred", "lib_out"))
  
  
  E=EmbedDimension(dataFrame=df,
                   lib=lib,
                   pred=pred,
                   columns=y, target=y,
                   maxE=16,
                   showPlot=F)
  temp=data.frame(dis=y,E,id)
  temp
  }

plist=list(data=list(df_smapc),y=c('mean_chl_a', 'cloud_effective_radius'), id=unique(dfA$group_id)) %>%
  cross_df()


E_smapc_out=plist %>% pmap_df(fn_E_smapc)


E_smapc =E_smapc_out %>% filter(E %in% 2:6) %>%
  group_by(dis, id) %>%
  filter(rho==max(rho))  %>%
  filter(rho>0) %>%
  as.data.frame() 


useful_E_smpac_info <- distinct(E_smapc, dis, id)
useful_E_smpac_info <- rename(useful_E_smpac_info, key = dis)
useful_E_smpac_info <- rename(useful_E_smpac_info, group_id = id)

# data for generating surrogate data

df_cloud_chl_part <- semi_join(df_cloud_chl, useful_E_smpac_info, by = c("group_id", "key"))


##### Generate seasonal surrugate data

##### Function: calculate spar values for independent variables. Estimate the smooth splines to indicate potential seasonal patterns.

fn_id_spar=function(id,keys){
  

  splineres <- function(spar){
    res <- rep(0, length(x)) 
    for (i in 1:length(x)){
      mod <- smooth.spline(x[-i], y[-i], spar = spar) 
      res[i] <- predict(mod, x[i])$y - y[i]  
    }
    return(sum(res^2))
  }
  

  x=df_cloud_chl_part %>% ungroup() %>%
    filter(group_id==id & key==keys) %>%
    arrange(date) %>%
    dplyr::select(date) %>% pull() %>% as.numeric()
  

  y=df_cloud_chl_part %>% ungroup() %>%
    filter(group_id==id & key==keys) %>%
    arrange(date) %>%
    dplyr::select(value)  %>% pull() %>% as.numeric() 
  
 
  spars <- seq(0, 1.5, by = 0.1)
  

  ss <- rep(0, length(spars))
  
 
  ss=foreach(i = 1:length(spars),
             # .packages = c("rEDM","tidyverse"),
             # .export=c('num_sample','num_surr'),
             .combine=rbind,
             .inorder=FALSE)  %dopar% {
               targetCol = paste("T", i, sep = "")
               ss[i] <- splineres(spars[i])
             }
  
  spar=spars[which.min(ss)]
  data.frame(group_id=id,plt=keys,spar)
}


plist <- rename(useful_E_smpac_info, id = group_id, keys=key)


cl <- makeCluster(cores[1],type = core_type)
registerDoParallel(cl)

cloud_chl_spar=plist %>% pmap_df(fn_id_spar) #optimal spar for independent variables in each grid cell

stopCluster(cl)


##### Calculate alpha：the additive noise

yearmonth_anom <- function(t,x,spars){
  # t: date formatted with POSIXt
  # x: time-series values to compute seasonal mean and anomaly
  dmon <- as.numeric(strftime(t, format = "%m"))  
  I_use <- which(!is.na(x))  
  
  # create time indices to use for smoothing, replicating data to "wrap around"
  dmon_sm <- rep(dmon[I_use],3) + rep(c(-12,0,12),each=length(I_use))  
  x_sm <- rep(x[I_use],3)
  xsp <- smooth.spline(dmon_sm, y = x_sm, w = NULL,
                       spar = spars, cv = NA,
                       all.knots = TRUE,keep.data = TRUE, df.offset = 0)
  xbar <- data.frame(t=t,dmon=dmon) %>%
    left_join(data.frame(dmon=xsp$x,xbar=xsp$y),by='dmon') %>%
    dplyr::select(xbar)
  out = data.frame(t=t,mean=xbar,anomaly=(x - xbar))
  names(out) <- c('date','mean','anomaly')
  return(out)
}

fn_anomaly=function(id,plts){
  vec_t=df_cloud_chl_part %>%
    ungroup() %>%
    filter(group_id==id & key==plts) %>%
    arrange(date) %>%
    dplyr::select(date) %>% pull()
  
  vec_x=df_cloud_chl_part %>%
    ungroup() %>%
    filter(group_id==id & key==plts) %>%
    arrange(date) %>%
    dplyr::select(value) %>% pull()
  
  spars=cloud_chl_spar %>% filter(group_id==id & plt==plts) %>%
    dplyr::select(spar) %>% pull()
  
  df_9=yearmonth_anom(vec_t,vec_x,spars)
  sd=sd(df_9$anomaly,na.rm=TRUE)
  data.frame(id,plt=plts,spar=spars,sd=sd)
}

plist <- rename(useful_E_smpac_info, id = group_id, plts=key)

sd_data_cloud_chl=plist %>% pmap_df(fn_anomaly)  


##### Function: generate surrogate data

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
                  T_period = 12,
                  num_surr = num_surr,
                  alpha = alpha) %>%
    as.data.frame()
  
  df=df %>% dplyr::select(-"plt")
  surrA=bind_cols(df,surr_data)
}



##### Filter feature group

chl_info <- useful_E_smpac_info %>% filter(key=="mean_chl_a")
CER_info <- useful_E_smpac_info %>% filter(key=="cloud_effective_radius")


chl_group <- df_smapc %>% semi_join(chl_info, by = "group_id") %>% select("date", "lon_bin", "lat_bin", "group_id", "mean_chl_a")
CER_group <- df_smapc %>% semi_join(CER_info, by = "group_id") %>% select("date", "lon_bin", "lat_bin", "group_id", "cloud_effective_radius")



save(lib_n, E_smapc, df_cloud_chl_part, sd_data_cloud_chl, df_smapc, useful_E_smpac_info, chl_group, CER_group,
     file = "D://ZL/CCM/marine surface bio and SST/code/SO chl and cloud/nonlinearity result/predata for nonlinearity.RData")


##### Function: Nonlinearity test by S-map with seasonal surrogate data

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

#according the grid cells output results

group_info <- unique(CER_group$group_id)

for (group in group_info) {
  
  
  df <- CER_group %>% filter(group_id == group)
  
  df<- df[order(df$date), ]
  
  plist=list(data=list(df),id=unique(df$group_id),
             dis=c('cloud_effective_radius'),
             theta=c(0, 0.01, 0.1, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4,
                     5, 6, 7, 8, 9)) %>% cross_df()
  
  cl <- makeCluster(cores[1],type = core_type)
  registerDoParallel(cl)
  
  output_path <- "D://ZL/CCM/marine surface bio and SST/code/SO chl and cloud/nonlinearity result/"
  
  theta_out=foreach(j = 1:nrow(plist),
                    .packages = c("rEDM","tidyverse",'lubridate'),
                    .combine=rbind,
                    .inorder=FALSE)  %dopar% {
                      theta_out=plist[j,] %>% pmap_df(fn_theta_justY_surr)
                    }
  
  file_name <- paste0("Group_", group, "_", "CER", ".RData")
  save(df, theta_out, file = file.path(output_path, file_name))
  
  rm(theta_out, plist, df)
  gc()
  NULL
  
  stopCluster(cl)
  
}


##### Filter grid cells which pass the Nonlinearity test & Filter best theta: prepare for estimating causal effects by multivariate S-map


RData_path <- "D://ZL/CCM/marine surface bio and SST/code/SO chl and cloud/nonlinearity result/CER"  # changes according to the RData file names

RData_files <- list.files(RData_path, pattern = "\\.RData$", full.names = TRUE)


nonlinear_sig_results <- list() 
theta_results <- list()


for(num in seq_along(RData_files)){
  
  
  load(RData_files[num])
  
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

           
  nonlinear_sig_results[[num]] <- standard_data
           theta_results[[num]] <- best_theta
  
}


# grid cell's data pass Nonlinearity test

standard_chl_data <- bind_rows(nonlinear_sig_results)
standard_CER_data <- bind_rows(nonlinear_sig_results)


save(lib_n, E_smapc, sd_data_cloud_chl, standard_chl_data, standard_CER_data,
     file = "D://ZL/CCM/marine surface bio and SST/code/SO chl and cloud/CCM result/predata for CCM.RData")



# best theta for estimating causal effects

chl_best_theta <- bind_rows(theta_results)
CER_best_theta <- bind_rows(theta_results)

save(chl_best_theta, CF_best_theta, CER_best_theta, file = "best_theta_result.RData")







