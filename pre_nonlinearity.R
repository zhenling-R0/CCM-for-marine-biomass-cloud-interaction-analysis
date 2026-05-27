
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


##### load data
load("your file path/Dataset_names.RData")

df <- CHL_Nd_ocean_fulldata_new 
dfA=df


##### normalization of variables 
normFunc=function(x){(x-mean(x, na.rm = T))/sd(x, na.rm = T)}

df_smapc=dfA %>% dplyr::group_by(group_id) %>%
  mutate_at(5:ncol(.),normFunc) %>%
  ungroup()


##### filter cloud properties data
dfB=df


##### normalization of variables
dfB_smapc=dfB %>% dplyr::group_by(group_id) %>%
  mutate_at(5:ncol(.),normFunc) %>%
  ungroup()


##### select variables for calculating theta
df_cloud_chl <- dfB_smapc %>% 
  mutate_at(vars(mean_chl_a,Nd), ~{attributes(.) <- NULL; .}) %>%
  gather(key, value, -c(date, lon_bin, lat_bin,group_id))  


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
                   maxE=12,
                   showPlot=F)
  temp=data.frame(dis=y,E,id)
  temp
}

plist=list(data=list(df_smapc),y=c('mean_chl_a', 'Nd'), id=unique(dfA$group_id)) %>%
  cross_df()

E_smapc_out=plist %>% pmap_df(fn_E_smapc)

E_smapc =E_smapc_out %>% filter(E %in% 2:9) %>%
  group_by(dis, id) %>%
  filter(rho==max(rho))  %>%
  filter(rho>0) %>%
  as.data.frame() 

useful_E_smpac_info <- distinct(E_smapc, dis, id)
useful_E_smpac_info <- rename(useful_E_smpac_info, key = dis)
useful_E_smpac_info <- rename(useful_E_smpac_info, group_id = id)


##### filter data for generating surrogate data
df_cloud_chl_part <- semi_join(df_cloud_chl, useful_E_smpac_info, by = c("group_id", "key"))


##### Generate seasonal surrugate data

##### Function: calculate spar values for independent variables. Estimate the smooth splines to indicate potential seasonal patterns.
fn_id_spar=function(id,keys){
  
  #splineres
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

cloud_chl_spar=plist %>% pmap_df(fn_id_spar) 

stopCluster(cl)


##### Calculate alpha：the additive noise
yearmonth_anom <- function(t,x,spars){
  # t: date formatted with POSIXt
  # x: time-series values to compute seasonal mean and anomaly
  dmon <- as.numeric(strftime(t, format = "%m"))  
  I_use <- which(!is.na(x))  
  
  # create time indices to use for smoothing, replicating data to "wrap around"
  dmon_sm <- rep(dmon[I_use],3) + rep(c(-7,0,7),each=length(I_use))  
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



##################################################################### Filter valid E ########################################################################

##### filter feature group
chl_info <- useful_E_smpac_info %>% filter(key=="mean_chl_a")
Nd_info <- useful_E_smpac_info %>% filter(key=="Nd")


chl_group <- df_smapc %>% semi_join(chl_info, by = "group_id") %>% dplyr::select("date", "lon_bin", "lat_bin", "group_id", "mean_chl_a")
Nd_group <- df_smapc %>% semi_join(Nd_info, by = "group_id") %>% dplyr::select("date", "lon_bin", "lat_bin", "group_id", "Nd")



save(lib_n, E_smapc, df_cloud_chl_part, sd_data_cloud_chl, df_smapc, useful_E_smpac_info, chl_group,Nd_group,
     file = "save data file path/predata for nonlinearity data.RData")


