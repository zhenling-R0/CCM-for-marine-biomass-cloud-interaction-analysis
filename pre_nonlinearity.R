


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

load("/share/home/zhenl/CCM/Dataset/CHL_Nd_ocean_fulldata_sciadv_range_new.RData")



#处理数据

df <- CHL_Nd_ocean_fulldata_new 


#cloud为果
dfA=df

## normalization of variables 标准化
normFunc=function(x){(x-mean(x, na.rm = T))/sd(x, na.rm = T)}

df_smapc=dfA %>% dplyr::group_by(group_id) %>%
  mutate_at(5:ncol(.),normFunc) %>%
  ungroup()

# 加载云相关数据

df <- dfA

# normalization of variables 标准化
dfB=df
dfB_smapc=dfB %>% dplyr::group_by(group_id) %>%
  mutate_at(5:ncol(.),normFunc) %>%
  ungroup()

#选择变量用于计算theta值
df_cloud_chl <- dfB_smapc %>% 
  mutate_at(vars(mean_chl_a,Nd), ~{attributes(.) <- NULL; .}) %>%
  gather(key, value, -c(date, lon_bin, lat_bin,group_id))  #转为长表格



#计算有效数据量,并计算lib和pred的取值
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


#E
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

#全区域E值输出（范围：1-20）
E_smapc_out=plist %>% pmap_df(fn_E_smapc)

#选出2-6中的最大E值 cloud_top_temperature
E_smapc =E_smapc_out %>% filter(E %in% 2:9) %>%
  group_by(dis, id) %>%
  filter(rho==max(rho))  %>%
  filter(rho>0) %>%
  as.data.frame() 


useful_E_smpac_info <- distinct(E_smapc, dis, id)
useful_E_smpac_info <- rename(useful_E_smpac_info, key = dis)
useful_E_smpac_info <- rename(useful_E_smpac_info, group_id = id)


df_cloud_chl_part <- semi_join(df_cloud_chl, useful_E_smpac_info, by = c("group_id", "key"))


fn_id_spar=function(id,keys){
  
  #splineres函数用于计算去除一个元素i后mod预测结果和实际观测值的误差平方和
  splineres <- function(spar){
    res <- rep(0, length(x)) #构建初始向量，长度与输入变量x一致
    for (i in 1:length(x)){
      mod <- smooth.spline(x[-i], y[-i], spar = spar) #排除一个元素i，构建样条模型
      res[i] <- predict(mod, x[i])$y - y[i]  #将样条模型mod的运算结果减去实际观测值，得到误差
    }
    return(sum(res^2))
  }
  
  #选择df_cloud/df_chl数据中符合条件的date  
  x=df_cloud_chl_part %>% ungroup() %>%
    filter(group_id==id & key==keys) %>%
    arrange(date) %>%
    dplyr::select(date) %>% pull() %>% as.numeric()
  
  #选择df_cloud/df_chl数据中符合条件的value  
  y=df_cloud_chl_part %>% ungroup() %>%
    filter(group_id==id & key==keys) %>%
    arrange(date) %>%
    dplyr::select(value)  %>% pull() %>% as.numeric() 
  
  #设定平滑参数值，范围为：0-1.5，间隔为0.1  
  spars <- seq(0, 1.5, by = 0.1)
  
  #构建初始向量ss，长度和spars【平滑参数值】长度一致
  ss <- rep(0, length(spars))
  
  #计算0-1.5【间隔0.1】的参数下，样条平方误差的最小值对应的参数（spar）  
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
cloud_chl_spar=plist %>% pmap_df(fn_id_spar) #不同云参数在每个网格点的最优spar参数值
stopCluster(cl)


yearmonth_anom <- function(t,x,spars){
  # t: date formatted with POSIXt
  # x: time-series values to compute seasonal mean and anomaly
  dmon <- as.numeric(strftime(t, format = "%m"))  #提取一年中的第几个月
  I_use <- which(!is.na(x))  #筛选出非缺失值的索引向量
  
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

sd_data_cloud_chl=plist %>% pmap_df(fn_anomaly)  #同时迭代多个参数，并将结果储存为数据框



##################################################################### 数据筛选（E有效组） ########################################################################

#filter feature group
chl_info <- useful_E_smpac_info %>% filter(key=="mean_chl_a")
Nd_info <- useful_E_smpac_info %>% filter(key=="Nd")


chl_group <- df_smapc %>% semi_join(chl_info, by = "group_id") %>% dplyr::select("date", "lon_bin", "lat_bin", "group_id", "mean_chl_a")
Nd_group <- df_smapc %>% semi_join(Nd_info, by = "group_id") %>% dplyr::select("date", "lon_bin", "lat_bin", "group_id", "Nd")



save(lib_n, E_smapc, df_cloud_chl_part, sd_data_cloud_chl, df_smapc, useful_E_smpac_info, chl_group,Nd_group,
     file = "/share/home/zhenl/CCM/Dataset/predata for nonlinearity CHL and Nd_sciadv_range_new_filterSAZ.RData")


