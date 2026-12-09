#######分层-年龄###
setwd("E:/R")
pacman::p_load(plyr,tidyr,ggplot2,tsModel,
               reshape2,mgcv,stringr,epiDisplay,
               splines,zoo,survival,fst,dplyr,
               ggsci,latex2exp,RColorBrewer)
load("./HFMD_14-20年casecross.rdata")
#######  prs -- 病例交叉分析（条件logistic回归）  ############

{
  # names(cases_02)
  
  ### 生成平均滞后
  IQR(data_02$prs_lag0,na.rm = T)
  
  cases_03 <- data_02 %>%
    mutate(prs_lag01 = (prs_lag0 + prs_lag1)/2,
           prs_lag02 = (prs_lag0 + prs_lag1 + prs_lag2)/3,
           prs_lag03 = (prs_lag0 + prs_lag1 + prs_lag2 + prs_lag3)/4)
  
  
  ### reshape
  names(cases_03)
  cases_04 <- reshape2::melt(cases_03,
                             id=c(names(cases_03)[c(1:102,118:154)]),
                             measure.vars=c(names(cases_03)[-c(1:102,118:154)]))
  names(cases_04)[c(140:141)]=c('lag','value')
  cases_04$lag <- gsub("prs_","",cases_04$lag)
  unique(cases_04$lag)
  
  
  #### main model 
  cases_04$case <- as.numeric(ifelse(cases_04$case == "onset",1,0))
  table(cases_04$case);str(cases_04$case)
  
  model.1 <- ddply(cases_04, .(lag, AgeGroup), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 10) + strata(case_id) +
               as.factor(holiday) + ns(rhu_lag0, df = 3) +
               ns(ssd_lag0, df = 3) + ns(win_lag0, df = 3) +
               ns(pre_lag0, df = 3) + ns(mintmp_lag0, df = 3),
             na.action = na.omit,
             data = df)
    }, error = function(e) return(NULL))
    
    if (is.null(fit)) return(NULL)
    
    coef   <- summary(fit)$coefficients[1, 1]
    se     <- summary(fit)$coefficients[1, 3]
    or     <- summary(fit)$conf.int[1, 1]
    lower  <- summary(fit)$conf.int[1, 3]
    upper  <- summary(fit)$conf.int[1, 4]
    er     <- (or - 1) * 100
    lower2 <- (lower - 1) * 100
    upper2 <- (upper - 1) * 100
    p      <- summary(fit)$coef[1, 5]
    
    or.95ci <- paste0(round(or, 2), " (", round(lower, 2), ", ", round(upper, 2), ")", ", p =", format.pval(p, digits = 3))
    er.95ci <- paste0(round(er, 2), " (", round(lower2, 2), ", ", round(upper2, 2), ")", ", p =", format.pval(p, digits = 3))
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, AgeGroup = unique(df$AgeGroup))
  })
  
   #write.csv(model.1, file = "surface pressure OR_age.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  # 设置因子顺序
  model.1$lag <- factor(model.1$lag, levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5",
                                                "lag6", "lag7", "lag8", "lag9","lag10", "lag11",
                                                "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
  
  # 设置性别为因子
  model.1$AgeGroup <- factor(model.1$AgeGroup, levels = c("0-1", "2-3",">3"), labels = c("0-1y", "2-3y",">3y"))
  
  # 定义位置调整对象
  pd <- position_dodge(width = 0.4)
  
  p1 <- ggplot(model.1, aes(x = lag, y = or, color = AgeGroup)) +
    geom_point(size = 4, shape = 16, position = pd) + # 稍微增加点的大小
    geom_errorbar(aes(ymin = lower, ymax = upper), 
                  width = 0.4, linewidth = 1.5, position = pd) + # 增加linewidth使误差线更粗
    geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
    labs(
      title = expression(paste("Surface Pressure ")),
      y = "OR",
      x = "Day(s)"
    ) +
    theme_bw(base_size = 20) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 36,family = "sans"),
      axis.title.x = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
      axis.title.y = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
      axis.text.x = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
      axis.text.y = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
      legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
      legend.direction = "vertical", # 设置图例方向为垂直
      legend.title = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.text = element_text(face = "bold", size = 24,family = "sans") # 修改图例文本样式
      
    ) +
    scale_color_manual(values = c("#2B8CBE", "#EF79A1", "#66CC99")) +  # 蓝色代表男性，粉红代表女性
    scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
  
  
 # "#8A2BE2", "#9400D3", "#800080"
  
  # 导出图片
  #ggsave("./Lag_Response_plot_surface_pressure_age.tiff", plot = p1, device = "tiff", width = 14, height = 7, units = "in", dpi = 300) 
  
  
  
} 


#######  pre-- 病例交叉分析（条件logistic回归）  ############
{
  # names(cases_02)
  
  ### 生成平均滞后
  IQR(data_02$pre_lag0,na.rm = T)
  
  cases_03 <- data_02 %>%
    mutate(pre_lag01 = (pre_lag0 + pre_lag1)/2,
           pre_lag02 = (pre_lag0 + pre_lag1 + pre_lag2)/3,
           pre_lag03 = (pre_lag0 + pre_lag1 + pre_lag2 + pre_lag3)/4)
  
  
  ### reshape
  names(cases_03)
  cases_04 <- reshape2::melt(cases_03,
                             id=c(names(cases_03)[c(1:117,133:154)]),
                             measure.vars=c(names(cases_03)[-c(1:117,133:154)]))
  names(cases_04)[c(140:141)]=c('lag','value')
  cases_04$lag <- gsub("pre_","",cases_04$lag)
  unique(cases_04$lag)
  
  
  #### main model 
  cases_04$case <- as.numeric(ifelse(cases_04$case == "onset",1,0))
  table(cases_04$case);str(cases_04$case)
  
  model.2 <- ddply(cases_04, .(lag, AgeGroup), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 1) + strata(case_id) +
               as.factor(holiday) + ns(rhu_lag0,df=3)  +
               ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  +
               ns(prs_lag0,df=3)  +ns(mintmp_lag0,df=3),
             na.action = na.omit,
             data = df)
    }, error = function(e) return(NULL))
    
    if (is.null(fit)) return(NULL)
    
    coef   <- summary(fit)$coefficients[1, 1]
    se     <- summary(fit)$coefficients[1, 3]
    or     <- summary(fit)$conf.int[1, 1]
    lower  <- summary(fit)$conf.int[1, 3]
    upper  <- summary(fit)$conf.int[1, 4]
    er     <- (or - 1) * 100
    lower2 <- (lower - 1) * 100
    upper2 <- (upper - 1) * 100
    p      <- summary(fit)$coef[1, 5]
    
    or.95ci <- paste0(round(or, 2), " (", round(lower, 2), ", ", round(upper, 2), ")", ", p =", format.pval(p, digits = 3))
    er.95ci <- paste0(round(er, 2), " (", round(lower2, 2), ", ", round(upper2, 2), ")", ", p =", format.pval(p, digits = 3))
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, AgeGroup = unique(df$AgeGroup))
  })
 #write.csv(model.2, file = "precipitation OR-age.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names(model.2)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.2$lag <- factor(model.2$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    # 设置性别为因子
    model.2$AgeGroup <- factor(model.2$AgeGroup, levels = c("0-1", "2-3",">3"), labels = c("0-1y", "2-3y",">3y"))
    
    # 定义位置调整对象
    pd <- position_dodge(width = 0.4)
    
    p2 <- ggplot(model.2, aes(x = lag, y = or, color = AgeGroup)) +
      geom_point(size = 4, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.4, linewidth = 1.5, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Precipitation ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 20) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 36,family = "sans"),
        axis.title.x = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.title.y = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.text.x = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        axis.text.y = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text = element_text(face = "bold", size = 24,family = "sans") # 修改图例文本样式
        
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1", "#66CC99")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_precipitation-age.tiff", plot = p2, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
} 

#######  win-- 病例交叉分析（条件logistic回归）  ############
{
  # names(cases_02)
  
  ### 生成平均滞后
  IQR(data_02$win_lag0,na.rm = T)
  
  cases_03 <- data_02 %>%
    mutate(win_lag01 = (win_lag0 + win_lag1)/2,
           win_lag02 = (win_lag0 + win_lag1 + win_lag2)/3,
           win_lag03 = (win_lag0 + win_lag1 + win_lag2 + win_lag3)/4)
  
  
  ### reshape
  names(cases_03)
  cases_04 <- reshape2::melt(cases_03,
                             id=c(names(cases_03)[c(1:132,148:154)]),
                             measure.vars=c(names(cases_03)[-c(1:132,148:154)]))
  names(cases_04)[c(140:141)]=c('lag','value')
  cases_04$lag <- gsub("win_","",cases_04$lag)
  unique(cases_04$lag)
  
  
  #### main model 
  cases_04$case <- as.numeric(ifelse(cases_04$case == "onset",1,0))
  table(cases_04$case);str(cases_04$case)
  
  model.3 <- ddply(cases_04, .(lag, AgeGroup), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 1) + strata(case_id) +
               as.factor(holiday) + ns(rhu_lag0,df=3)  +
               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  +
               ns(prs_lag0,df=3)  + ns(mintmp_lag0,df=3),
             na.action = na.omit,
             data = df)
    }, error = function(e) return(NULL))
    
    if (is.null(fit)) return(NULL)
    
    coef   <- summary(fit)$coefficients[1, 1]
    se     <- summary(fit)$coefficients[1, 3]
    or     <- summary(fit)$conf.int[1, 1]
    lower  <- summary(fit)$conf.int[1, 3]
    upper  <- summary(fit)$conf.int[1, 4]
    er     <- (or - 1) * 100
    lower2 <- (lower - 1) * 100
    upper2 <- (upper - 1) * 100
    p      <- summary(fit)$coef[1, 5]
    
    or.95ci <- paste0(round(or, 2), " (", round(lower, 2), ", ", round(upper, 2), ")", ", p =", format.pval(p, digits = 3))
    er.95ci <- paste0(round(er, 2), " (", round(lower2, 2), ", ", round(upper2, 2), ")", ", p =", format.pval(p, digits = 3))
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, AgeGroup = unique(df$AgeGroup))
  })
  
 # write.csv(model.3, file = "win OR-age.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names(model.3)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.3$lag <- factor(model.3$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    
    model.3$AgeGroup <- factor(model.3$AgeGroup, levels = c("0-1", "2-3",">3"), labels = c("0-1y", "2-3y",">3y"))
    
    
    # 绘制误差条图
    
    p3 <- ggplot(model.3, aes(x = lag, y = or, color = AgeGroup)) +
      geom_point(size = 4, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.4, linewidth = 1.5, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Wind Speed ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 20) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 36,family = "sans"),
        axis.title.x = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.title.y = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.text.x = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        axis.text.y = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text = element_text(face = "bold", size = 24,family = "sans") # 修改图例文本样式
        
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1", "#66CC99")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_win-age.tiff", plot = p3, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
 
} 


#######  mintmp-- 病例交叉分析（条件logistic回归）  ############
{
  # names(cases_02)
  
  ### 生成平均滞后
  IQR(data_02$mintmp_lag0,na.rm = T)
  
  cases_03 <- data_02 %>%
    mutate(mintmp_lag01 = (mintmp_lag0 + mintmp_lag1)/2,
           mintmp_lag02 = (mintmp_lag0 + mintmp_lag1 + mintmp_lag2)/3,
           mintmp_lag03 = (mintmp_lag0 + mintmp_lag1 + mintmp_lag2 + mintmp_lag3)/4)
  
  
  ### reshape
  names(cases_03)
  cases_04 <- reshape2::melt(cases_03,
                             id=c(names(cases_03)[c(1:42,58:154)]),
                             measure.vars=c(names(cases_03)[-c(1:42,58:154)]))
  names(cases_04)[c(140:141)]=c('lag','value')
  cases_04$lag <- gsub("mintmp_","",cases_04$lag)
  unique(cases_04$lag)
  
  
  #### main model 
  cases_04$case <- as.numeric(ifelse(cases_04$case == "onset",1,0))
  table(cases_04$case);str(cases_04$case)
  
  model.4 <- ddply(cases_04, .(lag, AgeGroup), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 5) + strata(case_id) +
               as.factor(holiday) + ns(rhu_lag0,df=3)  +
               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  +
               ns(prs_lag0,df=3)  + ns(win_lag0,df=3),
             na.action = na.omit,
             data = df)
    }, error = function(e) return(NULL))
    
    if (is.null(fit)) return(NULL)
    
    coef   <- summary(fit)$coefficients[1, 1]
    se     <- summary(fit)$coefficients[1, 3]
    or     <- summary(fit)$conf.int[1, 1]
    lower  <- summary(fit)$conf.int[1, 3]
    upper  <- summary(fit)$conf.int[1, 4]
    er     <- (or - 1) * 100
    lower2 <- (lower - 1) * 100
    upper2 <- (upper - 1) * 100
    p      <- summary(fit)$coef[1, 5]
    
    or.95ci <- paste0(round(or, 2), " (", round(lower, 2), ", ", round(upper, 2), ")", ", p =", format.pval(p, digits = 3))
    er.95ci <- paste0(round(er, 2), " (", round(lower2, 2), ", ", round(upper2, 2), ")", ", p =", format.pval(p, digits = 3))
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, AgeGroup = unique(df$AgeGroup))
  })
  
  write.csv(model.4, file = "tmin OR-age(5℃).csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names(model.4)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.4$lag <- factor(model.4$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    model.4$AgeGroup <- factor(model.4$AgeGroup, levels = c("0-1", "2-3",">3"), labels = c("0-1y", "2-3y",">3y"))
    
    # 绘制误差条图
    
    
    p4 <- ggplot(model.4, aes(x = lag, y = or, color = AgeGroup)) +
      geom_point(size = 4, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.4, linewidth = 1.5, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Minimum Temperature ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 20) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 36,family = "sans"),
        axis.title.x = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.title.y = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.text.x = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        axis.text.y = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text = element_text(face = "bold", size = 24,family = "sans") # 修改图例文本样式
        
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1", "#66CC99")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
   # ggsave("./Lag-Response_plot_tmin-age.tiff", plot = p4, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
} 

#######  rhu-- 病例交叉分析（条件logistic回归）  ############
{
  # names(cases_02)
  
  ### 生成平均滞后
  IQR(data_02$rhu_lag0,na.rm = T)
  
  cases_03 <- data_02 %>%
    mutate(rhu_lag01 = (rhu_lag0 + rhu_lag1)/2,
           rhu_lag02 = (rhu_lag0 + rhu_lag1 + rhu_lag2)/3,
           rhu_lag03 = (rhu_lag0 + rhu_lag1 + rhu_lag2 + rhu_lag3)/4)
  
  
  ### reshape
  names(cases_03)
  cases_04 <- reshape2::melt(cases_03,
                             id=c(names(cases_03)[c(1:57,73:154)]),
                             measure.vars=c(names(cases_03)[-c(1:57,73:154)]))
  names(cases_04)[c(140:141)]=c('lag','value')
  cases_04$lag <- gsub("rhu_","",cases_04$lag)
  unique(cases_04$lag)
  
  
  #### main model 
  cases_04$case <- as.numeric(ifelse(cases_04$case == "onset",1,0))
  table(cases_04$case);str(cases_04$case)
  
  model.5 <- ddply(cases_04, .(lag, AgeGroup), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 5) + strata(case_id) +
               as.factor(holiday) + ns(mintmp_lag0,df=3)  +
               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  +
               ns(prs_lag0,df=3)  + ns(win_lag0,df=3),
             na.action = na.omit,
             data = df)
    }, error = function(e) return(NULL))
    
    if (is.null(fit)) return(NULL)
    
    coef   <- summary(fit)$coefficients[1, 1]
    se     <- summary(fit)$coefficients[1, 3]
    or     <- summary(fit)$conf.int[1, 1]
    lower  <- summary(fit)$conf.int[1, 3]
    upper  <- summary(fit)$conf.int[1, 4]
    er     <- (or - 1) * 100
    lower2 <- (lower - 1) * 100
    upper2 <- (upper - 1) * 100
    p      <- summary(fit)$coef[1, 5]
    
    or.95ci <- paste0(round(or, 2), " (", round(lower, 2), ", ", round(upper, 2), ")", ", p =", format.pval(p, digits = 3))
    er.95ci <- paste0(round(er, 2), " (", round(lower2, 2), ", ", round(upper2, 2), ")", ", p =", format.pval(p, digits = 3))
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, AgeGroup = unique(df$AgeGroup))
  })
  
   #write.csv(model.5, file = "hum OR-age.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names(model.5)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.5$lag <- factor(model.5$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    
    model.5$AgeGroup <- factor(model.5$AgeGroup, levels = c("0-1", "2-3",">3"), labels = c("0-1y", "2-3y",">3y"))
    
    
    # 绘制误差条图
    
    p5 <- ggplot(model.5, aes(x = lag, y = or, color = AgeGroup)) +
      geom_point(size = 4, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.4, linewidth = 1.5, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Relative Humidity ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 20) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 36,family = "sans"),
        axis.title.x = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.title.y = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.text.x = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        axis.text.y = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text = element_text(face = "bold", size = 24,family = "sans") # 修改图例文本样式
        
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1", "#66CC99")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_hum-age.tiff", plot = p5, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
 
}

#######  ssd-- 病例交叉分析（条件logistic回归）  ############
{
  # names(cases_02)
  
  ### 生成平均滞后
  IQR(data_02$ssd_lag0,na.rm = T)
  
  cases_03 <- data_02 %>%
    mutate(ssd_lag01 = (ssd_lag0 + ssd_lag1)/2,
           ssd_lag02 = (ssd_lag0 + ssd_lag1 + ssd_lag2)/3,
           ssd_lag03 = (ssd_lag0 + ssd_lag1 + ssd_lag2 + ssd_lag3)/4)
  
  
  ### reshape
  names(cases_03)
  cases_04 <- reshape2::melt(cases_03,
                             id=c(names(cases_03)[c(1:87,103:154)]),
                             measure.vars=c(names(cases_03)[-c(1:87,103:154)]))
  names(cases_04)[c(140:141)]=c('lag','value')
  cases_04$lag <- gsub("ssd_","",cases_04$lag)
  unique(cases_04$lag)
  
  
  #### main model 
  cases_04$case <- as.numeric(ifelse(cases_04$case == "onset",1,0))
  table(cases_04$case);str(cases_04$case)
  
  model.6 <- ddply(cases_04, .(lag, AgeGroup), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 5) + strata(case_id) +
               as.factor(holiday) + ns(mintmp_lag0,df=3)  +
               ns(rhu_lag0,df=3)  + ns(pre_lag0,df=3)  +
               ns(prs_lag0,df=3)  + ns(win_lag0,df=3),
             na.action = na.omit,
             data = df)
    }, error = function(e) return(NULL))
    
    if (is.null(fit)) return(NULL)
    
    coef   <- summary(fit)$coefficients[1, 1]
    se     <- summary(fit)$coefficients[1, 3]
    or     <- summary(fit)$conf.int[1, 1]
    lower  <- summary(fit)$conf.int[1, 3]
    upper  <- summary(fit)$conf.int[1, 4]
    er     <- (or - 1) * 100
    lower2 <- (lower - 1) * 100
    upper2 <- (upper - 1) * 100
    p      <- summary(fit)$coef[1, 5]
    
    or.95ci <- paste0(round(or, 2), " (", round(lower, 2), ", ", round(upper, 2), ")", ", p =", format.pval(p, digits = 3))
    er.95ci <- paste0(round(er, 2), " (", round(lower2, 2), ", ", round(upper2, 2), ")", ", p =", format.pval(p, digits = 3))
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, AgeGroup = unique(df$AgeGroup))
  })
  
   write.csv(model.6, file = "sunshine duration OR-age(5h).csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names( model.6)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.6$lag <- factor(model.6$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    
    model.6$AgeGroup <- factor(model.6$AgeGroup, levels = c("0-1", "2-3",">3"), labels = c("0-1y", "2-3y",">3y"))
    
    
    # 绘制误差条图
    
    p6 <- ggplot(model.6, aes(x = lag, y = or, color = AgeGroup)) +
      geom_point(size = 4, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.4, linewidth = 1.5, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Sunshine Duration ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 20) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 36,family = "sans"),
        axis.title.x = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.title.y = element_text(face = "bold", size = 32, colour = "black",family = "sans"),
        axis.text.x = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        axis.text.y = element_text(face = "bold",size = 20, colour = "black",family = "sans"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text = element_text(face = "bold", size = 24,family = "sans") # 修改图例文本样式
        
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1", "#66CC99")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_sunshine duration-sex.tiff", plot = p6, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
}


##################### 拼图  #############################
library(patchwork)
# 使用patchwork拼接图形
combined_plot <- p1 + p2 +p3+p4+p5+p6+ 
  plot_layout(ncol = 2, nrow = 3) +
  plot_annotation(tag_levels = "A")

ggsave("combined_lag_p_age(36).tiff", plot = combined_plot,  device = "tiff", 
       dpi = 300,  width = 36,  height = 20, units = "in")


combined_ER <- ER_plot_prs3 + ER_plot_pre4 + ER_plot_win14 + ER_plot_tmin0 + ER_plot_hum2 +
  ER_plot_ssd3 +plot_layout(ncol = 2, nrow = 3) +
  plot_annotation(tag_levels = "A")


ggsave("combined_ER_p.tiff", plot = combined_ER,  device = "tiff", 
       dpi = 300,  width = 26,  height = 20, units = "in")

