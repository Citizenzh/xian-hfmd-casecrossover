#######分层-性别###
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
  
  model.1 <- ddply(cases_04, .(lag, Sex), function(df) {
    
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
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, gender = unique(df$Sex))
  })
  
  #write.csv(model.1, file = "surface pressure OR结果.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  # 设置因子顺序
  model.1$lag <- factor(model.1$lag, levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5",
                                                "lag6", "lag7", "lag8", "lag9","lag10", "lag11",
                                                "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
  
  # 设置性别为因子
  model.1$gender <- factor(model.1$gender, levels = c("男", "女"), labels = c("Male", "Female"))
  
  # 定义位置调整对象
  pd <- position_dodge(width = 0.4)
  
  p1 <- ggplot(model.1, aes(x = lag, y = or, color = gender)) +
    geom_point(size = 3.5, shape = 16, position = pd) + # 稍微增加点的大小
    geom_errorbar(aes(ymin = lower, ymax = upper), 
                  width = 0.2, linewidth = 1.2, position = pd) + # 增加linewidth使误差线更粗
    geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
    labs(
      title = expression(paste("Surface Pressure ")),
      y = "OR",
      x = "Day(s)"
    ) +
    theme_bw(base_size = 16) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
      axis.title.x = element_text(face = "bold", size = 22, colour = "black"),
      axis.title.y = element_text(face = "bold", size = 22, colour = "black"),
      axis.text.x = element_text(size = 16, colour = "black"),
      axis.text.y = element_text(size = 16, colour = "black"),
      legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
      legend.direction = "vertical", # 设置图例方向为垂直
      legend.title = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    scale_color_manual(values = c("#2B8CBE", "#EF79A1")) +  # 蓝色代表男性，粉红代表女性
    scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
  
 
  # 导出图片
  ggsave("./Lag_Response_plot_surface_pressure_sex.tiff", plot = p1, device = "tiff", width = 14, height = 7, units = "in", dpi = 300) 
  
  
 ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型

  
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    
    ER<- clogit(case ~ ns(I(prs_lag3/10),df=3) + strata(case_id)+   ## 设定为每升高 1
                  as.factor(holiday)   + ns(pre_lag0,df=3)+
                  ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(win_lag0,df=3)  + 
                  ns(rhu_lag0,df=3),
                na.action=na.omit,
                data=cases_03.1)
    
    
    ### 使用ggplot画图（美化）
    a <- termplot( ER, term=1, se=TRUE, plot=F)
    a <- a[[1]]
    
    a$OR=exp(a$y)
    a$min <- exp(a$y-1.96*a$se)
    a$max <- exp(a$y+1.96*a$se)
    
    
    mytheme <- theme( axis.title = element_text(face = "bold", size = 24, color = "black",family = 'serif'),
                      panel.border=element_rect(color="gray"),
                      axis.line = element_line(size=1, colour = "black"),
                      panel.background = element_blank(),
                      strip.background = element_blank(),
                      rect=element_rect(fill="white"),
                      text=element_text(color="black",size=20),
                      axis.text.x  = element_text(vjust=0.8, hjust=0.8,size=20,colour="black"),
                      axis.title.y = element_text(size=20,colour="black", vjust=2),
                      axis.text.y  = element_text(size=20,colour="black"),
                      legend.position='none')
    
   #  [1] "#F0F9E8" "#CCEBC5" "#A8DDB5" "#7BCCC4" "#4EB3D3" "#2B8CBE" "#08589E"
    
    ER_plot_prs3<- ggplot(a,aes(x=x,y=OR))+
      geom_line(linewidth =1.5,color=brewer.pal(7, "Blues")[3])+
      theme_bw()+
      geom_ribbon(aes(ymin=min,ymax=max),fill = brewer.pal(7, "Blues")[3],alpha = 0.2)+ 
      mytheme+
      labs(x= " Surface Pressure(hPa)") +
      geom_rug(alpha = 0.4,sides="b")+geom_hline(aes(yintercept=1))
    
    # 导出为TIFF文件
    ggsave("./ER_plot_surface pressure-lag3.tiff", plot = ER_plot_prs3, device = "tiff", width = 12, height = 5, units = "in", dpi = 300)
  }    
} 

############### Exposure-Response plot############### 
## 污染物平滑放入模型-改
{
library(ggplot2)
library(survival)
library(rms)

# 假设cases_03数据集中已经包含性别变量Sex，其中"男"表示男性，"女"表示女性
cases_03.1$Sex <- as.numeric(ifelse(cases_03.1$Sex == "男", 1, 0))

cases_03.1 <- cases_03
cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset", 1, 0))

# 假设数据集中有性别变量 sex（1=男，2=女）
cases_03.1$Sex <- as.factor(cases_03.1$Sex)  # 确保性别是因子


# 首先确保数据集中没有缺失值（特别是用于建模的变量）
model_vars <- c("case", "prs_lag3", "case_id", "holiday", "pre_lag0", 
                "ssd_lag0", "mintmp_lag0", "win_lag0", "rhu_lag0", "Sex")

# 清理数据：只保留没有缺失值的行
complete_data <- cases_03.1 %>%
  filter(complete.cases(.[, model_vars])) %>%
  mutate(
    # 确保 holiday 是因子变量
    holiday = as.factor(holiday)
  )


# 分别拟合男性和女性模型
ER_male <- clogit(case ~ ns(I(prs_lag3/10), df=3) + strata(case_id) + 
                    as.factor(holiday) + ns(pre_lag0, df=3) +
                    ns(ssd_lag0, df=3) + ns(mintmp_lag0, df=3) + ns(win_lag0, df=3) + 
                    ns(rhu_lag0, df=3) , na.action=na.omit,
                  data = subset(complete_data, Sex == 1))  # 男性子集

ER_female <- clogit(case ~ ns(I(prs_lag3/10), df=3) + strata(case_id) + 
                      as.factor(holiday) + ns(pre_lag0, df=3) +
                      ns(ssd_lag0, df=3) + ns(mintmp_lag0, df=3) + ns(win_lag0, df=3) + 
                      ns(rhu_lag0, df=3) ,na.action=na.omit,
                    data = subset(complete_data, Sex == 2))  # 女性子集

# 提取两个模型的结果
get_plot_data <- function(model) {
  a <- termplot(model, term = 1, se = TRUE, plot = FALSE)
  a <- a[[1]]
  a$OR <- exp(a$y)
  a$min <- exp(a$y - 1.96 * a$se)
  a$max <- exp(a$y + 1.96 * a$se)
  return(a)
}

plot_male <- get_plot_data(ER_male)
plot_female <- get_plot_data(ER_female)

# 添加性别标签
plot_male$gender <- "Male"
plot_female$gender <- "Female"

# 合并结果
combined_plot <- rbind(plot_male, plot_female)

# 自定义颜色
gender_colors <- c("Male" = "#2B8CBE", "Female" = "#E34A33")

# 绘制双曲线图
ER_plot_prs3 <- ggplot(combined_plot, aes(x = x, y = OR, color = gender, fill = gender)) +
  geom_line(size = 1.5) +
  geom_ribbon(aes(ymin = min, ymax = max), alpha = 0.2, color = NA) +
  scale_color_manual(values = gender_colors) +
  scale_fill_manual(values = gender_colors) +
  theme_bw() +
  mytheme +
  labs(x = "Surface Pressure (hPa)", 
       y = "Odds Ratio", 
       color = "Gender", 
       fill = "Gender") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  theme(legend.position = c(0.85, 0.85),
        legend.title = element_text(face = "bold", size = 16),
        legend.text = element_text(size = 14))

print(ER_plot_prs3)
ggsave("./ER_plot_surface pressure-lag3.tiff", plot = ER_plot_prs3, device = "tiff", width = 12, height = 5, units = "in", dpi = 300)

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
  
  model.2 <- ddply(cases_04, .(lag, Sex), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 10) + strata(case_id) +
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
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, gender = unique(df$Sex))
  })
    #write.csv(model.2, file = "precipitation OR-sex.csv", row.names = TRUE)  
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
    model.2$gender <- factor(model.2$gender, levels = c("男", "女"), labels = c("Male", "Female"))
    
    # 定义位置调整对象
    pd <- position_dodge(width = 0.4)
    
    p2 <- ggplot(model.2, aes(x = lag, y = or, color = gender)) +
      geom_point(size = 3.5, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.2, linewidth = 1.2, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Precipitation ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 16) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
        axis.title.x = element_text(face = "bold", size = 22, colour = "black"),
        axis.title.y = element_text(face = "bold", size = 22, colour = "black"),
        axis.text.x = element_text(size = 16, colour = "black"),
        axis.text.y = element_text(size = 16, colour = "black"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    
    # 导出为TIFF文件
    ggsave("./Lag-Response_plot_precipitation-sex.tiff", plot = p2, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(pre_lag4/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(win_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    
    ### 使用ggplot画图（美化）
    a <- termplot(ER, term=1, se=TRUE, plot=F)
    a <- a[[1]]
    
    a$OR=exp(a$y)
    a$min <- exp(a$y-1.96*a$se)
    a$max <- exp(a$y+1.96*a$se)
    
    
    mytheme <- theme( axis.title = element_text(face = "bold", size = 24, color = "black",family = 'serif'),
                      panel.border=element_rect(color="gray"),
                      axis.line = element_line(size=1, colour = "black"),
                      panel.background = element_blank(),
                      strip.background = element_blank(),
                      rect=element_rect(fill="white"),
                      text=element_text(color="black",size=20),
                      axis.text.x  = element_text(vjust=0.8, hjust=0.8,size=20,colour="black"),
                      axis.title.y = element_text(size=20,colour="black", vjust=2),
                      axis.text.y  = element_text(size=20,colour="black"),
                      legend.position='none')
    
    # [1] "#F0F9E8" "#CCEBC5" "#A8DDB5" "#7BCCC4" "#4EB3D3" "#2B8CBE" "#08589E"
    
    ER_plot_pre4<- ggplot(a,aes(x=x,y=OR))+
      # geom_line(size=1.5,color=brewer.pal(7, "PuRd")[3])+
      geom_line(linewidth =1.5,color=brewer.pal(7, "Blues")[3])+
      # display.brewer.pal(7, name)  The sequential palettes names are
      # Blues BuGn BuPu GnBu Greens Greys Oranges OrRd PuBu PuBuGn PuRd Purples RdPu Reds YlGn YlGnBu YlOrBr YlOrRd
      theme_bw()+
      geom_ribbon(aes(ymin=min,ymax=max),fill = brewer.pal(7, "Blues")[3],alpha = 0.2)+ 
      mytheme+
      # labs(x=expression(paste("Ambient P", M[2.5],' concentration (' * mu * 'g m'^-3* ')'))) +
      labs(x= " Precipitation(mm)") +
      geom_rug(alpha = 0.4,sides="b")+geom_hline(aes(yintercept=1))
    
    # ER_plot
    # 导出为TIFF文件
    ggsave("./ER_plot_pre-lag4.tiff", plot = ER_plot_pre4, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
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
  
  model.3 <- ddply(cases_04, .(lag, Sex), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 10) + strata(case_id) +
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
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, gender = unique(df$Sex))
  })
  
  write.csv(model.3, file = "win OR-sex.csv", row.names = TRUE)  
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
    
    model.3$gender <- factor(model.3$gender, levels = c("男", "女"), labels = c("Male", "Female"))
    
    
     # 绘制误差条图
    
    p3 <- ggplot(model.3, aes(x = lag, y = or, color = gender)) +
      geom_point(size = 3.5, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.2, linewidth = 1.2, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Wind Speed ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 16) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
        axis.title.x = element_text(face = "bold", size = 22, colour = "black"),
        axis.title.y = element_text(face = "bold", size = 22, colour = "black"),
        axis.text.x = element_text(size = 16, colour = "black"),
        axis.text.y = element_text(size = 16, colour = "black"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    # 导出为TIFF文件
    ggsave("./Lag-Response_plot_win-sex.tiff", plot = p3, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(win_lag2/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    
    ### 使用ggplot画图（美化）
    a <- termplot(ER, term=1, se=TRUE, plot=F)
    a <- a[[1]]
    
    a$OR=exp(a$y)
    a$min <- exp(a$y-1.96*a$se)
    a$max <- exp(a$y+1.96*a$se)
    
    
    mytheme <- theme( axis.title = element_text(face = "bold", size = 24, color = "black",family = 'serif'),
                      panel.border=element_rect(color="gray"),
                      axis.line = element_line(size=1, colour = "black"),
                      panel.background = element_blank(),
                      strip.background = element_blank(),
                      rect=element_rect(fill="white"),
                      text=element_text(color="black",size=20),
                      axis.text.x  = element_text(vjust=0.8, hjust=0.8,size=20,colour="black"),
                      axis.title.y = element_text(size=20,colour="black", vjust=2),
                      axis.text.y  = element_text(size=20,colour="black"),
                      legend.position='none')
    
    # [1] "#F0F9E8" "#CCEBC5" "#A8DDB5" "#7BCCC4" "#4EB3D3" "#2B8CBE" "#08589E"
    
    ER_plot_win2<- ggplot(a,aes(x=x,y=OR))+
      # geom_line(size=1.5,color=brewer.pal(7, "PuRd")[3])+
      geom_line(linewidth =1.5,color=brewer.pal(7, "Blues")[3])+
      # display.brewer.pal(7, name)  The sequential palettes names are
      # Blues BuGn BuPu GnBu Greens Greys Oranges OrRd PuBu PuBuGn PuRd Purples RdPu Reds YlGn YlGnBu YlOrBr YlOrRd
      theme_bw()+
      geom_ribbon(aes(ymin=min,ymax=max),fill = brewer.pal(7, "Blues")[3],alpha = 0.2)+ 
      mytheme+
      # labs(x=expression(paste("Ambient P", M[2.5],' concentration (' * mu * 'g m'^-3* ')'))) +
      labs(x= " Wind Speed(m/s)") +
      geom_rug(alpha = 0.4,sides="b")+geom_hline(aes(yintercept=1))
    
    # ER_plot
    # 导出为TIFF文件
    ggsave("./ER_plot_win-lag2.tiff", plot = ER_plot_win2, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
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
  
  model.4 <- ddply(cases_04, .(lag, Sex), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 10) + strata(case_id) +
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
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, gender = unique(df$Sex))
  })
  
  write.csv(model.4, file = "tmin OR-sex.csv", row.names = TRUE)  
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
    model.4$gender <- factor(model.4$gender, levels = c("男", "女"), labels = c("Male", "Female"))
    
    # 绘制误差条图
    
    p4 <- ggplot(model.4, aes(x = lag, y = or, color = gender)) +
      geom_point(size = 3.5, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.2, linewidth = 1.2, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Minimum Temperature ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 16) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
        axis.title.x = element_text(face = "bold", size = 22, colour = "black"),
        axis.title.y = element_text(face = "bold", size = 22, colour = "black"),
        axis.text.x = element_text(size = 16, colour = "black"),
        axis.text.y = element_text(size = 16, colour = "black"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    # 导出为TIFF文件
    ggsave("./Lag-Response_plot_tmin-sex.tiff", plot = p4, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(mintmp_lag0/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    
    ### 使用ggplot画图（美化）
    a <- termplot(ER, term=1, se=TRUE, plot=F)
    a <- a[[1]]
    
    a$OR=exp(a$y)
    a$min <- exp(a$y-1.96*a$se)
    a$max <- exp(a$y+1.96*a$se)
    
    
    mytheme <- theme( axis.title = element_text(face = "bold", size = 24, color = "black",family = 'serif'),
                      panel.border=element_rect(color="gray"),
                      axis.line = element_line(size=1, colour = "black"),
                      panel.background = element_blank(),
                      strip.background = element_blank(),
                      rect=element_rect(fill="white"),
                      text=element_text(color="black",size=20),
                      axis.text.x  = element_text(vjust=0.8, hjust=0.8,size=20,colour="black"),
                      axis.title.y = element_text(size=20,colour="black", vjust=2),
                      axis.text.y  = element_text(size=20,colour="black"),
                      legend.position='none')
    
    # [1] "#F0F9E8" "#CCEBC5" "#A8DDB5" "#7BCCC4" "#4EB3D3" "#2B8CBE" "#08589E"
    
    ER_plot_tmin0<- ggplot(a,aes(x=x,y=OR))+
      # geom_line(size=1.5,color=brewer.pal(7, "PuRd")[3])+
      geom_line(linewidth =1.5,color=brewer.pal(7, "Blues")[3])+
      # display.brewer.pal(7, name)  The sequential palettes names are
      # Blues BuGn BuPu GnBu Greens Greys Oranges OrRd PuBu PuBuGn PuRd Purples RdPu Reds YlGn YlGnBu YlOrBr YlOrRd
      theme_bw()+
      geom_ribbon(aes(ymin=min,ymax=max),fill = brewer.pal(7, "Blues")[3],alpha = 0.2)+ 
      mytheme+
      # labs(x=expression(paste("Ambient P", M[2.5],' concentration (' * mu * 'g m'^-3* ')'))) +
      labs(x= " Minimum Temperature(℃)") +
      geom_rug(alpha = 0.4,sides="b")+geom_hline(aes(yintercept=1))
    
    # ER_plot
    # 导出为TIFF文件
    ggsave("./ER_plot_tmin-lag0.tiff", plot = ER_plot_tmin0, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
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
  
  model.5 <- ddply(cases_04, .(lag, Sex), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 10) + strata(case_id) +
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
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, gender = unique(df$Sex))
  })
  
  write.csv(model.5, file = "hum OR-sex.csv", row.names = TRUE)  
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
    
    model.5$gender <- factor(model.5$gender, levels = c("男", "女"), labels = c("Male", "Female"))
    
    
    # 绘制误差条图
    
    p5 <- ggplot(model.5, aes(x = lag, y = or, color = gender)) +
      geom_point(size = 3.5, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.2, linewidth = 1.2, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Relative Humidity ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 16) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
        axis.title.x = element_text(face = "bold", size = 22, colour = "black"),
        axis.title.y = element_text(face = "bold", size = 22, colour = "black"),
        axis.text.x = element_text(size = 16, colour = "black"),
        axis.text.y = element_text(size = 16, colour = "black"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    # 导出为TIFF文件
    ggsave("./Lag-Response_plot_hum-sex.tiff", plot = p5, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(rhu_lag2/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                   ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    
    ### 使用ggplot画图（美化）
    a <- termplot(ER, term=1, se=TRUE, plot=F)
    a <- a[[1]]
    
    a$OR=exp(a$y)
    a$min <- exp(a$y-1.96*a$se)
    a$max <- exp(a$y+1.96*a$se)
    
    
    mytheme <- theme( axis.title = element_text(face = "bold", size = 24, color = "black",family = 'serif'),
                      panel.border=element_rect(color="gray"),
                      axis.line = element_line(size=1, colour = "black"),
                      panel.background = element_blank(),
                      strip.background = element_blank(),
                      rect=element_rect(fill="white"),
                      text=element_text(color="black",size=20),
                      axis.text.x  = element_text(vjust=0.8, hjust=0.8,size=20,colour="black"),
                      axis.title.y = element_text(size=20,colour="black", vjust=2),
                      axis.text.y  = element_text(size=20,colour="black"),
                      legend.position='none')
    
    # [1] "#F0F9E8" "#CCEBC5" "#A8DDB5" "#7BCCC4" "#4EB3D3" "#2B8CBE" "#08589E"
    
    ER_plot_hum2<- ggplot(a,aes(x=x,y=OR))+
      # geom_line(size=1.5,color=brewer.pal(7, "PuRd")[3])+
      geom_line(linewidth =1.5,color=brewer.pal(7, "Blues")[3])+
      # display.brewer.pal(7, name)  The sequential palettes names are
      # Blues BuGn BuPu GnBu Greens Greys Oranges OrRd PuBu PuBuGn PuRd Purples RdPu Reds YlGn YlGnBu YlOrBr YlOrRd
      theme_bw()+
      geom_ribbon(aes(ymin=min,ymax=max),fill = brewer.pal(7, "Blues")[3],alpha = 0.2)+ 
      mytheme+
      # labs(x=expression(paste("Ambient P", M[2.5],' concentration (' * mu * 'g m'^-3* ')'))) +
      labs(x= " Relative Humidity(%)") +
      geom_rug(alpha = 0.4,sides="b")+geom_hline(aes(yintercept=1))
    
    # ER_plot
    # 导出为TIFF文件
    ggsave("./ER_plot_hum-lag2.tiff", plot = ER_plot_hum2, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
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
  
  model.6 <- ddply(cases_04, .(lag, Sex), function(df) {
    
    fit <- tryCatch({
      clogit(case ~ I(value / 10) + strata(case_id) +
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
    
    data.frame(coef, se, or, lower, upper, er, lower2, upper2, or.95ci, er.95ci, p, gender = unique(df$Sex))
  })
  
  write.csv(model.6, file = "sunshine duration OR-sex.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names(model.6)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.6$lag <- factor(model.6$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    
    model.6$gender <- factor(model.6$gender, levels = c("男", "女"), labels = c("Male", "Female"))
    
    
    # 绘制误差条图
    
    p6 <- ggplot(model.6, aes(x = lag, y = or, color = gender)) +
      geom_point(size = 3.5, shape = 16, position = pd) + # 稍微增加点的大小
      geom_errorbar(aes(ymin = lower, ymax = upper), 
                    width = 0.2, linewidth = 1.2, position = pd) + # 增加linewidth使误差线更粗
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +
      labs(
        title = expression(paste("Sunshine Duration ")),
        y = "OR",
        x = "Day(s)"
      ) +
      theme_bw(base_size = 16) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
        axis.title.x = element_text(face = "bold", size = 22, colour = "black"),
        axis.title.y = element_text(face = "bold", size = 22, colour = "black"),
        axis.text.x = element_text(size = 16, colour = "black"),
        axis.text.y = element_text(size = 16, colour = "black"),
        legend.position.inside = c(0.95, 0.95), # 使用新的参数来指定图例位置
        legend.direction = "vertical", # 设置图例方向为垂直
        legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ) +
      scale_color_manual(values = c("#2B8CBE", "#EF79A1")) +  # 蓝色代表男性，粉红代表女性
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    # 导出为TIFF文件
    ggsave("./Lag-Response_plot_sunshine duration.tiff", plot = p6, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(ssd_lag3/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(rhu_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                   ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    
    ### 使用ggplot画图（美化）
    a <- termplot(ER, term=1, se=TRUE, plot=F)
    a <- a[[1]]
    
    a$OR=exp(a$y)
    a$min <- exp(a$y-1.96*a$se)
    a$max <- exp(a$y+1.96*a$se)
    
    
    mytheme <- theme( axis.title = element_text(face = "bold", size = 24, color = "black",family = 'serif'),
                      panel.border=element_rect(color="gray"),
                      axis.line = element_line(size=1, colour = "black"),
                      panel.background = element_blank(),
                      strip.background = element_blank(),
                      rect=element_rect(fill="white"),
                      text=element_text(color="black",size=20),
                      axis.text.x  = element_text(vjust=0.8, hjust=0.8,size=20,colour="black"),
                      axis.title.y = element_text(size=20,colour="black", vjust=2),
                      axis.text.y  = element_text(size=20,colour="black"),
                      legend.position='none')
    
    
    # [1] "#F0F9E8" "#CCEBC5" "#A8DDB5" "#7BCCC4" "#4EB3D3" "#2B8CBE" "#08589E"
    
    ER_plot_ssd3<- ggplot(a,aes(x=x,y=OR))+
      # geom_line(size=1.5,color=brewer.pal(7, "PuRd")[3])+
      geom_line(linewidth =1.5,color=brewer.pal(7, "Blues")[3])+
      # display.brewer.pal(7, name)  The sequential palettes names are
      # Blues BuGn BuPu GnBu Greens Greys Oranges OrRd PuBu PuBuGn PuRd Purples RdPu Reds YlGn YlGnBu YlOrBr YlOrRd
      theme_bw()+
      geom_ribbon(aes(ymin=min,ymax=max),fill = brewer.pal(7, "Blues")[3],alpha = 0.2)+ 
      mytheme+
      # labs(x=expression(paste("Ambient P", M[2.5],' concentration (' * mu * 'g m'^-3* ')'))) +
      labs(x= " Sunshine Duration(h)") +
      geom_rug(alpha = 0.4,sides="b")+geom_hline(aes(yintercept=1))
    
    # ER_plot
    # 导出为TIFF文件
    ggsave("./ER_plot_sunshine duration-lag3.tiff", plot = ER_plot_ssd3, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
  }    
}








##################### 拼图  #############################
library(patchwork)
# 使用patchwork拼接图形
combined_plot <- p1 + p2 +p3+p4+p5+p6+ 
  plot_layout(ncol = 2, nrow = 3) +
  plot_annotation(tag_levels = "A")

ggsave("combined_lag_p_sex.tiff", plot = combined_plot,  device = "tiff", 
       dpi = 300,  width = 26,  height = 20, units = "in")


combined_ER <- ER_plot_prs3 + ER_plot_pre4 + ER_plot_win14 + ER_plot_tmin0 + ER_plot_hum2 +
  ER_plot_ssd3 +plot_layout(ncol = 2, nrow = 3) +
  plot_annotation(tag_levels = "A")


ggsave("combined_ER_p.tiff", plot = combined_ER,  device = "tiff", 
       dpi = 300,  width = 26,  height = 20, units = "in")

