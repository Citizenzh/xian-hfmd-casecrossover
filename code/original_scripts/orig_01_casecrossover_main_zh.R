
setwd("E:/R")
#install.packages("scales")
#library(forcats)
#library(scales)
library(showtext)
font_add("SimSun", "simsun.ttc")
showtext_auto()
pacman::p_load(plyr,tidyr,ggplot2,tsModel,
               reshape2,mgcv,stringr,epiDisplay,
               splines,zoo,survival,fst,dplyr,
               ggsci,latex2exp,RColorBrewer)
load("./HFMD_14-20年casecross（去除疑似）.rdata")
load("./HFMD_cases_new_data2014-2020.rdata")
data_02<-data_03

# 假设 data_02 是你的数据框名称
#data_03<- subset(data_02, is.na(死亡日期) | 死亡日期 == ".")
#filtered_data <- subset(data_02, format(as.Date(date), "%Y") != "2020")
#data_02<-filtered_data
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
  
  model.1=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/10) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(pre_lag0,df=3)  +
                               ns(mintmp_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.1, file = "surface pressure OR结果.csv", row.names = TRUE)  
  ############### Lag-Response plot############### 
  
  {
    # 加载必要的包
    library(ggplot2)
    library(dplyr)
    
    # 将数据转换为长格式
    names(model.1)
    # [1] "lag"     "coef"    "se"      "or"      "lower"   "upper"  
    # [7] "er"      "lower2"  "upper2"  "or.95ci" "er.95ci"
    
    model.1$lag <- factor(model.1$lag,levels = c("lag0", "lag1", "lag2", "lag3", "lag4", "lag5", "lag6", 
                                                 "lag7", "lag8", "lag9","lag10", "lag11", 
                                                 "lag12", "lag13", "lag14","lag01", "lag02", "lag03"))
    
    # 绘制误差条图
    
    p1 <- ggplot(model.1, aes(x = lag, y = or)) +
      geom_point(size = 1, color = "#377eb8") +  
      # 误差棒的横线加长，将width从0.1增加到0.2
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#ff7f00", linewidth = 0.5) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "地表气压",
        y = "OR",
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        # 标题使用宋体（中文）
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),
        
        # x轴标题使用宋体（中文）
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),
        # y轴标题"OR"使用sans字体
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "sans"),
        
        # 坐标轴刻度标签使用sans字体（英文和数字）
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 20, family = "sans"),  # 图例文字使用sans字体
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = 0.8),
        
        # 全局字体设置：确保所有文本默认为sans字体
        text = element_text(family = "sans")
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_气压.tiff", plot = p1, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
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
    a <- termplot(ER, term=1, se=TRUE, plot=FALSE)
    a <- a[[1]]
    
    a$OR <- exp(a$y)
    a$min <- exp(a$y - 1.96*a$se)
    a$max <- exp(a$y + 1.96*a$se)
    
    # 修改mytheme主题
    mytheme <- theme( 
      # x轴标题为中文，使用宋体
      axis.title.x = element_text(face = "bold", size = 30, color = "black", family = "SimSun"),
      # y轴标题为英文，使用sans字体
      axis.title.y = element_text(face = "bold", size = 30, color = "black", family = "sans"),
      panel.border = element_rect(color = "gray", linewidth = 0.5),  # 图边框变细
      axis.line = element_line(linewidth = 0.5, colour = "black"),   # 坐标轴线变细
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      # 全局文本使用sans字体（英文和数字）
      text = element_text(color = "black", size = 30, face = "bold", family = "sans"),
      # 坐标轴刻度标签使用sans字体（英文和数字），并增大字号
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 22, colour = "black", face = "bold", family = "sans"),
      axis.text.y = element_text(size = 22, colour = "black", face = "bold", family = "sans"),
      # 标题为中文，使用宋体
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    # 绘制图形，将x轴标签改为中文
    ER_plot_prs3 <- ggplot(a, aes(x = x, y = OR)) +
      # 暴露曲线变细，将linewidth从1.5改为1.0
      geom_line(linewidth = 0.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文，y轴标签改为英文OR
      labs(x = "地表气压(hPa)", y = "OR") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt")) +
      # 添加刻度线设置
      theme(
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        # 确保y轴标签使用sans字体
        axis.title.y = element_text(family = "sans"),
        # 确保x轴标签使用宋体
        axis.title.x = element_text(family = "SimSun")
      )
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # 假设你感兴趣的压强区间是 [950, 1000] hPa
    lower_bound <- 900
    upper_bound <- 980
    
    # 过滤数据
    filtered_data <- a %>%
      filter(x >= lower_bound & x <= upper_bound)
    
    # 查找OR的最大值及其对应的x值
    max_OR <- filtered_data %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- filtered_data %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # 导出为TIFF文件
    # ggsave("./ER_plot_气压-lag3.tiff", plot = ER_plot_prs3, device = "tiff", width = 12, height = 5, units = "in", dpi = 300)
    
    # 下面的模型代码保持不变
    ER <- clogit(case ~ ns(I(prs_lag3/10), df = 3) + strata(case_id) +   ## 设定为每升高 1
                   as.factor(holiday) + ns(pre_lag0, df = 3) +
                   ns(ssd_lag0, df = 3) + ns(mintmp_lag0, df = 3) + ns(win_lag0, df = 3) + 
                   ns(rhu_lag0, df = 3),
                 na.action = na.omit,
                 data = cases_03.1)
    
    model.1.1 <- clogit(case ~ ns(I(prs_lag3/10)) + strata(case_id) +   ## 设定为每升高 1
                          as.factor(holiday) + ns(pre_lag0, df = 3) +
                          ns(ssd_lag0, df = 3) + ns(mintmp_lag0, df = 3) + ns(win_lag0, df = 3) + 
                          ns(rhu_lag0, df = 3),
                        na.action = na.omit,
                        data = cases_03.1)
    
    p_linear_prs <- sprintf("%.3f", anova(ER, model.1.1, test = "Chisq")$`Pr(>|Chi|)`[2])
    
  }    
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
  
  model.2=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/1) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(mintmp_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  # write.csv(model.2, file = "precipitation OR结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    p2 <- ggplot(model.2, aes(x = lag, y = or)) +
      geom_point(size = 1, color = "#377eb8") +  # 点大小改为1，与p1一致
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#ff7f00", linewidth = 0.5) +  # 宽度改为0.2，线条粗细0.5
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "降水量",
        y = "OR",  # y轴标签改为OR
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        # 标题使用宋体（中文）
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),
        
        # x轴标题使用宋体（中文）
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),
        # y轴标题"OR"使用sans字体
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "sans"),
        
        # 坐标轴刻度标签使用sans字体（英文和数字）
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 20, family = "sans"),  # 图例文字使用sans字体
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = 0.8),
        
        # 全局字体设置：确保所有文本默认为sans字体
        text = element_text(family = "sans")
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_降水量.tiff", plot = p2, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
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
    
    
    mytheme <- theme( 
      # 分离设置x轴和y轴标题的字体
      axis.title.x = element_text(face = "bold", size = 30, color = "black", family = "SimSun"),
      axis.title.y = element_text(face = "bold", size = 30, color = "black", family = "sans"),
      panel.border = element_rect(color = "gray", linewidth = 0.5),  # 图边框变细
      axis.line = element_line(linewidth = 0.5, colour = "black"),   # 坐标轴线变细
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      # 全局文本使用sans字体（英文和数字）
      text = element_text(color = "black", size = 30, face = "bold", family = "sans"),
      # 坐标轴刻度标签使用sans字体（英文和数字），并增大字号
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 22, colour = "black", face = "bold", family = "sans"),
      axis.text.y = element_text(size = 22, colour = "black", face = "bold", family = "sans"),
      # 标题为中文，使用宋体
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_pre4 <- ggplot(a, aes(x = x, y = OR)) +
      # 暴露曲线变细，将linewidth从1.5改为1.0
      geom_line(linewidth = 0.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文，y轴标签改为英文OR
      labs(x = "降水量(mm)", y = "OR") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt")) +
      # 添加刻度线设置
      theme(
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        # 确保y轴标签使用sans字体
        axis.title.y = element_text(family = "sans"),
        # 确保x轴标签使用宋体
        axis.title.x = element_text(family = "SimSun")
      )
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    
    # ER_plot
    # 导出为TIFF文件
    # ggsave("./ER_plot_pre-lag4.tiff", plot = ER_plot_pre4, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(pre_lag4/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(win_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)  
    model.2.1 <- clogit(case ~ ns(I(pre_lag4/1)) + strata(case_id)+   ## 设定为每升高 1
                          as.factor(holiday)   + ns(prs_lag0,df=3)+
                          ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(win_lag0,df=3)  + 
                          ns(rhu_lag0,df=3),
                        na.action=na.omit,
                        data=cases_03.1)  
    
    p_linear_pre <- sprintf("%.3f",anova(ER,model.2.1,test="Chisq")$`Pr(>|Chi|)`[2])
    
    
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
  
  model.3=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/1) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(mintmp_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.3, file = "win OR结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    p3 <- ggplot(model.3, aes(x = lag, y = or)) +
      geom_point(size = 1, color = "#377eb8") +  # 点大小改为1，与p1和p2一致
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#ff7f00", linewidth = 0.5) +  # 宽度改为0.2，线条粗细0.5
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "风速",
        y = "OR",  # y轴标签改为OR
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        # 标题使用宋体（中文）
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),
        
        # x轴标题使用宋体（中文）
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),
        # y轴标题"OR"使用sans字体
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "sans"),
        
        # 坐标轴刻度标签使用sans字体（英文和数字）
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        
        axis.ticks = element_line(linewidth = 0.3),  # 刻度线粗细
        axis.ticks.length = unit(1.0, "mm"),         # 刻度线长度
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 20, family = "sans"),  # 图例文字使用sans字体
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = 0.8),  # 图边框粗细
        
        # 全局字体设置：确保所有文本默认为sans字体
        text = element_text(family = "sans")
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_win.tiff", plot = p3, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(win_lag14/1),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      # 分离设置x轴和y轴标题的字体
      axis.title.x = element_text(face = "bold", size = 30, color = "black", family = "SimSun"),
      axis.title.y = element_text(face = "bold", size = 30, color = "black", family = "sans"),
      panel.border = element_rect(color = "gray", linewidth = 0.5),  # 图边框变细
      axis.line = element_line(linewidth = 0.5, colour = "black"),   # 坐标轴线变细
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      # 全局文本使用sans字体（英文和数字）
      text = element_text(color = "black", size = 30, face = "bold", family = "sans"),
      # 坐标轴刻度标签使用sans字体（英文和数字），并增大字号
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 22, colour = "black", face = "bold", family = "sans"),
      axis.text.y = element_text(size = 22, colour = "black", face = "bold", family = "sans"),
      # 标题为中文，使用宋体
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_win14 <- ggplot(a, aes(x = x, y = OR)) +
      # 暴露曲线变细为0.5，将linewidth从1.5改为0.5
      geom_line(linewidth = 0.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文，y轴标签改为英文OR
      labs(x = "风速(m/s)", y = "OR") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt")) +
      # 添加刻度线设置
      theme(
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        # 确保y轴标签使用sans字体
        axis.title.y = element_text(family = "sans"),
        # 确保x轴标签使用宋体
        axis.title.x = element_text(family = "SimSun")
      )
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    
    # ER_plot
    # 导出为TIFF文件
    #ggsave("./ER_plot_win-lag14.tiff", plot = ER_plot_win14, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(win_lag14/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)    
    
    model.3.1 <- clogit(case ~ ns(I(win_lag14/1)) + strata(case_id)+   ## 设定为每升高 1
                          as.factor(holiday)   + ns(prs_lag0,df=3)+
                          ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                          ns(rhu_lag0,df=3),
                        na.action=na.omit,
                        data=cases_03.1)    
    
    p_linear_win <- sprintf("%.3f",anova(ER,model.3.1,test="Chisq")$`Pr(>|Chi|)`[2])
    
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
  
  model.4=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/5) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(win_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
   #write.csv(model.4, file = "tmin OR(℃)结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    p4 <- ggplot(model.4, aes(x = lag, y = or)) +
      geom_point(size = 1, color = "#377eb8") +  # 点大小改为1，与其他图保持一致
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#ff7f00", linewidth = 0.5) +  # 宽度改为0.2，线条粗细0.5
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "最低温度",
        y = "OR",  # y轴标签改为OR
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        # 标题使用宋体（中文）
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),
        
        # x轴标题使用宋体（中文）
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),
        # y轴标题"OR"使用sans字体
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "sans"),
        
        # 坐标轴刻度标签使用sans字体（英文和数字）
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        
        axis.ticks = element_line(linewidth = 0.3),  # 刻度线粗细
        axis.ticks.length = unit(1.0, "mm"),         # 刻度线长度
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 20, family = "sans"),  # 图例文字使用sans字体
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = 0.8),  # 图边框粗细
        
        # 全局字体设置：确保所有文本默认为sans字体
        text = element_text(family = "sans")
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    
    
    # 导出为TIFF文件
    # ggsave("./Lag-Response_plot_tmin.tiff", plot = p4, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(mintmp_lag0/5),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      # 分离设置x轴和y轴标题的字体
      axis.title.x = element_text(face = "bold", size = 30, color = "black", family = "SimSun"),
      axis.title.y = element_text(face = "bold", size = 30, color = "black", family = "sans"),
      panel.border = element_rect(color = "gray", linewidth = 0.5),  # 图边框变细
      axis.line = element_line(linewidth = 0.5, colour = "black"),   # 坐标轴线变细
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      # 全局文本使用sans字体（英文和数字）
      text = element_text(color = "black", size = 30, face = "bold", family = "sans"),
      # 坐标轴刻度标签使用sans字体（英文和数字），并增大字号
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 22, colour = "black", face = "bold", family = "sans"),
      axis.text.y = element_text(size = 22, colour = "black", face = "bold", family = "sans"),
      # 标题为中文，使用宋体
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_tmin0 <- ggplot(a, aes(x = x, y = OR)) +
      # 暴露曲线变细为0.5，将linewidth从1.5改为0.5
      geom_line(linewidth = 0.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文，y轴标签改为英文OR
      labs(x = "最低温度(℃)", y = "OR") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt")) +
      # 添加刻度线设置
      theme(
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        # 确保y轴标签使用sans字体
        axis.title.y = element_text(family = "sans"),
        # 确保x轴标签使用宋体
        axis.title.x = element_text(family = "SimSun")
      )
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # ER_plot
    # 导出为TIFF文件
    
    #ggsave("./ER_plot_tmin(5℃)-lag0.tiff", plot = ER_plot_tmin0, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(mintmp_lag0/5),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    model.4.1 <- clogit(case ~ ns(I(mintmp_lag0/5)) + strata(case_id)+   ## 设定为每升高 1
                          as.factor(holiday)   + ns(prs_lag0,df=3)+
                          ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                          ns(rhu_lag0,df=3),
                        na.action=na.omit,
                        data=cases_03.1)
    p_linear_mintmp <- sprintf("%.3f",anova(ER,model.4.1,test="Chisq")$`Pr(>|Chi|)`[2])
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
  
  model.5=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/5) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(mintmp_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(win_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.5, file = "hum OR结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    
    p5 <- ggplot(model.5, aes(x = lag, y = or)) +
      geom_point(size = 1, color = "#377eb8") +  # 点大小改为1，与其他图保持一致
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#ff7f00", linewidth = 0.5) +  # 宽度改为0.2，线条粗细0.5
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "相对湿度",
        y = "OR",  # y轴标签改为OR
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        # 标题使用宋体（中文）
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),
        
        # x轴标题使用宋体（中文）
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),
        # y轴标题"OR"使用sans字体
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "sans"),
        
        # 坐标轴刻度标签使用sans字体（英文和数字）
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        
        axis.ticks = element_line(linewidth = 0.3),  # 刻度线粗细
        axis.ticks.length = unit(1.0, "mm"),         # 刻度线长度
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 20, family = "sans"),  # 图例文字使用sans字体
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = 0.8),  # 图边框粗细
        
        # 全局字体设置：确保所有文本默认为sans字体
        text = element_text(family = "sans")
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_hum.tiff", plot = p5, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(rhu_lag2/5),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      # 分离设置x轴和y轴标题的字体
      axis.title.x = element_text(face = "bold", size = 30, color = "black", family = "SimSun"),
      axis.title.y = element_text(face = "bold", size = 30, color = "black", family = "sans"),
      panel.border = element_rect(color = "gray", linewidth = 0.5),  # 图边框变细
      axis.line = element_line(linewidth = 0.5, colour = "black"),   # 坐标轴线变细
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      # 全局文本使用sans字体（英文和数字）
      text = element_text(color = "black", size = 30, face = "bold", family = "sans"),
      # 坐标轴刻度标签使用sans字体（英文和数字），并增大字号
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 22, colour = "black", face = "bold", family = "sans"),
      axis.text.y = element_text(size = 22, colour = "black", face = "bold", family = "sans"),
      # 标题为中文，使用宋体
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_hum2 <- ggplot(a, aes(x = x, y = OR)) +
      # 暴露曲线变细为0.5，将linewidth从1.5改为0.5
      geom_line(linewidth = 0.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文，y轴标签改为英文OR
      labs(x = "相对湿度(%)", y = "OR") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt")) +
      # 添加刻度线设置
      theme(
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        # 确保y轴标签使用sans字体
        axis.title.y = element_text(family = "sans"),
        # 确保x轴标签使用宋体
        axis.title.x = element_text(family = "SimSun")
      )
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # ER_plot
    # 导出为TIFF文件
    #ggsave("./ER_plot_hum-lag2.tiff", plot = ER_plot_hum2, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(rhu_lag2/5),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                   ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    model.5.1  <- clogit(case ~ ns(I(rhu_lag2/5)) + strata(case_id)+   ## 设定为每升高 1
                           as.factor(holiday)   + ns(prs_lag0,df=3)+
                           ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                           ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                         na.action=na.omit,
                         data=cases_03.1)
    
    p_linear_rhu <- sprintf("%.3f",anova(ER,model.5.1,test="Chisq")$`Pr(>|Chi|)`[2])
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
  
  model.6=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/5) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(mintmp_lag0,df=3)  +
                               ns(rhu_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(win_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.6, file = "sunshine duration OR（5h）结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    
    p6 <- ggplot(model.6, aes(x = lag, y = or)) +
      geom_point(size = 1, color = "#377eb8") +  # 点大小改为1，与其他图保持一致
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#ff7f00", linewidth = 0.5) +  # 宽度改为0.2，线条粗细0.5
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "日照时数",
        y = "OR",  # y轴标签改为OR
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        # 标题使用宋体（中文）
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),
        
        # x轴标题使用宋体（中文）
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),
        # y轴标题"OR"使用sans字体
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "sans"),
        
        # 坐标轴刻度标签使用sans字体（英文和数字）
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "sans"),
        
        axis.ticks = element_line(linewidth = 0.3),  # 刻度线粗细
        axis.ticks.length = unit(1.0, "mm"),         # 刻度线长度
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 20, family = "sans"),  # 图例文字使用sans字体
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(linewidth = 0.8),  # 图边框粗细
        
        # 全局字体设置：确保所有文本默认为sans字体
        text = element_text(family = "sans")
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_sunshine duration.tiff", plot = p6, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(ssd_lag3/5),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      # 分离设置x轴和y轴标题的字体
      axis.title.x = element_text(face = "bold", size = 30, color = "black", family = "SimSun"),
      axis.title.y = element_text(face = "bold", size = 30, color = "black", family = "sans"),
      panel.border = element_rect(color = "gray", linewidth = 0.5),  # 图边框变细
      axis.line = element_line(linewidth = 0.5, colour = "black"),   # 坐标轴线变细
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      # 全局文本使用sans字体（英文和数字）
      text = element_text(color = "black", size = 30, face = "bold", family = "sans"),
      # 坐标轴刻度标签使用sans字体（英文和数字），并增大字号
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 22, colour = "black", face = "bold", family = "sans"),
      axis.text.y = element_text(size = 22, colour = "black", face = "bold", family = "sans"),
      # 标题为中文，使用宋体
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_ssd3 <- ggplot(a, aes(x = x, y = OR)) +
      # 暴露曲线变细为0.5，将linewidth从1.5改为0.5
      geom_line(linewidth = 0.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文，y轴标签改为英文OR
      labs(x = "日照时数(h)", y = "OR") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt")) +
      # 添加刻度线设置
      theme(
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(1.0, "mm"),
        # 确保y轴标签使用sans字体
        axis.title.y = element_text(family = "sans"),
        # 确保x轴标签使用宋体
        axis.title.x = element_text(family = "SimSun")
      )
    
    
    # x是压强值，y是OR值
    interpolated <- approx(a$OR, a$x, xout = 1)
    
    # 输出结果
    if(!is.na(interpolated$y)) {
      cat("The value of x when OR is approximately 1:\n")
      print(interpolated$y)
    } else {
      cat("No value of x found where OR is approximately 1.\n")
    }
    
    
    
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    
    
    
    # ER_plot
    # 导出为TIFF文件
    #ggsave("./ER_plot_sunshine duration-lag3.tiff", plot = ER_plot_ssd3, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(ssd_lag3/5),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(rhu_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                   ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1) 
    
    model.6.1<- clogit(case ~ ns(I(ssd_lag3/5)) + strata(case_id)+   ## 设定为每升高 1
                         as.factor(holiday)   + ns(prs_lag0,df=3)+
                         ns(rhu_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                         ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                       na.action=na.omit,
                       data=cases_03.1) 
    p_linear_ssd <- sprintf("%.3f",anova(ER,model.6.1,test="Chisq")$`Pr(>|Chi|)`[2])
    
  }    
}


##################### 拼图  #############################

{
  library(patchwork)
  # 使用patchwork拼接图形
  combined_plot <- p1 + p2 +p3+p4+p5+p6+ 
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(tag_levels = "A")
 
  ggsave("combined_lag_p_加疑似_中文.tiff", plot = combined_plot,  device = "tiff", 
         dpi = 300,  width = 15,  height = 10, units = "in")
   
  ggsave("combined_lag_p_加疑似_中文.tiff", 
         plot = combined_plot,  
         device = "tiff", 
         dpi = 300,  
         width = 6.7,       # 英寸（约17厘米）
         height = 3.9,      # 英寸（约10厘米）
         units = "in")
  
  combined_ER <- ER_plot_prs3 + ER_plot_pre4 + ER_plot_win14 + ER_plot_tmin0 + ER_plot_hum2 +
    ER_plot_ssd3 +plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(tag_levels = "A")
  
  
  ggsave("combined_ER_p_中文.tiff", plot = combined_ER,  device = "tiff", 
         dpi = 300,  width = 32,  height = 20, units = "in")
}


##################### 拼图(最后用这个)  #############################
{
  library(patchwork)
  # 使用patchwork拼接图形
  combined_plot <- p1 + p2 +p3+p4+p5+p6+ 
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(tag_levels = "A")
  
  ggsave("combined_lag_p_去2020_中文.tiff", plot = combined_plot,  device = "tiff", 
         dpi = 300,  width = 11,  height = 7, units = "in")
  
  
  combined_ER <- ER_plot_prs3 + ER_plot_pre4 + ER_plot_win14 + ER_plot_tmin0 + ER_plot_hum2 +
    ER_plot_ssd3 +plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(tag_levels = "A")
  
  
  ggsave("combined_ER_p_去2020_中文.tiff", plot = combined_ER,  device = "tiff", 
         dpi = 300,  width = 9,  height = 6, units = "in")
  
}
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_气压.tiff", plot = p1, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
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
    a <- termplot(ER, term=1, se=TRUE, plot=FALSE)
    a <- a[[1]]
    
    a$OR <- exp(a$y)
    a$min <- exp(a$y - 1.96*a$se)
    a$max <- exp(a$y + 1.96*a$se)
    
    # 修改主题，将所有family改为"SimSun"
    mytheme <- theme( 
      axis.title = element_text(face = "bold", size = 34, color = "black", family = "SimSun"),
      panel.border = element_rect(color = "gray"),
      axis.line = element_line(size = 1, colour = "black"),
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      text = element_text(color = "black", size = 30, face = "bold", family = "SimSun"),  # 改为宋体
      axis.text.x = element_text(vjust = 0.8, hjust = 0.8, size = 20, colour = "black", face = "bold", family = "SimSun"),
      axis.title.y = element_text(size = 30, colour = "black", face = "bold", vjust = 2, family = "SimSun"),
      axis.text.y = element_text(size = 20, colour = "black", face = "bold", family = "SimSun"),
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    # 绘制图形，将x轴标签改为中文
    ER_plot_prs3 <- ggplot(a, aes(x = x, y = OR)) +
      geom_line(linewidth = 1.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      # 将x轴标签改为中文
      labs(x = "地表气压(hPa)", y = "比值比(OR)") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt"))
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # 假设你感兴趣的压强区间是 [950, 1000] hPa
    lower_bound <- 900
    upper_bound <- 980
    
    # 过滤数据
    filtered_data <- a %>%
      filter(x >= lower_bound & x <= upper_bound)
    
    # 查找OR的最大值及其对应的x值
    max_OR <- filtered_data %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- filtered_data %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # 导出为TIFF文件
    # ggsave("./ER_plot_气压-lag3.tiff", plot = ER_plot_prs3, device = "tiff", width = 12, height = 5, units = "in", dpi = 300)
    
    # 下面的模型代码保持不变
    ER <- clogit(case ~ ns(I(prs_lag3/10), df = 3) + strata(case_id) +   ## 设定为每升高 1
                   as.factor(holiday) + ns(pre_lag0, df = 3) +
                   ns(ssd_lag0, df = 3) + ns(mintmp_lag0, df = 3) + ns(win_lag0, df = 3) + 
                   ns(rhu_lag0, df = 3),
                 na.action = na.omit,
                 data = cases_03.1)
    
    model.1.1 <- clogit(case ~ ns(I(prs_lag3/10)) + strata(case_id) +   ## 设定为每升高 1
                          as.factor(holiday) + ns(pre_lag0, df = 3) +
                          ns(ssd_lag0, df = 3) + ns(mintmp_lag0, df = 3) + ns(win_lag0, df = 3) + 
                          ns(rhu_lag0, df = 3),
                        na.action = na.omit,
                        data = cases_03.1)
    
    p_linear_prs <- sprintf("%.3f", anova(ER, model.1.1, test = "Chisq")$`Pr(>|Chi|)`[2])
    
  }    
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
  
  model.2=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/1) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(mintmp_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  # write.csv(model.2, file = "precipitation OR结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    p2 <- ggplot(model.2, aes(x = lag, y = or)) +
      geom_point(size = 4, color = "#377eb8") +  
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, color = "#ff7f00", linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "降水量",
        y = "比值比(OR)",
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),  
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),   
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),    
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        legend.position = "bottom",
        legend.title = element_blank(),  
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank()   
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_降水量.tiff", plot = p2, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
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
    
    
    mytheme <- theme( 
      axis.title = element_text(face = "bold", size = 34, color = "black", family = "SimSun"),
      panel.border = element_rect(color = "gray"),
      axis.line = element_line(size = 1, colour = "black"),
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      text = element_text(color = "black", size = 30, face = "bold", family = "SimSun"),  # 基础文本字体
      axis.text.x  = element_text(vjust = 0.8, hjust = 0.8, size = 20, colour = "black", face = "bold", family = "SimSun"),
      axis.title.y = element_text(size = 30, colour = "black", face = "bold", vjust = 2, family = "SimSun"),
      axis.text.y  = element_text(size = 20, colour = "black", face = "bold", family = "SimSun"),
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_pre4 <- ggplot(a, aes(x = x, y = OR)) +
      geom_line(linewidth = 1.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      labs(x = "降水量(mm)", y = "比值比(OR)") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt"))
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    
    # ER_plot
    # 导出为TIFF文件
    # ggsave("./ER_plot_pre-lag4.tiff", plot = ER_plot_pre4, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(pre_lag4/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(win_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)  
    model.2.1 <- clogit(case ~ ns(I(pre_lag4/1)) + strata(case_id)+   ## 设定为每升高 1
                          as.factor(holiday)   + ns(prs_lag0,df=3)+
                          ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(win_lag0,df=3)  + 
                          ns(rhu_lag0,df=3),
                        na.action=na.omit,
                        data=cases_03.1)  
    
    p_linear_pre <- sprintf("%.3f",anova(ER,model.2.1,test="Chisq")$`Pr(>|Chi|)`[2])
    
    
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
  
  model.3=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/1) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(mintmp_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.3, file = "win OR结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    p3 <- ggplot(model.3, aes(x = lag, y = or)) +
      geom_point(size = 4, color = "#377eb8") +  
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, color = "#ff7f00", linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "风速",
        y = "比值比(OR)",
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),  
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),   
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),    
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        legend.position = "bottom",
        legend.title = element_blank(),  
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank()   
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_win.tiff", plot = p3, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(win_lag14/1),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      axis.title = element_text(face = "bold", size = 34, color = "black", family = "SimSun"),
      panel.border = element_rect(color = "gray"),
      axis.line = element_line(size = 1, colour = "black"),
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      text = element_text(color = "black", size = 30, face = "bold", family = "SimSun"),  # 基础文本字体
      axis.text.x  = element_text(vjust = 0.8, hjust = 0.8, size = 20, colour = "black", face = "bold", family = "SimSun"),
      axis.title.y = element_text(size = 30, colour = "black", face = "bold", vjust = 2, family = "SimSun"),
      axis.text.y  = element_text(size = 20, colour = "black", face = "bold", family = "SimSun"),
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_win14 <- ggplot(a, aes(x = x, y = OR)) +
      geom_line(linewidth = 1.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      labs(x = "风速(m/s)", y = "比值比(OR)") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt"))
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    
    # ER_plot
    # 导出为TIFF文件
    #ggsave("./ER_plot_win-lag14.tiff", plot = ER_plot_win14, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(win_lag14/1),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)    
    
    model.3.1 <- clogit(case ~ ns(I(win_lag14/1)) + strata(case_id)+   ## 设定为每升高 1
                          as.factor(holiday)   + ns(prs_lag0,df=3)+
                          ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                          ns(rhu_lag0,df=3),
                        na.action=na.omit,
                        data=cases_03.1)    
    
    p_linear_win <- sprintf("%.3f",anova(ER,model.3.1,test="Chisq")$`Pr(>|Chi|)`[2])
    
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
  
  model.4=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/5) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(rhu_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(win_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.4, file = "tmin OR(℃)结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    p4 <- ggplot(model.4, aes(x = lag, y = or)) +
      geom_point(size = 4, color = "#377eb8") +  
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, color = "#ff7f00", linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "最低温度",
        y = "比值比(OR)",
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),  
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),   
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),    
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        legend.position = "bottom",
        legend.title = element_blank(),  
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank()   
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    
    
    # 导出为TIFF文件
    # ggsave("./Lag-Response_plot_tmin.tiff", plot = p4, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(mintmp_lag0/5),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      axis.title = element_text(face = "bold", size = 34, color = "black", family = "SimSun"),
      panel.border = element_rect(color = "gray"),
      axis.line = element_line(size = 1, colour = "black"),
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      text = element_text(color = "black", size = 30, face = "bold", family = "SimSun"),  # 基础文本字体
      axis.text.x  = element_text(vjust = 0.8, hjust = 0.8, size = 20, colour = "black", face = "bold", family = "SimSun"),
      axis.title.y = element_text(size = 30, colour = "black", face = "bold", vjust = 2, family = "SimSun"),
      axis.text.y  = element_text(size = 20, colour = "black", face = "bold", family = "SimSun"),
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_tmin0 <- ggplot(a, aes(x = x, y = OR)) +
      geom_line(linewidth = 1.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      labs(x = "最低温度(℃)", y = "比值比(OR)") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt"))
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # ER_plot
    # 导出为TIFF文件
    
    #ggsave("./ER_plot_tmin(5℃)-lag0.tiff", plot = ER_plot_tmin0, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(mintmp_lag0/5),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                   ns(rhu_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    model.4.1 <- clogit(case ~ ns(I(mintmp_lag0/5)) + strata(case_id)+   ## 设定为每升高 1
                          as.factor(holiday)   + ns(prs_lag0,df=3)+
                          ns(ssd_lag0,df=3)  + ns(win_lag0,df=3)  + ns(pre_lag0,df=3)  + 
                          ns(rhu_lag0,df=3),
                        na.action=na.omit,
                        data=cases_03.1)
    p_linear_mintmp <- sprintf("%.3f",anova(ER,model.4.1,test="Chisq")$`Pr(>|Chi|)`[2])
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
  
  model.5=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/5) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(mintmp_lag0,df=3)  +
                               ns(ssd_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(win_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.5, file = "hum OR结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    
    p5 <- ggplot(model.5, aes(x = lag, y = or)) +
      geom_point(size = 4, color = "#377eb8") +  
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, color = "#ff7f00", linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "相对湿度",
        y = "比值比(OR)",
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),  
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),   
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),    
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        legend.position = "bottom",
        legend.title = element_blank(),  
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank()   
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_hum.tiff", plot = p5, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(rhu_lag2/5),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      axis.title = element_text(face = "bold", size = 34, color = "black", family = "SimSun"),
      panel.border = element_rect(color = "gray"),
      axis.line = element_line(size = 1, colour = "black"),
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      text = element_text(color = "black", size = 30, face = "bold", family = "SimSun"),  # 基础文本字体
      axis.text.x  = element_text(vjust = 0.8, hjust = 0.8, size = 20, colour = "black", face = "bold", family = "SimSun"),
      axis.title.y = element_text(size = 30, colour = "black", face = "bold", vjust = 2, family = "SimSun"),
      axis.text.y  = element_text(size = 20, colour = "black", face = "bold", family = "SimSun"),
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_hum2 <- ggplot(a, aes(x = x, y = OR)) +
      geom_line(linewidth = 1.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      labs(x = "相对湿度(%)", y = "比值比(OR)") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt"))
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    # ER_plot
    # 导出为TIFF文件
    #ggsave("./ER_plot_hum-lag2.tiff", plot = ER_plot_hum2, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(rhu_lag2/5),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                   ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1)
    
    model.5.1  <- clogit(case ~ ns(I(rhu_lag2/5)) + strata(case_id)+   ## 设定为每升高 1
                           as.factor(holiday)   + ns(prs_lag0,df=3)+
                           ns(ssd_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                           ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                         na.action=na.omit,
                         data=cases_03.1)
    
    p_linear_rhu <- sprintf("%.3f",anova(ER,model.5.1,test="Chisq")$`Pr(>|Chi|)`[2])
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
  
  model.6=ddply(cases_04,.(lag),
                function(cases_04)
                {fit<-clogit(case ~ I(value/5) + strata(case_id)+   ## 设定为每升高 1度
                               as.factor(holiday)  + ns(mintmp_lag0,df=3)  +
                               ns(rhu_lag0,df=3)  + ns(pre_lag0,df=3)  + ns(prs_lag0,df=3)  +
                               ns(win_lag0,df=3),
                             na.action=na.omit, 
                             data=cases_04)
                coef=data.frame(summary(fit)$coefficients)[1,1]
                se=data.frame(summary(fit)$coefficients)[1,3]
                or=data.frame(summary(fit)$conf.int)[1,1] ##计算OR值
                lower=data.frame(summary(fit)$conf.int)[1,3]
                upper=data.frame(summary(fit)$conf.int)[1,4]
                er=(or-1)*100 ## ERR=OR-1
                lower2=(lower-1) *100
                upper2=(upper-1) *100
                #p=data.frame(round(summary(fit)$coef, 4))[1,5]
                p=summary(fit)$coef[1, 5]
                # p[p<0.001]="***"
                # p[p>=0.001 & p<0.01]="**"
                # p[p>=0.01 & p<0.05]="*"
                # p[p>=0.05]=""
                or.95ci<-paste(paste(paste(paste(formatC(round(or, 2), format='f', digits = 2), 
                                                 formatC(round(lower, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                er.95ci<-paste(paste(paste(paste(formatC(round(er, 2), format='f', digits = 2), 
                                                 formatC(round(lower2, 2), format='f', digits = 2),
                                                 sep = " ("), formatC(round(upper2, 2), format='f', 
                                                                      digits = 2), sep = ", "), ")",
                                     sep = ""), p, sep = "")
                p=data.frame(round(summary(fit)$coef, 4))[1,5]
                output=data.frame(coef,se,or,lower,upper,er,lower2,upper2,or.95ci,p,er.95ci)
                print(output)} )
  
  #write.csv(model.6, file = "sunshine duration OR（5h）结果.csv", row.names = TRUE)  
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
    
    # 绘制误差条图
    
    
    p6 <- ggplot(model.6, aes(x = lag, y = or)) +
      geom_point(size = 4, color = "#377eb8") +  
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, color = "#ff7f00", linewidth = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "#4daf4a") +  
      labs(
        title = "日照时数",
        y = "比值比(OR)",
        x = "滞后天数(天)"
      ) +
      theme_bw(base_size = 20) +  
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", colour = "black", size = 36, family = "SimSun"),  
        axis.title.x = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),   
        axis.title.y = element_text(face = "bold", size = 32, colour = "black", family = "SimSun"),    
        axis.text.x = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        axis.text.y = element_text(size = 20, face = "bold", colour = "black", family = "SimSun"),    
        legend.position = "bottom",
        legend.title = element_blank(),  
        panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank()   
      ) +
      scale_color_manual(values = c("#377eb8", "#ff7f00", "#4daf4a")) +
      scale_y_continuous(labels = scales::number_format(accuracy = 0.001))
    
    
    # 导出为TIFF文件
    #ggsave("./Lag-Response_plot_sunshine duration.tiff", plot = p6, device = "tiff", width = 14, height = 7, units = "in", dpi = 300)
    
  }
  
  ############### Exposure-Response plot############### 
  ## 污染物平滑放入模型
  {
    names(cases_03)
    ##尝试去除极值
    # case.2 <- case.1%>% subset(O3_lag_0 <= quantile(case.1$PM10_lag_0,0.995,na.rm = T))
    cases_03.1 <- cases_03
    cases_03.1$case <- as.numeric(ifelse(cases_03.1$case == "onset",1,0))
    
    ER <- clogit(case ~ ns(I(ssd_lag3/5),df=3) + strata(case_id)+   ## 设定为每升高 1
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
    
    
    mytheme <- theme( 
      axis.title = element_text(face = "bold", size = 34, color = "black", family = "SimSun"),
      panel.border = element_rect(color = "gray"),
      axis.line = element_line(size = 1, colour = "black"),
      panel.background = element_blank(),
      strip.background = element_blank(),
      rect = element_rect(fill = "white"),
      text = element_text(color = "black", size = 30, face = "bold", family = "SimSun"),  # 基础文本字体
      axis.text.x  = element_text(vjust = 0.8, hjust = 0.8, size = 20, colour = "black", face = "bold", family = "SimSun"),
      axis.title.y = element_text(size = 30, colour = "black", face = "bold", vjust = 2, family = "SimSun"),
      axis.text.y  = element_text(size = 20, colour = "black", face = "bold", family = "SimSun"),
      plot.title = element_text(family = "SimSun", face = "bold", size = 34, hjust = 0.5),
      legend.position = 'none')
    
    
    ER_plot_ssd3 <- ggplot(a, aes(x = x, y = OR)) +
      geom_line(linewidth = 1.5, color = brewer.pal(7, "Blues")[3]) +
      theme_bw() +
      geom_ribbon(aes(ymin = min, ymax = max), fill = brewer.pal(7, "Blues")[3], alpha = 0.2) + 
      mytheme +
      labs(x = "日照时数(h)", y = "比值比(OR)") +
      geom_rug(alpha = 0.4, sides = "b") +
      geom_hline(aes(yintercept = 1)) +
      theme(plot.margin = margin(t = 30, r = 30, b = 20, l = 40, unit = "pt"))
    
    
    # x是压强值，y是OR值
    interpolated <- approx(a$OR, a$x, xout = 1)
    
    # 输出结果
    if(!is.na(interpolated$y)) {
      cat("The value of x when OR is approximately 1:\n")
      print(interpolated$y)
    } else {
      cat("No value of x found where OR is approximately 1.\n")
    }
    
    
    
    
    # 查找OR的最大值及其对应的x值
    max_OR <- a %>%
      filter(OR == max(OR, na.rm = TRUE))
    
    # 查找OR的最小值及其对应的x值
    min_OR <- a %>%
      filter(OR == min(OR, na.rm = TRUE))
    
    
    
    
    # ER_plot
    # 导出为TIFF文件
    #ggsave("./ER_plot_sunshine duration-lag3.tiff", plot = ER_plot_ssd3, device = "tiff", width = 14, height = 6, units = "in", dpi = 300)
    
    ER <- clogit(case ~ ns(I(ssd_lag3/5),df=3) + strata(case_id)+   ## 设定为每升高 1
                   as.factor(holiday)   + ns(prs_lag0,df=3)+
                   ns(rhu_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                   ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                 na.action=na.omit,
                 data=cases_03.1) 
    
    model.6.1<- clogit(case ~ ns(I(ssd_lag3/5)) + strata(case_id)+   ## 设定为每升高 1
                         as.factor(holiday)   + ns(prs_lag0,df=3)+
                         ns(rhu_lag0,df=3)  + ns(mintmp_lag0,df=3)+ 
                         ns(pre_lag0,df=3)  + ns(win_lag0,df=3),
                       na.action=na.omit,
                       data=cases_03.1) 
    p_linear_ssd <- sprintf("%.3f",anova(ER,model.6.1,test="Chisq")$`Pr(>|Chi|)`[2])
    
  }    
}


##################### 拼图  #############################

{
  library(patchwork)
  # 使用patchwork拼接图形
  combined_plot <- p1 + p2 +p3+p4+p5+p6+ 
    plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(tag_levels = "A")
  
  ggsave("combined_lag_p_加疑似_中文.tiff", plot = combined_plot,  device = "tiff", 
         dpi = 300,  width = 11,  height = 7, units = "in")
  
  
  combined_ER <- ER_plot_prs3 + ER_plot_pre4 + ER_plot_win14 + ER_plot_tmin0 + ER_plot_hum2 +
    ER_plot_ssd3 +plot_layout(ncol = 2, nrow = 3) +
    plot_annotation(tag_levels = "A")
  
  
  ggsave("combined_ER_p_加疑似_中文.tiff", plot = combined_ER,  device = "tiff", 
         dpi = 300,  width = 9,  height = 6, units = "in")
  
}