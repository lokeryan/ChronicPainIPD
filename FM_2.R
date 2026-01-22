library(tidyverse)
library(data.table)
library(multcomp)
library(effsize)
library(writexl)
library(ggpubr)
library(plotly)
library(reshape2)
library(dplyr)
library(tidyr)
library(stringr)
library(forcats)
library(readr)
library(glmnet)
library(pROC)
library(caret)
library(pscl)
library(corrplot)
library(car)
library(readxl)
library(esvis)

fm2_ms <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_2_Data/dk_all_stats.csv",
                   sep = ',')

fm2_dk <- fm2_ms[,1:613]
fm2_sub <- fm2_ms[,614:ncol(fm2_ms)]

fm2_ct <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_2_Data/cortical_thickness.csv",
                   sep = ',')

fm2_icv <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_2_Data/icv_data.csv",
                    sep = ',',
                    row.names = NULL)

fm2_wm <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_2_Data/wm_volumes.csv",
                   sep = ',')


fm2_demo <- read_excel("Clinical_fm_66.xlsx", sheet = "data_66")

fm2_dk <- add_column(fm2_dk, fm2_demo$gp, .after = 'subject')
colnames(fm2_dk)[2] <- 'code'

fm2_dk$code[fm2_dk$code == 0] <- 'FM'
fm2_dk$code[fm2_dk$code == 1] <- 'HC'

fm2_outlier <- scale(fm2_dk[3:ncol(fm2_dk)])
which(abs(fm2_outlier) > 5, arr.ind = T)

data_part <- fm2_dk[, -(1:2)]
data_part[abs(fm2_outlier) > 5] <- NA

fm2_dk[,-(1:2)] <- data_part

########################################################################
#Analyze cortical stats
########################################################################

fm2_results <- lapply(colnames(fm2_dk)[3:ncol(fm2_dk)], 
                      function(region) {
                        
  t_test <- t.test(fm2_dk[[region]] ~ fm2_dk$code)
  
  temp_df <- data.frame(
    value = fm2_dk[[region]],
    group = fm2_dk$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "FM"]
  
  n1 <- sum(fm2_dk$code == "HC")
  n2 <- sum(fm2_dk$code == "FM")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(fm2_dk[[region]][fm2_dk$code == "HC"], na.rm = TRUE),
    SD_Group1 = sd(fm2_dk[[region]][fm2_dk$code == "HC"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(fm2_dk[[region]][fm2_dk$code == "FM"], na.rm = TRUE),
    SD_Group2 = sd(fm2_dk[[region]][fm2_dk$code == "FM"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

fm2_summary <- do.call(rbind, fm2_results)

fm2_summary$significant <- fm2_summary$p_value < 0.05 & abs(fm2_summary$Hedges_g) > 0.5

fm2_summary_2_long <- fm2_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(fm2_summary_2_long, aes(x = Hedges_g, y = -log10(p_value))) +
  geom_point(aes(color = significant), alpha = 0.7, size = 2) +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  geom_text(aes(label = ifelse(significant, Region, "")), hjust = 1.1, vjust = 0.5, size = 3) +
  scale_color_manual(values = c("grey", "red")) +
  labs(x = "Effect Size (Hedge's g)", 
       y = "-log10(p-value)", 
       title = "Volcano Plot of Brain Regions", 
       color = "Significant") +
  theme_minimal() +
  theme(legend.position = "top") + 
  facet_wrap(~Measurement) +
  xlim(-2,2)

fm2_summary_long <- fm2_summary_2_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))


fm2_summary_long <- fm2_summary_long %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

FM2_Cortical_Table <- subset(fm2_summary_long, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                           'GausCurv'))

write_xlsx(FM2_Cortical_Table, "FM2_Cortical.xlsx")

regions <- fm2_summary_long$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

fm2_summary_long <- fm2_summary_long %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))


fm2_figure <- subset(fm2_summary_long, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                     select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

fm2_figure$Measurement[fm2_figure$Measurement == 'SurfArea'] <- 'Surface Area'
fm2_figure$Measurement[fm2_figure$Measurement == 'GrayVol'] <- 'Volume'
fm2_figure$Measurement[fm2_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
fm2_figure$Measurement[fm2_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
fm2_figure$Measurement[fm2_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(fm2_figure)[which(names(fm2_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(fm2_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in FM vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

fm2_figure <- fm2_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()


########################################################################
#subcort analysis 
########################################################################

fm2_sub
fm2_demogroup <- fm2_dk[,1:2]

fm2_sub <- cbind(fm2_demogroup, fm2_sub)

fm2_sub_results <- lapply(colnames(fm2_sub)[3:ncol(fm2_sub)], 
                          function(region) {
                            
  t_test <- t.test(fm2_sub[[region]] ~ fm2_sub$code)
  
  d_result <- cohen.d(fm2_sub[[region]] ~ fm2_sub$code)
  d_value <- d_result$estimate
  
  n1 <- sum(fm2_sub$code == "HC")
  n2 <- sum(fm2_sub$code == "FM")
  
  se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
  ci_lower <- d_value - 1.96 * se_d
  ci_upper <- d_value + 1.96 * se_d
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(fm2_sub[[region]][fm2_sub$code == "HC"], na.rm = TRUE),
    SD_Group1 = sd(fm2_sub[[region]][fm2_sub$code == "HC"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(fm2_sub[[region]][fm2_sub$code == "FM"], na.rm = TRUE),
    SD_Group2 = sd(fm2_sub[[region]][fm2_sub$code == "FM"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Cohen_d = d_value,
    SE_Cohen_d = se_d,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

fm2_sub_summary <- do.call(rbind, fm2_sub_results)

fm2_sub_summary$significant <- fm2_sub_summary$p_value < 0.05 & abs(fm2_sub_summary$Cohen_d) > 0.5

ggplot(fm2_sub_summary, aes(x = -Cohen_d, y = -log10(p_value))) +
  geom_point(aes(color = significant), alpha = 0.7, size = 2) +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  geom_text(aes(label = ifelse(significant, Region, "")), hjust = 1.1, vjust = 0.5, size = 3) +
  scale_color_manual(values = c("grey", "red")) +
  labs(x = "Effect Size (Cohen's d)", 
       y = "-log10(p-value)", 
       title = "Volcano Plot of Brain Regions", 
       color = "Significant") +
  theme_minimal() +
  theme(legend.position = "top")

fm2_sub_summary <- fm2_sub_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) 

#######################################################################
#Cortical thickness
#######################################################################

fm2_ct

fm2_ct$code <- fm2_dk$code

ggplot(fm2_ct, aes(x = code, y = lh_thickness, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal() 

ggplot(fm2_ct, aes(x = code, y = rh_thickness, fill = code)) + 
  geom_jitter(width = .2) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

#######################################################################
#ICV
#######################################################################

fm2_icv

fm2_icv$ICV <- NULL
colnames(fm2_icv)[1] <- "SubjectID"
colnames(fm2_icv)[2] <- "ICV"

fm2_icv$code <- fm2_dk$code

ggplot(fm2_icv, aes(x = code, y = ICV, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

#######################################################################
#WM Analysis 
#######################################################################

fm2_wm

fm2_wm <- add_column(fm2_wm, fm2_dk$code, .after = 'subjectID')
colnames(fm2_wm)[2] <- 'code'

fm2_wm_results <- lapply(colnames(fm2_wm)[3:ncol(fm2_wm)], 
                         function(region) {
                           
   t_test <- t.test(fm2_wm[[region]] ~ fm2_wm$code)
   
   d_result <- cohen.d(fm2_wm[[region]] ~ fm2_wm$code)
   d_value <- d_result$estimate
   
   n1 <- sum(fm2_wm$code == "HC")
   n2 <- sum(fm2_wm$code == "FM")
   
   se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
   ci_lower <- d_value - 1.96 * se_d
   ci_upper <- d_value + 1.96 * se_d
   
   data.frame(
     Region = region,
     p_value = t_test$p.value,
     Mean_Group1 = mean(fm2_wm[[region]][fm2_wm$code == "HC"], na.rm = TRUE),
     Mean_Group2 = mean(fm2_wm[[region]][fm2_wm$code == "FM"], na.rm = TRUE),
     t_statistic = t_test$statistic,
     Cohen_d = d_value,
     SE_Cohen_d = se_d,
     CI_lower = ci_lower,
     CI_upper = ci_upper
   )
 })


fm2_wm_summary <- do.call(rbind, fm2_wm_results)

fm2_wm_summary$significant <- fm2_wm_summary$p_value < 0.05 & abs(fm2_wm_summary$Cohen_d) > 0.5

ggplot(fm2_wm_summary, aes(x = Cohen_d, y = -log10(p_value))) +
  geom_point(aes(color = significant), alpha = 0.7, size = 2) +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  geom_text(aes(label = ifelse(significant, Region, "")), hjust = 1.1, vjust = 0.5, size = 3) +
  scale_color_manual(values = c("grey", "red")) +
  labs(x = "Effect Size (Cohen's d)", 
       y = "-log10(p-value)", 
       title = "Volcano Plot of Brain Regions", 
       color = "Significant") +
  theme_minimal() +
  theme(legend.position = "top") 

fm2_wm_summary <- fm2_wm_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) 

######################################################################

fm2vol <- fm2_dk %>%
  select(ends_with("GrayVol"))

fm2_vol <- cbind(fm2_icv, fm2vol)

fm2_vol_results <- lapply(colnames(fm2_vol)[4:ncol(fm2_vol)], function(region) {
  
  # Raw ROI volume
  value_raw <- fm2_vol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- fm2_vol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(fm2_vol$code)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ fm2_vol$code)
  
  temp_df <- data.frame(
    value = value_adj,
    group = fm2_vol$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "FM"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(fm2_vol$code == "HC" & !is.na(value_adj))
  n2 <- sum(fm2_vol$code == "FM" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[fm2_vol$code == "HC"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[fm2_vol$code == "HC"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[fm2_vol$code == "FM"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[fm2_vol$code == "FM"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

fm2_vol_summary <- do.call(rbind, fm2_vol_results)







