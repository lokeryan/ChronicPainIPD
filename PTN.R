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
library(psych)

PTN_ms <- read.csv("R:/43_Ryan_Loke/from the lab computer/PTN_Data/dk_all_stats.csv",
                        sep = ',')

ptn_dk <- PTN_ms[,1:613]
ptn_sub <- PTN_ms[,614:ncol(PTN_ms)]

ptn_ct <- read.csv("R:/43_Ryan_Loke/from the lab computer/PTN_Data/cortical_thickness.csv",
                        sep = ',')

ptn_icv <- read.csv("R:/43_Ryan_Loke/from the lab computer/PTN_Data/icv_data.csv",
                         sep = ',',
                         row.names = NULL)

ptn_wm <- read.csv("R:/43_Ryan_Loke/from the lab computer/PTN_Data/wm_volumes.csv",
                        sep = ',')

ptn_demo <- read.csv("R:/43_Ryan_Loke/from the lab computer/PTN_Data/participants.tsv",
                                sep = '\t')

ptn_dk <- ptn_dk %>%
  left_join(ptn_demo, by = c("subject" = "participant_id")) %>%
  relocate(group, .after = subject)

ptn <- ptn_dk
ptn <- merge(
  ptn, ptn_demo[, c("participant_id","sex")],
  by.x = "subject",
  by.y = "participant_id",
  all.x = T,
  sort = F
)



group_index <- which(names(ptn) == "code")
sex_index <- which(names(ptn) == "sex")

# If 'sex' is not already in the right place, reorder
if (sex_index != group_index + 1) {
  col_order <- append(names(ptn)[-sex_index], "sex", after = group_index)
  ptn <- ptn[, col_order]
}

colnames(ptn_dk)[which(names(ptn_dk) == "group")] <- "code"

ptn_dk <- ptn_dk[, 1:614]

ptntest <- ptn_dk %>%
  select(ends_with(c("subject","SurfArea","GrayVol","ThickAvg","GausCurv","MeanCurv")))

ptn_outlier <- scale(ptntest[2:ncol(ptntest)])
which(abs(ptn_outlier) > 5, arr.ind = T)

colnames(ptn_outlier)[which(abs(ptn_outlier) > 8, arr.ind = T)[,2]]

ptn_cleaned <- ptn_dk

data_part <- ptn_cleaned[, -(1:2)]
data_part[abs(ptn_outlier) > 5] <- NA

ptn_cleaned[,-(1:2)] <- data_part

#########################################################################
#Analysis
#########################################################################


ptn_results <- lapply(colnames(ptn_dk)[3:ncol(ptn_dk)], 
                             function(region) {
                               
 t_test <- t.test(ptn_dk[[region]] ~ ptn_dk$code)
 
 temp_df <- data.frame(
   value = ptn_dk[[region]],
   group = ptn_dk$code
 )
 
 g_result <- hedg_g(value ~ group, data = temp_df)
 g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "patient"]
 
 n1 <- sum(ptn_dk$code == "HC")
 n2 <- sum(ptn_dk$code == "patient")
 
 se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
 ci_lower <- g_value - 1.96 * se_g
 ci_upper <- g_value + 1.96 * se_g
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(ptn_dk[[region]][ptn_dk$code == "HC"], na.rm = TRUE),
   SD_Group1 = sd(ptn_dk[[region]][ptn_dk$code == "HC"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(ptn_dk[[region]][ptn_dk$code == "patient"], na.rm = TRUE),
   SD_Group2 = sd(ptn_dk[[region]][ptn_dk$code == "patient"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Hedges_g = g_value,
   SE_Hedges_g = se_g,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

ptn_summary <- do.call(rbind, ptn_results)

ptn_summary$significant <- ptn_summary$p_value < 0.05 & abs(ptn_summary$Hedges_g) > 0.5

ptn_summary_long <- ptn_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(ptn_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
  geom_point(aes(color = significant), alpha = 0.7, size = 2) +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  geom_text(aes(label = ifelse(significant, region, "")), hjust = 1.1, vjust = 0.5, size = 3) +
  scale_color_manual(values = c("grey", "red")) +
  labs(x = "Effect Size (Hedge's g)", 
       y = "-log10(p-value)", 
       title = "Volcano Plot of Brain Regions", 
       color = "Significant") +
  theme_minimal() +
  theme(legend.position = "top") + 
  facet_wrap(~Measurement) + 
  xlim(-2,2)

ptn_summary_long <- ptn_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- ptn_summary_long$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

ptn_summary_long <- ptn_summary_long %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))


ptn_figure <- subset(ptn_summary_long, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                          select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

ptn_figure$Measurement[ptn_figure$Measurement == 'SurfArea'] <- 'Surface Area'
ptn_figure$Measurement[ptn_figure$Measurement == 'GrayVol'] <- 'Volume'
ptn_figure$Measurement[ptn_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
ptn_figure$Measurement[ptn_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
ptn_figure$Measurement[ptn_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(ptn_figure)[which(names(ptn_figure) == "Hedges_g")] <- "Hedge's G"

xyz <- ggplot(ptn_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in PTN vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 



ptn_figure  <- ptn_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

#######################################################################
#Redo with outliers removed
#######################################################################

ptn_results_2 <- lapply(colnames(ptn_cleaned)[3:ncol(ptn_cleaned)], 
                      function(region) {
                        
  t_test <- t.test(ptn_cleaned[[region]] ~ ptn_cleaned$code)
  
  temp_df <- data.frame(
    value = ptn_cleaned[[region]],
    group = ptn_cleaned$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "patient"]
  
  n1 <- sum(ptn_cleaned$code == "HC")
  n2 <- sum(ptn_cleaned$code == "patient")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(ptn_cleaned[[region]][ptn_cleaned$code == "HC"], na.rm = TRUE),
    SD_Group1 = sd(ptn_cleaned[[region]][ptn_cleaned$code == "HC"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(ptn_cleaned[[region]][ptn_cleaned$code == "patient"], na.rm = TRUE),
    SD_Group2 = sd(ptn_cleaned[[region]][ptn_cleaned$code == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

ptn_summary_2 <- do.call(rbind, ptn_results_2)

ptn_summary_2$significant <- ptn_summary_2$p_value < 0.05 & abs(ptn_summary_2$Hedges_g) > 0.5

ptn_summary_2_long <- ptn_summary_2 %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(ptn_summary_2_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

ptn_summary_long_2 <- ptn_summary_2_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- ptn_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

ptn_summary_long_2 <- ptn_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

ptn_summary_long_2 <- ptn_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

PTN_Cortical <- subset(ptn_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(PTN_Cortical, "PTN_Cortical.xlsx")


ptn_figure_2 <- subset(ptn_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                     select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

ptn_figure_2$Measurement[ptn_figure_2$Measurement == 'SurfArea'] <- 'Surface Area'
ptn_figure_2$Measurement[ptn_figure_2$Measurement == 'GrayVol'] <- 'Volume'
ptn_figure_2$Measurement[ptn_figure_2$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
ptn_figure_2$Measurement[ptn_figure_2$Measurement == 'MeanCurv'] <- 'Mean Curvature'
ptn_figure_2$Measurement[ptn_figure_2$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(ptn_figure_2)[which(names(ptn_figure_2) == "Hedges_g")] <- "Hedge's G"

ggplot(ptn_figure_2, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in PTN vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

ptn_figure_2 <- ptn_figure_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

ptn_figure_filt <- ptn_figure_2 %>%
  filter(FDR < 0.05)

ptn_figure_filt %>%
  filter(Measurement == 'Surface Area') %>%
  ggplot(aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes of Surface Area in PTN vs Controls") +
  theme(legend.position = 'none') 

ptn_figure_filt %>%
  filter(Measurement == 'Volume') %>%
  ggplot(aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes of Volume in PTN vs Controls") +
  theme(legend.position = 'none') 

ptn_figure_filt %>%
  filter(Measurement == 'Gaussian Curvature') %>%
  ggplot(aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes of Gaussian Curvature in PTN vs Controls") +
  theme(legend.position = 'none') 

ptn_figure_filt %>%
  filter(Measurement == 'Mean Curvature') %>%
  ggplot(aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes of Mean Curvature in PTN vs Controls") +
  theme(legend.position = 'bottom') 

#######################################################################
#subcort analysis 
#######################################################################

ggplot(ptn_sub, aes(x = code, y = Left.Hippocampus)) + 
  geom_boxplot() + 
  geom_point() + 
  theme_minimal() + 
  stat_compare_means(method = 't.test')


ptn_sub

ptn_demogroup <- ptn_dk[,1:2]

ptn_sub <- cbind(ptn_demogroup, ptn_sub)

ptn_sub_outlier <- scale(ptn_sub[3:ncol(ptn_sub)])
which(abs(ptn_sub_outlier) > 7, arr.ind = T)

ptn_sub_results <- lapply(colnames(ptn_sub)[3:ncol(ptn_sub)], 
                               function(region) {
                                 
 t_test <- t.test(ptn_sub[[region]] ~ ptn_sub$code)
 
 d_result <- effsize::cohen.d(ptn_sub[[region]] ~ ptn_sub$code)
 d_value <- d_result$estimate
 
 n1 <- sum(ptn_sub$code == "HC")
 n2 <- sum(ptn_sub$code == "patient")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(ptn_sub[[region]][ptn_sub$code == "HC"], na.rm = TRUE),
   SD_Group1 = sd(ptn_sub[[region]][ptn_sub$code == "HC"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(ptn_sub[[region]][ptn_sub$code == "patient"], na.rm = TRUE),
   SD_Group2 = sd(ptn_sub[[region]][ptn_sub$code == "patient"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

ptn_sub_summary <- do.call(rbind, ptn_sub_results)

ptn_sub_summary$significant <- ptn_sub_summary$p_value < 0.05 & abs(ptn_sub_summary$Cohen_d) > 0.5

ggplot(ptn_sub_summary, aes(x = Cohen_d, y = -log10(p_value))) +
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

ptn_sub_summary <- ptn_sub_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

#######################################################################
#Cortical thickness
#######################################################################

ptn_ct

ptn_ct$code <- ptn_dk$code
ptn_ct$sex <- NULL

ggplot(ptn_ct, aes(x = code, y = lh_thickness, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal() 

ggplot(ptn_ct, aes(x = code, y = rh_thickness, fill = code)) + 
  geom_jitter(width = .2) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

describeBy(ptn_ct, group = ptn_ct$code)
effsize::cohen.d(ptn_ct$lh_thickness ~ ptn_ct$code)
effsize::cohen.d(ptn_ct$rh_thickness ~ ptn_ct$code)


#######################################################################
#ICV
#######################################################################

ptn_icv

ptn_icv$ICV <- NULL
colnames(ptn_icv)[1] <- "SubjectID"
colnames(ptn_icv)[2] <- "ICV"

ptn_icv$code <- ptn_dk$code

ggplot(ptn_icv, aes(x = code, y = ICV, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

#######################################################################
#WM Analysis 
#######################################################################

ptn_wm <- add_column(ptn_wm, ptn_dk$code, .after = 'subjectID')
colnames(ptn_wm)[2] <- 'code'

ptn_wm_results <- lapply(colnames(ptn_wm)[3:ncol(ptn_wm)], 
                              function(region) {
                                
  t_test <- t.test(ptn_wm[[region]] ~ ptn_wm$code)
  
  d_result <- cohen.d(ptn_wm[[region]] ~ ptn_wm$code)
  d_value <- d_result$estimate
  
  n1 <- sum(ptn_wm$code == "HC")
  n2 <- sum(ptn_wm$code == "patient")
  
  se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
  ci_lower <- d_value - 1.96 * se_d
  ci_upper <- d_value + 1.96 * se_d
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(ptn_wm[[region]][ptn_wm$code == "HC"], na.rm = TRUE),
    Mean_Group2 = mean(ptn_wm[[region]][ptn_wm$code == "patient"], na.rm = TRUE),
    t_statistic = t_test$statistic,
    Cohen_d = d_value,
    SE_Cohen_d = se_d,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

ptn_wm_summary <- do.call(rbind, ptn_wm_results)

ptn_wm_summary$significant <- ptn_wm_summary$p_value < 0.05 & abs(ptn_wm_summary$Cohen_d) > 0.5

ggplot(ptn_wm_summary, aes(x = Cohen_d, y = -log10(p_value))) +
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

#############################################################################
#Sex analysis 
#############################################################################

ptn
ptn$sex[ptn$sex == 0] <- 'female'
ptn$sex[ptn$sex == 1] <- 'male'

ptn_m <- subset(ptn, sex == 'male')
ptn_f <- subset(ptn, sex == 'female')

ptn_m_results <- lapply(colnames(ptn_m)[4:ncol(ptn_m)], function(region) {
  
  t_test <- t.test(ptn_m[[region]] ~ ptn_m$code)
  
  temp_df <- data.frame(
    value = ptn_m[[region]],
    group = ptn_m$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "patient"]
  
  n1 <- sum(ptn_m$code == "HC")
  n2 <- sum(ptn_m$code == "patient")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(ptn_m[[region]][ptn_m$code == "HC"], na.rm = TRUE),
    SD_Group1 = sd(ptn_m[[region]][ptn_m$code == "HC"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(ptn_m[[region]][ptn_m$code == "patient"], na.rm = TRUE),
    SD_Group2 = sd(ptn_m[[region]][ptn_m$code == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

ptn_m_summary <- do.call(rbind, ptn_m_results)

ptn_m_summary$significant <- ptn_m_summary$p_value < 0.05 & abs(ptn_m_summary$Hedges_g) > 0.5

ptn_m_summary_long <- ptn_m_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(ptn_m_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

ptn_m_longer <- ptn_m_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- ptn_m_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

ptn_m_longer <- ptn_m_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

ptn_m_longer <- ptn_m_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

ptn_m_Cortical_table <- subset(ptn_m_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                          'GausCurv'))

write_xlsx(ptn_m_Cortical_table, "ptn_m_Cortical.xlsx")


ptn_m_figure <- subset(ptn_m_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                            select = c('hemi','region','Hedges_g','Measurement','p_value'))

ptn_m_figure$Measurement[ptn_m_figure$Measurement == 'SurfArea'] <- 'Surface Area'
ptn_m_figure$Measurement[ptn_m_figure$Measurement == 'GrayVol'] <- 'Volume'
ptn_m_figure$Measurement[ptn_m_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
ptn_m_figure$Measurement[ptn_m_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
ptn_m_figure$Measurement[ptn_m_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(ptn_m_figure)[which(names(ptn_m_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(ptn_m_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.3,1.3)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in PTN vs Controls in Males") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

ptn_m_figure <- ptn_m_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

#######################################################################

ptn_f_results <- lapply(colnames(ptn_f)[4:ncol(ptn_f)], function(region) {
  
  t_test <- t.test(ptn_f[[region]] ~ ptn_f$code)
  
  temp_df <- data.frame(
    value = ptn_f[[region]],
    group = ptn_f$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "patient"]
  
  n1 <- sum(ptn_f$code == "HC")
  n2 <- sum(ptn_f$code == "patient")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(ptn_f[[region]][ptn_f$code == "HC"], na.rm = TRUE),
    SD_Group1 = sd(ptn_f[[region]][ptn_f$code == "HC"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(ptn_f[[region]][ptn_f$code == "patient"], na.rm = TRUE),
    SD_Group2 = sd(ptn_f[[region]][ptn_f$code == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

ptn_f_summary <- do.call(rbind, ptn_f_results)

ptn_f_summary$significant <- ptn_f_summary$p_value < 0.05 & abs(ptn_f_summary$Hedges_g) > 0.5

ptn_f_summary_long <- ptn_f_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(ptn_f_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

ptn_f_longer <- ptn_f_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- ptn_f_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

ptn_f_longer <- ptn_f_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

ptn_f_longer <- ptn_f_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

ptn_f_Cortical_table <- subset(ptn_f_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                'GausCurv'))

write_xlsx(ptn_f_Cortical_table, "ptn_f_Cortical.xlsx")


ptn_f_figure <- subset(ptn_f_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                       select = c('hemi','region','Hedges_g','Measurement','p_value'))

ptn_f_figure$Measurement[ptn_f_figure$Measurement == 'SurfArea'] <- 'Surface Area'
ptn_f_figure$Measurement[ptn_f_figure$Measurement == 'GrayVol'] <- 'Volume'
ptn_f_figure$Measurement[ptn_f_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
ptn_f_figure$Measurement[ptn_f_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
ptn_f_figure$Measurement[ptn_f_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(ptn_f_figure)[which(names(ptn_f_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(ptn_f_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.3,1.3)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in PTN vs Controls in Females") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

ptn_f_figure <- ptn_f_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()


#######################################################################
#Cortical thickness with carbmazepine dose analysis
#######################################################################

ptn_patients <- subset(ptn_demo, group == 'patient')

ptn_patients <- ptn_patients %>%
  mutate(
    cbz_dosage = str_match(
      Pharm_treatment,
      "(?i)\\bCBZ\\s*\\(\\s*([0-9]+(?:\\.[0-9]+)?)\\s*\\)"
    )[, 2] |> as.numeric()
  )

ptn_patient_data <- subset(ptn_cleaned, code == 'patient')

ptn_patient_data <- add_column(ptn_patient_data, ptn_patients$cbz_dosage, .after = 'code')

colnames(ptn_patient_data)[3] <- 'cbz_dosage'

ggplot(ptn_patient_data, aes(x = cbz_dosage, y = rh_fusiform_ThickAvg)) + 
  geom_point() + 
  theme_bw() + 
  geom_smooth(method = 'lm') + 
  stat_cor(method = 'pearson')

model1 <- lm(lh_fusiform_ThickAvg ~ cbz_dosage, data = ptn_patient_data)
summary(model1)
summary(lm(rh_fusiform_ThickAvg ~ cbz_dosage, data = ptn_patient_data))

merged_df <- merge(
  ptn_patient_data,
  ptn_patients,
  by.x = "subject",         # column in ptn_patient_data
  by.y = "participant_id",  # column in ptn_patients
  all.x = TRUE
)


model2 <- lm(lh_fusiform_ThickAvg ~ cbz_dosage.x + age + sex, 
             data = merged_df)
summary(model2)
summary(lm(rh_fusiform_ThickAvg ~ cbz_dosage.x + age + sex, data = merged_df))

summary(lm(rh_fusiform_ThickAvg ~ cbz_dosage.x + age + sex + Disease_duration + Sindou_grade,
             data = merged_df))
summary(lm(lh_fusiform_ThickAvg ~ cbz_dosage.x + age + sex + Disease_duration + Sindou_grade,
           data = merged_df))

ggplot(merged_df, aes(x = Disease_duration, y = cbz_dosage.x, color = as.factor(sex)))+ 
  geom_point() + 
  theme_bw() + 
  geom_smooth(method = 'lm')


summary(lm(rh_fusiform_ThickAvg ~ cbz_dosage.x + age + sex + Disease_duration,
           data = merged_df))
summary(lm(lh_fusiform_ThickAvg ~ cbz_dosage.x + age + sex + Disease_duration,
           data = merged_df))

write_xlsx(merged_df, "ptn_data.xlsx")

#############################################################################

pvol <- ptn_dk %>%
  select(ends_with("GrayVol"))


pvol <- cbind(ptn_icv, pvol)

pvol_results <- lapply(colnames(pvol)[4:ncol(pvol)], function(region) {
  
  # Raw ROI volume
  value_raw <- pvol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- pvol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(pvol$code)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ pvol$code)
  
  temp_df <- data.frame(
    value = value_adj,
    group = pvol$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "patient"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(pvol$code == "HC" & !is.na(value_adj))
  n2 <- sum(pvol$code == "patient" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[pvol$code == "HC"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[pvol$code == "HC"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[pvol$code == "patient"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[pvol$code == "patient"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

pvol_summary <- do.call(rbind, pvol_results)




