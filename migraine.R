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

#Set up dataframes

migraine_ms <- read.csv("R:/43_Ryan_Loke/from the lab computer/Migraine_Data/dk_all_stats.csv",
                    sep = ',')

migraine_dk <- migraine_ms[,1:613]
migraine_sub <- migraine_ms[,614:ncol(migraine_ms)]

migraine_ct <- read.csv("R:/43_Ryan_Loke/from the lab computer/Migraine_Data/cortical_thickness.csv",
                    sep = ',')

migraine_icv <- read.csv("R:/43_Ryan_Loke/from the lab computer/Migraine_Data/icv_data.csv",
                     sep = ',',
                     row.names = NULL)

migraine_wm <- read.csv("R:/43_Ryan_Loke/from the lab computer/Migraine_Data/wm_volumes.csv",
                    sep = ',')

migraine_full_demo <- read_excel(path = "R:/43_Ryan_Loke/migraine/2018-07-02_second_version_merge_without_genetics_no_passw.xlsx")
migraine_full_demo <- migraine_full_demo[1:208,]

migraine_demo <- as.data.frame(migraine_ms$subject)
colnames(migraine_demo)[which(names(migraine_demo) == "migraine_ms$subject")] <- "subjectID"

migraine_demo$code <- ifelse(grepl("^sub-(70|71)", as.character(migraine_demo$subjectID)),
                             'migraine',
                             ifelse(grepl("^sub-75", as.character(migraine_demo$subjectID)),
                                    'healthy control', NA))

migraine_demo$id <- sub("sub-","",migraine_demo$subjectID)
migraine_demo_merged <- merge(migraine_demo, migraine_full_demo, by = 'id')

migraine_demo_merged %>%
  group_by(code, sex) %>%
  summarise(mean = mean(age_at_screening, na.rm = T), 
            sd = sd(age_at_screening, na.rm = T),
            n = n())

migraine_dk <- add_column(migraine_dk, migraine_demo$code, .after = 'subject')

migraine <- migraine_dk
migraine <- add_column(migraine, migraine_demo_merged$sex, .after = 'code' )
colnames(migraine)[3] <- 'sex'

migraine_test <- migraine_dk %>%
  select(ends_with(c("subject","SurfArea","GrayVol","ThickAvg","GausCurv","MeanCurv")))

migraine_outlier <- scale(migraine_test[2:ncol(migraine_test)])  
which(abs(migraine_outlier) > 5, arr.ind = T)


colnames(migraine_dk)[which(names(migraine_dk) == "migraine_demo$code")] <- "code"

migraine_sub <- cbind(migraine_demo, migraine_sub)

#########################################################################
#Cortical Analysis
#########################################################################


migraine_results <- lapply(colnames(migraine_dk)[3:ncol(migraine_dk)], 
                       function(region) {
                         
 t_test <- t.test(migraine_dk[[region]] ~ migraine_dk$code)
 
 d_result <- cohen.d(migraine_dk[[region]] ~ migraine_dk$code)
 d_value <- d_result$estimate
 
 n1 <- sum(migraine_dk$code == "healthy control")
 n2 <- sum(migraine_dk$code == "migraine")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(migraine_dk[[region]][migraine_dk$code == "healthy control"], na.rm = TRUE),
   SD_Group1 = sd(migraine_dk[[region]][migraine_dk$code == "healthy control"], na.rm = TRUE),
   Mean_Group2 = mean(migraine_dk[[region]][migraine_dk$code == "migraine"], na.rm = TRUE),
   SD_Group2 = sd(migraine_dk[[region]][migraine_dk$code == "migraine"], na.rm = TRUE),
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

migraine_summary <- do.call(rbind, migraine_results)

migraine_summary$significant <- migraine_summary$p_value < 0.05 & abs(migraine_summary$Cohen_d) > 0.5

migraine_summary_long <- migraine_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(migraine_summary_long, aes(x = -Cohen_d, y = -log10(p_value))) +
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
  theme(legend.position = "top") + 
  facet_wrap(~Measurement) + 
  xlim(-2,2) + 
  ylim(0,6)


migraine_long <- migraine_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- migraine_long$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

migraine_long <- migraine_long %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

migraine_figure <- subset(migraine_long, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg'),
                      select = c('hemi','region','Cohen_d','Measurement','p_value'))

migraine_figure$Measurement[migraine_figure$Measurement == 'SurfArea'] <- 'Surface Area'
migraine_figure$Measurement[migraine_figure$Measurement == 'GrayVol'] <- 'Volume'
migraine_figure$Measurement[migraine_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
migraine_figure$Measurement[migraine_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'

migraine_figure <- migraine_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup() 

ggplot(migraine_figure, aes(fill = -Cohen_d)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1, 1)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region between individuals with migraine and healthy controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature")), ncol = 1) + 
  theme(legend.position = c(1,.63)) 

#########################################################################
#Subcortical analysis 
#########################################################################

migraine_sub

migraine_sub_results <- lapply(colnames(migraine_sub)[3:ncol(migraine_sub)], 
                           function(region) {
                             
 t_test <- t.test(migraine_sub[[region]] ~ migraine_sub$code)
 
 d_result <- cohen.d(migraine_sub[[region]] ~ migraine_sub$code)
 d_value <- d_result$estimate
 
 n1 <- sum(migraine_sub$code == "healthy control")
 n2 <- sum(migraine_sub$code == "migraine")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(migraine_sub[[region]][migraine_sub$code == "healthy control"], na.rm = TRUE),
   SD_Group1 = sd(migraine_sub[[region]][migraine_sub$code == "healthy control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(migraine_sub[[region]][migraine_sub$code == "migraine"], na.rm = TRUE),
   SD_Group2 = sd(migraine_sub[[region]][migraine_sub$code == "migraine"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

migraine_sub_summary <- do.call(rbind, migraine_sub_results)

migraine_sub_summary$significant <- migraine_sub_summary$p_value < 0.05 & abs(migraine_sub_summary$Cohen_d) > 0.5

ggplot(migraine_sub_summary, aes(x = Cohen_d, y = -log10(p_value))) +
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
  theme(legend.position = "top") + 
  xlim(-2,2)+ 
  ylim(0,3)

migraine_sub_summary <- migraine_sub_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

#########################################################################
#CT
#########################################################################

migraine_ct

migraine_ct$code <- migraine_demo$code

ggplot(migraine_ct, aes(x = code, y = lh_thickness, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

ggplot(migraine_ct, aes(x = code, y = rh_thickness, fill = code)) + 
  geom_jitter(width = .2) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

#########################################################################
#ICV
#########################################################################

migraine_icv

migraine_icv$ICV <- NULL
colnames(migraine_icv)[1] <- "SubjectID"
colnames(migraine_icv)[2] <- "ICV"

migraine_icv$code <- migraine_demo$code

ggplot(migraine_icv, aes(x = code, y = ICV, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_violin(width = .3, alpha = .3) + 
  geom_boxplot(width = .1, alpha = .2) + 
  stat_compare_means(method = 't.test') + 
  theme_minimal()

#########################################################################
#WM
#########################################################################

migraine_wm

migraine_wm <- add_column(migraine_wm, migraine_demo$code, .after = 'subjectID')
colnames(migraine_wm)[2] <- "code"

migraine_wm_results <- lapply(colnames(migraine_wm)[3:ncol(migraine_wm)], 
                               function(region) {
                                 
 t_test <- t.test(migraine_wm[[region]] ~ migraine_wm$code)
 
 d_result <- cohen.d(migraine_wm[[region]] ~ migraine_wm$code)
 d_value <- d_result$estimate
 
 n1 <- sum(migraine_wm$code == "healthy control")
 n2 <- sum(migraine_wm$code == "migraine")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(migraine_wm[[region]][migraine_wm$code == "healthy control"], na.rm = TRUE),
   Mean_Group2 = mean(migraine_wm[[region]][migraine_wm$code == "migraine"], na.rm = TRUE),
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

migraine_wm_summary <- do.call(rbind, migraine_wm_results)

migraine_wm_summary$significant <- migraine_wm_summary$p_value < 0.05 & abs(migraine_wm_summary$Cohen_d) > 0.5

ggplot(migraine_wm_summary, aes(x = Cohen_d, y = -log10(p_value))) +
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
  theme(legend.position = "top") + 
  xlim(-2,2)+ 
  ylim(0,3)

migraine_wm_summary <- migraine_wm_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

#########################################################################
#SPLS
#########################################################################

library(mixOmics)

migraine_dk

migraine_outcome <- factor(migraine_dk$code, 
                           levels = c("healthy control","migraine"))

migraine_filtered <- migraine_dk[, grepl("ThickAvg|MeanCurv|SurfArea|GrayVol",
                                         colnames(migraine_dk))]

migraine_scaled <- scale(migraine_filtered)

migraine_splsda <- splsda(migraine_scaled, migraine_outcome, ncomp = 2, keepX = c(5,5))

plotIndiv(migraine_splsda, comp = c(1,2), group = migraine_outcome, 
          legend = T, title = 'HC vs Migraine')

plotLoadings(migraine_splsda, method = 'mean', contrib = 'max')

plotVar(migraine_splsda)

print(selectVar(migraine_splsda, comp = 1)$value)
print(selectVar(migraine_splsda, comp = 2)$value)

which(abs(migraine_splsda) > 4, arr.ind = T)

data_part <- migraine_dk[, -(1:2)]
data_part[abs(migraine_scaled) > 5] <- NA

migraine_dk[,-(1:2)] <- data_part

#########################################################################
#Rerun with Hedge's g
#########################################################################

migraine_dk

migraine_results_2 <- lapply(colnames(migraine_dk)[3:ncol(migraine_dk)], 
                         function(region) {
                           
 t_test <- t.test(migraine_dk[[region]] ~ migraine_dk$code)
 
 temp_df <- data.frame(
   value = migraine_dk[[region]],
   group = migraine_dk$code
 )
 
 g_result <- hedg_g(value ~ group, data = temp_df)
 g_value <- g_result$hedg_g[g_result$group_ref == "healthy control" & g_result$group_foc == "migraine"]
 
 n1 <- sum(migraine_dk$code == "healthy control")
 n2 <- sum(migraine_dk$code == "migraine")
 
 se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
 ci_lower <- g_value - 1.96 * se_g
 ci_upper <- g_value + 1.96 * se_g
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(migraine_dk[[region]][migraine_dk$code == "healthy control"], na.rm = TRUE),
   SD_Group1 = sd(migraine_dk[[region]][migraine_dk$code == "healthy control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(migraine_dk[[region]][migraine_dk$code == "migraine"], na.rm = TRUE),
   SD_Group2 = sd(migraine_dk[[region]][migraine_dk$code == "migraine"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Hedges_g = g_value,
   SE_Hedges_g = se_g,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

migraine_summary_2 <- do.call(rbind, migraine_results_2)

migraine_summary_2$significant <- migraine_summary_2$p_value < 0.05 & abs(migraine_summary_2$Hedges_g) > 0.5

migraine_summary_2_long <- migraine_summary_2 %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(migraine_summary_2_long, aes(x = Hedges_g, y = -log10(p_value))) +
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


migraine_long_2 <- migraine_summary_2_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))


regions <- migraine_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

migraine_long_2 <- migraine_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

migraine_long_2 <- migraine_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

M_Cortical_Table <- subset(migraine_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(M_Cortical_Table, "Migraine_cortical.xlsx")

migraine_figure_2 <- subset(migraine_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                        select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

migraine_figure_2$Measurement[migraine_figure_2$Measurement == 'SurfArea'] <- 'Surface Area'
migraine_figure_2$Measurement[migraine_figure_2$Measurement == 'GrayVol'] <- 'Volume'
migraine_figure_2$Measurement[migraine_figure_2$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
migraine_figure_2$Measurement[migraine_figure_2$Measurement == 'MeanCurv'] <- 'Mean Curvature'
migraine_figure_2$Measurement[migraine_figure_2$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(migraine_figure_2)[which(names(migraine_figure_2) == "Hedges_g")] <- "Hegde's G"

ggplot(migraine_figure_2, aes(fill = `Hegde's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in Migraine vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 


migraine_figure_2 <- migraine_figure_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

mfigure_filt <- migraine_figure_2 %>%
  filter(FDR < 0.05)

ggplot(mfigure_filt, aes(fill = `Hegde's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1, 1)) + 
  theme_void() + 
  labs(title = "Gaussian curvature effect size by only significant regions") + 
  theme(legend.position = 'bottom', legend.key.width = unit(1,'cm'))

#########################################################################
#Sex analysis 
#########################################################################

migraine

migraine$sex[migraine$sex == 1] <- 'male'
migraine$sex[migraine$sex == 2] <- 'female'

migraine_m <- subset(migraine, sex == 'male')
migraine_f <- subset(migraine, sex == 'female')

migraine_f_results <- lapply(colnames(migraine_f)[4:ncol(migraine_f)], function(region) {
  
  t_test <- t.test(migraine_f[[region]] ~ migraine_f$code)
  
  temp_df <- data.frame(
    value = migraine_f[[region]],
    group = migraine_f$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "healthy control" & g_result$group_foc == "migraine"]
  
  n1 <- sum(migraine_f$code == "healthy control")
  n2 <- sum(migraine_f$code == "migraine")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(migraine_f[[region]][migraine_f$code == "healthy control"], na.rm = TRUE),
    SD_Group1 = sd(migraine_f[[region]][migraine_f$code == "healthy control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(migraine_f[[region]][migraine_f$code == "migraine"], na.rm = TRUE),
    SD_Group2 = sd(migraine_f[[region]][migraine_f$code == "migraine"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

migraine_f_summary <- do.call(rbind, migraine_f_results)

migraine_f_summary$significant <- migraine_f_summary$p_value < 0.05 & abs(migraine_f_summary$Hedges_g) > 0.5

migraine_f_summary_long <- migraine_f_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(migraine_f_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

migraine_f_longer <- migraine_f_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- migraine_f_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

migraine_f_longer <- migraine_f_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

migraine_f_longer <- migraine_f_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

migraine_f_Cortical_table <- subset(migraine_f_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                                    'GausCurv'))

write_xlsx(migraine_f_Cortical_table, "migraine_f_Cortical.xlsx")

migraine_f_figure <- subset(migraine_f_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                        select = c('hemi','region','Hedges_g','Measurement','p_value'))

migraine_f_figure$Measurement[migraine_f_figure$Measurement == 'SurfArea'] <- 'Surface Area'
migraine_f_figure$Measurement[migraine_f_figure$Measurement == 'GrayVol'] <- 'Volume'
migraine_f_figure$Measurement[migraine_f_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
migraine_f_figure$Measurement[migraine_f_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
migraine_f_figure$Measurement[migraine_f_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(migraine_f_figure)[which(names(migraine_f_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(migraine_f_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in Migraine vs Controls in Females") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

migraine_f_figure <- migraine_f_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()


###################################################################

migraine_m_results <- lapply(colnames(migraine_m)[4:ncol(migraine_m)], function(region) {
  
  t_test <- t.test(migraine_m[[region]] ~ migraine_m$code)
  
  temp_df <- data.frame(
    value = migraine_m[[region]],
    group = migraine_m$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "healthy control" & g_result$group_foc == "migraine"]
  
  n1 <- sum(migraine_m$code == "healthy control")
  n2 <- sum(migraine_m$code == "migraine")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(migraine_m[[region]][migraine_m$code == "healthy control"], na.rm = TRUE),
    SD_Group1 = sd(migraine_m[[region]][migraine_m$code == "healthy control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(migraine_m[[region]][migraine_m$code == "migraine"], na.rm = TRUE),
    SD_Group2 = sd(migraine_m[[region]][migraine_m$code == "migraine"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

migraine_m_summary <- do.call(rbind, migraine_m_results)

migraine_m_summary$significant <- migraine_m_summary$p_value < 0.05 & abs(migraine_m_summary$Hedges_g) > 0.5

migraine_m_summary_long <- migraine_m_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(migraine_m_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-3,3)

migraine_m_longer <- migraine_m_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- migraine_m_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

migraine_m_longer <- migraine_m_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

migraine_m_longer <- migraine_m_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

migraine_m_Cortical_table <- subset(migraine_m_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                          'GausCurv'))

write_xlsx(migraine_m_Cortical_table, "migraine_m_Cortical.xlsx")



migraine_m_figure <- subset(migraine_m_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                            select = c('hemi','region','Hedges_g','Measurement','p_value'))

migraine_m_figure$Measurement[migraine_m_figure$Measurement == 'SurfArea'] <- 'Surface Area'
migraine_m_figure$Measurement[migraine_m_figure$Measurement == 'GrayVol'] <- 'Volume'
migraine_m_figure$Measurement[migraine_m_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
migraine_m_figure$Measurement[migraine_m_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
migraine_m_figure$Measurement[migraine_m_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(migraine_m_figure)[which(names(migraine_m_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(migraine_m_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-2.3, 2.3)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in Migraine vs Controls in Males") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

migraine_m_figure <- migraine_m_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

###############################################################################

mvol <- migraine_dk %>%
  select(ends_with("GrayVol"))

mvol <- cbind(migraine_icv, mvol)

mvol_results <- lapply(colnames(mvol)[4:ncol(mvol)], function(region) {
  
  # Raw ROI volume
  value_raw <- mvol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- mvol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(mvol$code)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ mvol$code)
  
  temp_df <- data.frame(
    value = value_adj,
    group = mvol$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "healthy control" & g_result$group_foc == "migraine"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(mvol$code == "healthy control" & !is.na(value_adj))
  n2 <- sum(mvol$code == "migraine" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[mvol$code == "healthy control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[mvol$code == "healthy control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[mvol$code == "migraine"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[mvol$code == "migraine"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

mvol_summary <- do.call(rbind, mvol_results)






