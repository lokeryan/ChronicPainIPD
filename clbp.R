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

########################################################################
#Preprocessing 
########################################################################

clbp_ms <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP_Data/dk_all_stats.csv",
               sep = ',')

clbp_dk <- clbp_ms[,1:613]
clbp_sub <- clbp_ms[,614:ncol(clbp_ms)]

clbp_ct <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP_Data/cortical_thickness.csv",
                    sep = ',')

clbp_icv <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP_Data/icv_data.csv",
                    sep = ',',
                    row.names = NULL)

clbp_wm <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP_Data/wm_volumes.csv",
                    sep = ',')

clbp_demo <- read_excel(path = "R:/43_Ryan_Loke/from the lab computer/CLBP_Data/DemographicClinical.xlsx")
clbp_demo <- as.data.frame(clbp_demo)

healthy_demo <- read_excel(path = "R:/43_Ryan_Loke/from the lab computer/CLBP_Data/DemographicClinical.xlsx", 
                           sheet = 2)
healthy_demo <- as.data.frame(healthy_demo)

healthy_demo <- add_column(healthy_demo, VAS = 0, .before = 'BDI')
healthy_demo <- add_column(healthy_demo, 'Duration (years)' = 0, .before = 'BDI')

setdiff(colnames(clbp_demo), colnames(healthy_demo))

colnames(healthy_demo)[which(names(healthy_demo) == "BMI (kg/m2)")] <- "BMI (Kg/m2)"

demo <- rbind(clbp_demo, healthy_demo)

#number of subjects varies between mastersheet data and the demographics sheet

setdiff(sub("sub-","",clbp_dk$subject), demo$ID)
#subject 1534 is in the subacute backpain study - delete from dataset

# Remove the row where subject is "sub-1534"
clbp_dk <- clbp_dk[clbp_dk$subject != "sub-1534", ]

demo$code <- ifelse(demo$VAS > 0, "clbp", "control")

demo %>%
  group_by(code) %>%
  summarise(
    Mean_age = mean(Age),
    SD_Age = sd(Age),
    N = n()
  )

demo %>%
  group_by(code, demo$`Sex (F=1)`) %>%
  summarise(
    Mean_age = mean(Age),
    SD_Age = sd(Age),
    N = n()
  )

#Merge demographics to cortical data for analysis 

clbp_dk$subject_num <- sub("sub-", "", clbp_dk$subject)

clbp_test <- clbp_dk %>%
  select(ends_with(c("SurfArea","GrayVol","ThickAvg","GausCurv","MeanCurv")))

clbp_outlier <- scale(clbp_test)
which(abs(clbp_outlier) > 5, arr.ind = T)

demo_subset <- demo[, 1:9]

merged_df <- merge(clbp_dk, demo_subset, by.x = "subject_num", by.y = "ID", all.x = TRUE)

first_col <- "subject"
new_cols <- names(demo_subset)[-1]  # exclude 'ID'
remaining_cols <- setdiff(names(merged_df), c(first_col, "subject_num", new_cols))

# Reorder
clbp_dk_updated <- merged_df[, c(first_col, new_cols, remaining_cols)]

########################################################################
#Analyze data, Cortical data
########################################################################

clbp_results <- lapply(colnames(clbp_dk_updated)[10:ncol(clbp_dk_updated)], 
                     function(region) {
                       
 t_test <- t.test(clbp_dk_updated[[region]] ~ clbp_dk_updated$code)
 
 d_result <- cohen.d(clbp_dk_updated[[region]] ~ clbp_dk_updated$code)
 d_value <- d_result$estimate
 
 n1 <- sum(clbp_dk_updated$code == "control")
 n2 <- sum(clbp_dk_updated$code == "clbp")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp_dk_updated[[region]][clbp_dk_updated$code == "control"], na.rm = TRUE),
   SD_Group1 = sd(clbp_dk_updated[[region]][clbp_dk_updated$code == "control"], na.rm = TRUE),
   Mean_Group2 = mean(clbp_dk_updated[[region]][clbp_dk_updated$code == "clbp"], na.rm = TRUE),
   SD_Group2 = sd(clbp_dk_updated[[region]][clbp_dk_updated$code == "clbp"], na.rm = TRUE),
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp_summary <- do.call(rbind, clbp_results)

clbp_summary$significant <- clbp_summary$p_value < 0.05 & abs(clbp_summary$Cohen_d) > 0.5

clbp_summary_long <- clbp_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp_summary_long, aes(x = Cohen_d, y = -log10(p_value))) +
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
  ylim(0,3)

ggplot(clbp_dk_updated, aes(y = lh_caudalanteriorcingulate_MeanCurv, x = VAS, color = code)) + 
  geom_point() + 
  geom_smooth(method = 'lm') + 
  theme_minimal() 

clbp_long <- clbp_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp_long$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp_long <- clbp_long %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp_migure <- subset(clbp_long, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg'),
                   select = c('hemi','region','Cohen_d','Measurement','p_value'))

clbp_migure$Measurement[clbp_migure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp_migure$Measurement[clbp_migure$Measurement == 'GrayVol'] <- 'Volume'
clbp_migure$Measurement[clbp_migure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp_migure$Measurement[clbp_migure$Measurement == 'MeanCurv'] <- 'Mean Curvature'

clbp_migure <- clbp_migure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup() 

ggplot(clbp_migure, aes(fill = -Cohen_d)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1, 1)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature")), ncol = 1) + 
  theme(legend.position = c(1,.63)) 

########################################################################
#Analyze data, subcortical data
########################################################################

clbp_sub

#get rid of subject 1534 (row 7?)

clbp_sub <- clbp_sub[-7, ]

first9 <- clbp_dk_updated[, 1:9]

clbp_sub <- cbind(first9, clbp_sub)

clbp_sub_results <- lapply(colnames(clbp_sub)[10:ncol(clbp_sub)], 
                       function(region) {
                         
 t_test <- t.test(clbp_sub[[region]] ~ clbp_sub$code)
 
 d_result <- cohen.d(clbp_sub[[region]] ~ clbp_sub$code)
 d_value <- d_result$estimate
 
 n1 <- sum(clbp_sub$code == "control")
 n2 <- sum(clbp_sub$code == "clbp")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp_sub[[region]][clbp_sub$code == "control"], na.rm = TRUE),
   SD_Group1 = sd(clbp_sub[[region]][clbp_sub$code == "control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(clbp_sub[[region]][clbp_sub$code == "clbp"], na.rm = TRUE),
   SD_Group2 = sd(clbp_sub[[region]][clbp_sub$code == "clbp"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp_sub_summary <- do.call(rbind, clbp_sub_results)

clbp_sub_summary$significant <- clbp_sub_summary$p_value < 0.05 & abs(clbp_sub_summary$Cohen_d) > .5

ggplot(clbp_sub_summary, aes(x = Cohen_d, y = -log10(p_value))) +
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

clbp_sub_summary <- clbp_sub_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) 

########################################################################
#Analyze data, WM Data
########################################################################

clbp_wm

clbp_wm <- clbp_wm[clbp_wm$subjectID != "sub-1534", ]

clbp_wm <- add_column(clbp_wm, clbp_dk_updated[,2:9], .after = 'subjectID')

clbp_wm_results <- lapply(colnames(clbp_wm)[10:ncol(clbp_wm)], 
                           function(region) {
                             
 t_test <- t.test(clbp_wm[[region]] ~ clbp_wm$code)
 
 d_result <- cohen.d(clbp_wm[[region]] ~ clbp_wm$code)
 d_value <- d_result$estimate
 
 n1 <- sum(clbp_wm$code == "control")
 n2 <- sum(clbp_wm$code == "clbp")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp_wm[[region]][clbp_wm$code == "control"], na.rm = TRUE),
   Mean_Group2 = mean(clbp_wm[[region]][clbp_wm$code == "clbp"], na.rm = TRUE),
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp_wm_summary <- do.call(rbind, clbp_wm_results)

clbp_wm_summary$significant <- clbp_wm_summary$p_value < 0.05 & abs(clbp_wm_summary$Cohen_d) > .5

ggplot(clbp_wm_summary, aes(x = Cohen_d, y = -log10(p_value))) +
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
  xlim(-2,2) + 
  ylim(0,3)

clbp_wm_summary <- clbp_wm_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) 

########################################################################
#Cortical thickness
########################################################################

clbp_ct

clbp_ct <- clbp_ct[clbp_ct$subjectid != "sub-1534", ]

clbp_ct <- add_column(clbp_ct, clbp_dk_updated[,2:9], .after = 'subjectid')

ggplot(clbp_ct, aes(x = code, y = lh_thickness, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_boxplot(width = .2, alpha = .3) + 
  geom_violin(alpha = .2 ) +
  theme_minimal() + 
  stat_compare_means(method = 't.test')

ggplot(clbp_ct, aes(x = code, y = rh_thickness, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_boxplot(width = .2, alpha = .3) + 
  geom_violin(alpha = .2 ) +
  theme_minimal() + 
  stat_compare_means(method = 't.test')

ggplot(clbp_ct, aes(x = BDI, y = VAS, color = code)) +
  geom_point() + 
  geom_smooth(method = 'lm') +
  theme_minimal() + 
  facet_wrap(~code, scales = 'free')

########################################################################
#Intracranial volume 
########################################################################

clbp_icv

clbp_icv$ICV <- NULL
colnames(clbp_icv)[1] <- "SubjectID"
colnames(clbp_icv)[2] <- "ICV"

clbp_icv <- clbp_icv[clbp_icv$SubjectID != "sub-1534", ]

clbp_icv <- add_column(clbp_icv, clbp_dk_updated[,2:9], .after = 'SubjectID')

ggplot(clbp_icv, aes(x = code, y = ICV, fill = code)) + 
  geom_jitter(width = .1) + 
  geom_boxplot(width = .2, alpha = .3) + 
  geom_violin(alpha = .2 ) +
  theme_minimal() + 
  stat_compare_means(method = 't.test')

########################################################################
#SPLS??
########################################################################

library(mixOmics)

clbp_dk_updated

CLBP_outcome <- factor(clbp_dk_updated$code, levels = c("control","clbp"))

clbp_miltered <- clbp_dk_updated[, grepl("ThickAvg|MeanCurv|SurfArea|GrayVol",
                                         colnames(clbp_dk_updated))]

CLBP_scaled <- scale(clbp_miltered)

CLBP_splsda <- splsda(CLBP_scaled, CLBP_outcome, ncomp = 2, keepX = c(5,5))

plotIndiv(CLBP_splsda, comp = c(1,2), group = CLBP_outcome, 
          legend = T, title = 'HC vs CLBP')

plotLoadings(CLBP_splsda, method = 'mean', contrib = 'max')

plotVar(CLBP_splsda)

print(selectVar(CLBP_splsda, comp = 1)$value)
print(selectVar(CLBP_splsda, comp = 2)$value)

which(abs(CLBP_scaled) > 4, arr.ind = T)

data_part <- clbp_dk_updated[, -(1:2)]
data_part[abs(CLBP_scaled) > 5] <- NA

clbp_dk_updated[,-(1:2)] <- data_part

########################################################################
#Rerun with hedges
########################################################################

clbp_results_2 <- lapply(colnames(clbp_dk_updated)[10:ncol(clbp_dk_updated)], 
                       function(region) {
                         
 t_test <- t.test(clbp_dk_updated[[region]] ~ clbp_dk_updated$code)
 
 temp_df <- data.frame(
   value = clbp_dk_updated[[region]],
   group = clbp_dk_updated$code
 )
 
 g_result <- hedg_g(value ~ group, data = temp_df)
 g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "clbp"]
 
 n1 <- sum(clbp_dk_updated$code == "control")
 n2 <- sum(clbp_dk_updated$code == "clbp")
 
 se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
 ci_lower <- g_value - 1.96 * se_g
 ci_upper <- g_value + 1.96 * se_g
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp_dk_updated[[region]][clbp_dk_updated$code == "control"], na.rm = TRUE),
   SD_Group1 = sd(clbp_dk_updated[[region]][clbp_dk_updated$code == "control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(clbp_dk_updated[[region]][clbp_dk_updated$code == "clbp"], na.rm = TRUE),
   SD_Group2 = sd(clbp_dk_updated[[region]][clbp_dk_updated$code == "clbp"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Hedges_g = g_value,
   SE_Hedges_g = se_g,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp_summary_2 <- do.call(rbind, clbp_results_2)

clbp_summary_2$significant <- clbp_summary_2$p_value < 0.05 & abs(clbp_summary_2$Hedges_g) > 0.5

clbp_summary_2_long <- clbp_summary_2 %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp_summary_2_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp_long_2 <- clbp_summary_2_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))


regions <- clbp_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp_long_2 <- clbp_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp_long_2 <- clbp_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

CLBP1_Cortical_table <- subset(clbp_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(CLBP1_Cortical_table, "clbp1_Cortical.xlsx")

clbp_migure_2 <- subset(clbp_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                     select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

clbp_migure_2$Measurement[clbp_migure_2$Measurement == 'SurfArea'] <- 'Surface Area'
clbp_migure_2$Measurement[clbp_migure_2$Measurement == 'GrayVol'] <- 'Volume'
clbp_migure_2$Measurement[clbp_migure_2$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp_migure_2$Measurement[clbp_migure_2$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp_migure_2$Measurement[clbp_migure_2$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp_migure_2)[which(names(clbp_migure_2) == "Hedges_g")] <- "Hegde's G"

ggplot(clbp_migure_2, aes(fill = `Hegde's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp_migure_2 <- clbp_migure_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

which(clbp_migure_2$FDR < 0.05)

clbp_figure_2 <- clbp_migure_2

#########################################################################
#sex analysis 
#########################################################################

clbp <- clbp_dk_updated

colnames(clbp)[3] <- 'sex'

clbp$sex[clbp$sex == 1] <- 'female'
clbp$sex[clbp$sex == 0] <- 'male'

clbp_m <- subset(clbp, sex == 'male')
clbp_f <- subset(clbp, sex == 'female')

clbp_f_results <- lapply(colnames(clbp_f)[10:ncol(clbp_f)], function(region) {
  
  t_test <- t.test(clbp_f[[region]] ~ clbp_f$code)
  
  temp_df <- data.frame(
    value = clbp_f[[region]],
    group = clbp_f$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "clbp"]
  
  n1 <- sum(clbp_f$code == "control")
  n2 <- sum(clbp_f$code == "clbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp_f[[region]][clbp_f$code == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp_f[[region]][clbp_f$code == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp_f[[region]][clbp_f$code == "clbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp_f[[region]][clbp_f$code == "clbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp_f_summary <- do.call(rbind, clbp_f_results)

clbp_f_summary$significant <- clbp_f_summary$p_value < 0.05 & abs(clbp_f_summary$Hedges_g) > 0.5

clbp_f_summary_long <- clbp_f_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp_f_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp_f_longer <- clbp_f_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- clbp_f_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

clbp_f_longer <- clbp_f_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

clbp_f_longer <- clbp_f_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_F_Cortical_Table <- subset(clbp_f_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                              'GausCurv'))

write_xlsx(clbp_F_Cortical_Table, "CLBP1_F_Cortical.xlsx")


clbp_f_figure <- subset(clbp_f_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                   select = c('hemi','region','Hedges_g','Measurement','p_value'))

clbp_f_figure$Measurement[clbp_f_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp_f_figure$Measurement[clbp_f_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp_f_figure$Measurement[clbp_f_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp_f_figure$Measurement[clbp_f_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp_f_figure$Measurement[clbp_f_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp_f_figure)[which(names(clbp_f_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp_f_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls in Females") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp_f_figure <- clbp_f_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

#######################################################################

clbp_m_results <- lapply(colnames(clbp_m)[10:ncol(clbp_m)], function(region) {
  
  t_test <- t.test(clbp_m[[region]] ~ clbp_m$code)
  
  temp_df <- data.frame(
    value = clbp_m[[region]],
    group = clbp_m$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "clbp"]
  
  n1 <- sum(clbp_m$code == "control")
  n2 <- sum(clbp_m$code == "clbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp_m[[region]][clbp_m$code == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp_m[[region]][clbp_m$code == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp_m[[region]][clbp_m$code == "clbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp_m[[region]][clbp_m$code == "clbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp_m_summary <- do.call(rbind, clbp_m_results)

clbp_m_summary$significant <- clbp_m_summary$p_value < 0.05 & abs(clbp_m_summary$Hedges_g) > 0.5

clbp_m_summary_long <- clbp_m_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp_m_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp_m_longer <- clbp_m_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- clbp_m_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

clbp_m_longer <- clbp_m_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

clbp_m_longer <- clbp_m_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_M_Cortical_Table <- subset(clbp_m_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(clbp_M_Cortical_Table, "CLBP1_M_Cortical.xlsx")


clbp_m_figure <- subset(clbp_m_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                        select = c('hemi','region','Hedges_g','Measurement','p_value'))

clbp_m_figure$Measurement[clbp_m_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp_m_figure$Measurement[clbp_m_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp_m_figure$Measurement[clbp_m_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp_m_figure$Measurement[clbp_m_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp_m_figure$Measurement[clbp_m_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp_m_figure)[which(names(clbp_m_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp_m_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls in Females") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp_m_figure <- clbp_m_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()


#######################################################################
#CLBP 2
#######################################################################

clbp2_ms <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP2_Data/dk_all_stats.csv",
                    sep = ',')

clbp2_dk <- clbp2_ms[,1:613]
clbp2_sub <- clbp2_ms[,614:ncol(clbp2_ms)]

clbp2_ct <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP2_Data/cortical_thickness.csv",
                    sep = ',')

clbp2_icv <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP2_Data/icv_data.csv",
                     sep = ',',
                     row.names = NULL)

clbp2_wm <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP2_Data/wm_volumes.csv",
                    sep = ',')

clbp2_demo_site1 <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP2_Data/Demographic_Information_for_Site1.tsv",
                     sep = '\t')

clbp2_demo_site2 <- read.csv("R:/43_Ryan_Loke/from the lab computer/CLBP2_Data/Demographic_Information_for_Site2.tsv",
                             sep = '\t')

clbp2_s1_dk <- subset(clbp2_dk, endsWith(subject, 'site_1'))
clbp2_s2_dk <- subset(clbp2_dk, endsWith(subject, 'site_2'))

s1test <- clbp2_s1_dk %>%
  select(ends_with(c("GrayVol","SurfArea","ThickAvg","GausCurv","MeanCurv")))
s1_outlier <- scale(s1test)
which(abs(s1_outlier) > 5, arr.ind = T)

s2test <- clbp2_s2_dk %>%
  select(ends_with(c("GrayVol","SurfArea","ThickAvg","GausCurv","MeanCurv")))
s2_outlier <- scale(s2test)
which(abs(s2_outlier) > 5, arr.ind = T)



clbp2_sub <- cbind(clbp2_ms$subject, clbp2_sub)
colnames(clbp2_sub)[1] <- 'subject'

clbp2_s1_sub <- subset(clbp2_sub, endsWith(subject, 'site_1'))
clbp2_s2_sub <- subset(clbp2_sub, endsWith(subject, 'site_2'))

clbp2_s1_ct <- subset(clbp2_ct, endsWith(subjectid, 'site_1'))
clbp2_s2_ct <- subset(clbp2_ct, endsWith(subjectid, 'site_2'))

clbp2_icv

clbp2_icv$ICV <- NULL
colnames(clbp2_icv)[1] <- "SubjectID"
colnames(clbp2_icv)[2] <- "ICV"

clbp2_s1_icv <- subset(clbp2_icv, endsWith(SubjectID, 'site_1'))
clbp2_s2_icv <- subset(clbp2_icv, endsWith(SubjectID, 'site_2'))

clbp2_wm

clbp2_s1_wm <- subset(clbp2_wm, endsWith(subjectID, 'site_1')) 
clbp2_s2_wm <- subset(clbp2_wm, endsWith(subjectID, 'site_2'))


#######################################################################
#DK Analysis 
#######################################################################

clbp2_s1_dk <- clbp2_s1_dk %>%
  separate(subject, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s1_dk <- clbp2_s1_dk[, c(614, setdiff(seq_along(clbp2_s1_dk), 614))]

check <- scale(clbp2_s1_dk[,3:ncol(clbp2_s1_dk)])

clbp2_s1_results <- lapply(colnames(clbp2_s1_dk)[3:ncol(clbp2_s1_dk)], 
                      function(region) {
                        
  t_test <- t.test(clbp2_s1_dk[[region]] ~ clbp2_s1_dk$cohort)
  
  temp_df <- data.frame(
    value = clbp2_s1_dk[[region]],
    group = clbp2_s1_dk$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  n1 <- sum(clbp2_s1_dk$cohort == "control")
  n2 <- sum(clbp2_s1_dk$cohort == "cbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp2_s1_dk[[region]][clbp2_s1_dk$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp2_s1_dk[[region]][clbp2_s1_dk$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp2_s1_dk[[region]][clbp2_s1_dk$cohort == "cbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp2_s1_dk[[region]][clbp2_s1_dk$cohort == "cbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp2_s1_summary <- do.call(rbind, clbp2_s1_results)

clbp2_s1_summary$significant <- clbp2_s1_summary$p_value < 0.05 & abs(clbp2_s1_summary$Hedges_g) > 0.5

clbp2_s1_summary_long <- clbp2_s1_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp2_s1_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp2_s1_summary_long_2 <- clbp2_s1_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp2_s1_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp2_s1_summary_long_2 <- clbp2_s1_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp2_s1_summary_long_2 <- clbp2_s1_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp2_s1_Cortical_Table <- subset(clbp2_s1_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(clbp2_s1_Cortical_Table, "clbp2_s1_Cortical.xlsx")


clbp2_s1_figure <- subset(clbp2_s1_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                     select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

clbp2_s1_figure$Measurement[clbp2_s1_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp2_s1_figure$Measurement[clbp2_s1_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp2_s1_figure$Measurement[clbp2_s1_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp2_s1_figure$Measurement[clbp2_s1_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp2_s1_figure$Measurement[clbp2_s1_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp2_s1_figure)[which(names(clbp2_s1_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp2_s1_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp2_s1_figure <- clbp2_s1_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_s1_sig <- subset(clbp2_s1_figure, FDR < 0.05)

clbp_s1_gv <- subset(clbp_s1_sig, Measurement == 'Volume')
clbp_s1_sa <- subset(clbp_s1_sig, Measurement == 'Surface Area')
clbp_s1_ct <- subset(clbp_s1_sig, Measurement == 'Cortical Thickness')

ggplot(clbp_s1_gv, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Gray matter volume effect sizes by only significantly different regions") + 
  theme(legend.position = 'bottom') 

clbp2s1_region_counts <- table(clbp_s1_gv$region, clbp_s1_gv$hemi)
clbp2s1_bilateral_regions <- rownames(clbp2s1_region_counts)[rowSums(clbp2s1_region_counts > 0) == 2]
clbp2s1_bilateral_regions

ggplot(clbp_s1_sa, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Surface area effect sizes by only significantly different regions") + 
  theme(legend.position = 'bottom') 

clbp2s1_region_counts <- table(clbp_s1_sa$region, clbp_s1_sa$hemi)
clbp2s1_bilateral_regions <- rownames(clbp2s1_region_counts)[rowSums(clbp2s1_region_counts > 0) == 2]
clbp2s1_bilateral_regions

ggplot(clbp_s1_ct, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Cortical thickness effect sizes by only significantly different regions") + 
  theme(legend.position = 'bottom') 


#######################################################################
#Site 2 DK Analysis
#######################################################################

clbp2_s2_dk <- clbp2_s2_dk %>%
  separate(subject, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s2_dk <- clbp2_s2_dk[, c(614, setdiff(seq_along(clbp2_s2_dk), 614))]

check <- scale(clbp2_s2_dk[,3:ncol(clbp2_s2_dk)])

clbp2_s2_results <- lapply(colnames(clbp2_s2_dk)[3:ncol(clbp2_s2_dk)], 
                           function(region) {
                             
 t_test <- t.test(clbp2_s2_dk[[region]] ~ clbp2_s2_dk$cohort)
 
 temp_df <- data.frame(
   value = clbp2_s2_dk[[region]],
   group = clbp2_s2_dk$cohort
 )
 
 g_result <- hedg_g(value ~ group, data = temp_df)
 g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
 
 n1 <- sum(clbp2_s2_dk$cohort == "control")
 n2 <- sum(clbp2_s2_dk$cohort == "cbp")
 
 se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
 ci_lower <- g_value - 1.96 * se_g
 ci_upper <- g_value + 1.96 * se_g
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp2_s2_dk[[region]][clbp2_s2_dk$cohort == "control"], na.rm = TRUE),
   SD_Group1 = sd(clbp2_s2_dk[[region]][clbp2_s2_dk$cohort == "control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(clbp2_s2_dk[[region]][clbp2_s2_dk$cohort == "cbp"], na.rm = TRUE),
   SD_Group2 = sd(clbp2_s2_dk[[region]][clbp2_s2_dk$cohort == "cbp"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Hedges_g = g_value,
   SE_Hedges_g = se_g,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp2_s2_summary <- do.call(rbind, clbp2_s2_results)

clbp2_s2_summary$significant <- clbp2_s2_summary$p_value < 0.05 & abs(clbp2_s2_summary$Hedges_g) > 0.5

clbp2_s2_summary_long <- clbp2_s2_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp2_s2_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp2_s2_summary_long_2 <- clbp2_s2_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp2_s2_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp2_s2_summary_long_2 <- clbp2_s2_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp2_s2_summary_long_2 <- clbp2_s2_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

CLBP2S2_Cortical_Table <- subset(clbp2_s2_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(CLBP2S2_Cortical_Table, "CLBP_s2_table.xlsx")


clbp2_s2_figure <- subset(clbp2_s2_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                          select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

clbp2_s2_figure$Measurement[clbp2_s2_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp2_s2_figure$Measurement[clbp2_s2_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp2_s2_figure$Measurement[clbp2_s2_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp2_s2_figure$Measurement[clbp2_s2_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp2_s2_figure$Measurement[clbp2_s2_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp2_s2_figure)[which(names(clbp2_s2_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp2_s2_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.5, 1.5)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp2_s2_figure <- clbp2_s2_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_s2_ct_sig <- subset(clbp2_s2_figure, FDR < 0.05)
clbp_s2_ct_sig <- subset(clbp_s2_ct_sig, Measurement == 'Cortical Thickness')

ggplot(clbp_s2_ct_sig, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Cortical thickness effect sizes by only significantly different regions") + 
  theme(legend.position = 'bottom') 

#######################################################################
#Subcort
#######################################################################

clbp2_s1_sub
clbp2_s2_sub

clbp2_s1_sub <- clbp2_s1_sub %>%
  separate(subject, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s1_sub <- clbp2_s1_sub[, c(47, setdiff(seq_along(clbp2_s1_sub), 47))]

clbp2_s2_sub <- clbp2_s2_sub %>%
  separate(subject, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s2_sub <- clbp2_s2_sub[, c(47, setdiff(seq_along(clbp2_s2_sub), 47))]

clbp2_s1_sub_results <- lapply(colnames(clbp2_s1_sub)[3:ncol(clbp2_s1_sub)], 
                           function(region) {
                             
 t_test <- t.test(clbp2_s1_sub[[region]] ~ clbp2_s1_sub$cohort)
 
 d_result <- cohen.d(clbp2_s1_sub[[region]] ~ clbp2_s1_sub$cohort)
 d_value <- d_result$estimate
 
 n1 <- sum(clbp2_s1_sub$cohort == "control")
 n2 <- sum(clbp2_s1_sub$cohort == "cbp")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp2_s1_sub[[region]][clbp2_s1_sub$cohort == "control"], na.rm = TRUE),
   SD_Group1 = sd(clbp2_s1_sub[[region]][clbp2_s1_sub$cohort == "control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(clbp2_s1_sub[[region]][clbp2_s1_sub$cohort == "cbp"], na.rm = TRUE),
   SD_Group2 = sd(clbp2_s1_sub[[region]][clbp2_s1_sub$cohort == "cbp"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp2_s1_sub_summary <- do.call(rbind, clbp2_s1_sub_results)

clbp2_s1_sub_summary$significant <- clbp2_s1_sub_summary$p_value < 0.05 & abs(clbp2_s1_sub_summary$Cohen_d) > .5

ggplot(clbp2_s1_sub_summary, aes(x = -Cohen_d, y = -log10(p_value))) +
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
  xlim(-2,2)

clbp2_s1_sub_summary <- clbp2_s1_sub_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

clbp2_s2_sub_results <- lapply(colnames(clbp2_s2_sub)[3:ncol(clbp2_s2_sub)], 
                               function(region) {
                                 
 t_test <- t.test(clbp2_s2_sub[[region]] ~ clbp2_s2_sub$cohort)
 
 d_result <- cohen.d(clbp2_s2_sub[[region]] ~ clbp2_s2_sub$cohort)
 d_value <- d_result$estimate
 
 n1 <- sum(clbp2_s2_sub$cohort == "control")
 n2 <- sum(clbp2_s2_sub$cohort == "cbp")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(clbp2_s2_sub[[region]][clbp2_s2_sub$cohort == "control"], na.rm = TRUE),
   SD_Group1 = sd(clbp2_s2_sub[[region]][clbp2_s2_sub$cohort == "control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(clbp2_s2_sub[[region]][clbp2_s2_sub$cohort == "cbp"], na.rm = TRUE),
   SD_Group2 = sd(clbp2_s2_sub[[region]][clbp2_s2_sub$cohort == "cbp"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

clbp2_s2_sub_summary <- do.call(rbind, clbp2_s2_sub_results)

clbp2_s2_sub_summary$significant <- clbp2_s2_sub_summary$p_value < 0.05 & abs(clbp2_s2_sub_summary$Cohen_d) > .5

ggplot(clbp2_s2_sub_summary, aes(x = -Cohen_d, y = -log10(p_value))) +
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
  xlim(-2,2)

clbp2_s2_sub_summary <- clbp2_s2_sub_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))


clbp2_s1_ct 
clbp2_s2_ct 

clbp2_s1_ct <- clbp2_s1_ct %>%
  separate(subjectid, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)


clbp2_s2_ct <- clbp2_s2_ct %>%
  separate(subjectid, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s1_ct_long <- clbp2_s1_ct %>%
  pivot_longer(cols = c('lh_thickness','rh_thickness'), names_to = 'hemisphere',
               values_to = 'thickness')

ggplot(clbp2_s1_ct_long, aes(x = cohort, y = thickness)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  facet_wrap(~hemisphere) + 
  stat_compare_means(method = 't.test')
  
clbp2_s2_ct_long <- clbp2_s2_ct %>%
  pivot_longer(cols = c('lh_thickness','rh_thickness'), names_to = 'hemisphere',
               values_to = 'thickness')

ggplot(clbp2_s2_ct_long, aes(x = cohort, y = thickness)) +
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  facet_wrap(~hemisphere) + 
  stat_compare_means(method = 't.test')

  
clbp2_s1_icv 
clbp2_s2_icv

clbp2_s1_icv <- clbp2_s1_icv %>%
  separate(SubjectID, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s2_icv <- clbp2_s2_icv %>%
  separate(SubjectID, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

ggplot(clbp2_s1_icv, aes(x = cohort, y = ICV)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  stat_compare_means(method = 't.test')

ggplot(clbp2_s2_icv, aes(x = cohort, y = ICV)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  stat_compare_means(method = 't.test')

clbp2_s1_wm <- clbp2_s1_wm %>%
  separate(subjectID, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s1_wm <- clbp2_s1_wm[, c(75, setdiff(seq_along(clbp2_s1_wm), 75))]

clbp2_s2_wm <- clbp2_s2_wm %>%
  separate(subjectID, into = c("sub", "id", "cohort", "site","num"), sep = "_") %>%
  mutate(
    subjectid = paste(sub, id, sep = "_"),
    site = paste(site, num, sep = "_")
  ) %>%
  select(-sub, -id, -site, -num)

clbp2_s2_wm <- clbp2_s2_wm[, c(75, setdiff(seq_along(clbp2_s2_wm), 75))]

clbp2_s1_wm_results <- lapply(colnames(clbp2_s1_wm)[3:ncol(clbp2_s1_wm)], 
                      function(region) {
                        
  t_test <- t.test(clbp2_s1_wm[[region]] ~ clbp2_s1_wm$cohort)
  
  temp_df <- data.frame(
    value = clbp2_s1_wm[[region]],
    group = clbp2_s1_wm$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  n1 <- sum(clbp2_s1_wm$cohort == "control")
  n2 <- sum(clbp2_s1_wm$cohort == "cbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp2_s1_wm[[region]][clbp2_s1_wm$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp2_s1_wm[[region]][clbp2_s1_wm$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp2_s1_wm[[region]][clbp2_s1_wm$cohort == "cbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp2_s1_wm[[region]][clbp2_s1_wm$cohort == "cbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp2_s1_wm_summary <- do.call(rbind, clbp2_s1_wm_results)

clbp2_s1_wm_summary$significant <- clbp2_s1_wm_summary$p_value < 0.05 & abs(clbp2_s1_wm_summary$Hedges_g) > .5

ggplot(clbp2_s1_wm_summary, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

clbp2_s1_wm_summary <- clbp2_s1_wm_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))


clbp2_s2_wm_results <- lapply(colnames(clbp2_s2_wm)[3:ncol(clbp2_s2_wm)], 
                              function(region) {
                                
  t_test <- t.test(clbp2_s2_wm[[region]] ~ clbp2_s2_wm$cohort)
  
  temp_df <- data.frame(
    value = clbp2_s2_wm[[region]],
    group = clbp2_s2_wm$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  n1 <- sum(clbp2_s2_wm$cohort == "control")
  n2 <- sum(clbp2_s2_wm$cohort == "cbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp2_s2_wm[[region]][clbp2_s2_wm$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp2_s2_wm[[region]][clbp2_s2_wm$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp2_s2_wm[[region]][clbp2_s2_wm$cohort == "cbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp2_s2_wm[[region]][clbp2_s2_wm$cohort == "cbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp2_s2_wm_summary <- do.call(rbind, clbp2_s2_wm_results)

clbp2_s2_wm_summary$significant <- clbp2_s2_wm_summary$p_value < 0.05 & abs(clbp2_s2_wm_summary$Hedges_g) > .5

ggplot(clbp2_s2_wm_summary, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

clbp2_s2_wm_summary <- clbp2_s2_wm_summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

#######################################################################
#Sex analysis
#######################################################################

clbp_temp <- add_column(clbp2_s1_dk, clbp2_demo_site1$gender, .after = 'cohort')
colnames(clbp_temp)[3] <- 'gender'

clbp2_s1_dk_m <- subset(clbp_temp, gender == 'male')
clbp2_s1_dk_f <- subset(clbp_temp, gender == 'female')

clbp_temp2 <- add_column(clbp2_s2_dk, clbp2_demo_site2$gender, .after = 'cohort')
colnames(clbp_temp2)[3] <- 'gender'

clbp2_s2_dk_m <- subset(clbp_temp2, gender == 'male') 
clbp2_s2_dk_f <- subset(clbp_temp2, gender == 'female')


clbp2_s1_dk_m_results <- lapply(colnames(clbp2_s1_dk_m)[4:ncol(clbp2_s1_dk_m)], 
                           function(region) {
                             
   t_test <- t.test(clbp2_s1_dk_m[[region]] ~ clbp2_s1_dk_m$cohort)
   
   temp_df <- data.frame(
     value = clbp2_s1_dk_m[[region]],
     group = clbp2_s1_dk_m$cohort
   )
   
   g_result <- hedg_g(value ~ group, data = temp_df)
   g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
   
   n1 <- sum(clbp2_s1_dk_m$cohort == "control")
   n2 <- sum(clbp2_s1_dk_m$cohort == "cbp")
   
   se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
   ci_lower <- g_value - 1.96 * se_g
   ci_upper <- g_value + 1.96 * se_g
   
   data.frame(
     Region = region,
     p_value = t_test$p.value,
     Mean_Group1 = mean(clbp2_s1_dk_m[[region]][clbp2_s1_dk_m$cohort == "control"], na.rm = TRUE),
     SD_Group1 = sd(clbp2_s1_dk_m[[region]][clbp2_s1_dk_m$cohort == "control"], na.rm = TRUE),
     N_Group1 = n1,
     Mean_Group2 = mean(clbp2_s1_dk_m[[region]][clbp2_s1_dk_m$cohort == "cbp"], na.rm = TRUE),
     SD_Group2 = sd(clbp2_s1_dk_m[[region]][clbp2_s1_dk_m$cohort == "cbp"], na.rm = TRUE),
     N_Group2 = n2,
     t_statistic = t_test$statistic,
     Hedges_g = g_value,
     SE_Hedges_g = se_g,
     CI_lower = ci_lower,
     CI_upper = ci_upper
   )
})

clbp2_s1_dk_m_summary <- do.call(rbind, clbp2_s1_dk_m_results)

clbp2_s1_dk_m_summary$significant <- clbp2_s1_dk_m_summary$p_value < 0.05 & abs(clbp2_s1_dk_m_summary$Hedges_g) > 0.5

clbp2_s1_dk_m_summary_long <- clbp2_s1_dk_m_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp2_s1_dk_m_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp2_s1_dk_m_summary_long_2 <- clbp2_s1_dk_m_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp2_s1_dk_m_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp2_s1_dk_m_summary_long_2 <- clbp2_s1_dk_m_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp2_s1_dk_m_summary_long_2 <- clbp2_s1_dk_m_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_s1_m_Cortical_Table <- subset(clbp2_s1_dk_m_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                  'GausCurv'))

write_xlsx(clbp_s1_m_Cortical_Table, "CLBP_2_s1_m_Cortical.xlsx")


clbp2_s1_dk_m_figure <- subset(clbp2_s1_dk_m_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                          select = c('hemi','region','Hedges_g','Measurement','p_value'))

clbp2_s1_dk_m_figure$Measurement[clbp2_s1_dk_m_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp2_s1_dk_m_figure$Measurement[clbp2_s1_dk_m_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp2_s1_dk_m_figure$Measurement[clbp2_s1_dk_m_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp2_s1_dk_m_figure$Measurement[clbp2_s1_dk_m_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp2_s1_dk_m_figure$Measurement[clbp2_s1_dk_m_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp2_s1_dk_m_figure)[which(names(clbp2_s1_dk_m_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp2_s1_dk_m_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.5, 1.5)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp2_s1_dk_m_figure <- clbp2_s1_dk_m_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

##################################################################

clbp2_s1_dk_f_results <- lapply(colnames(clbp2_s1_dk_f)[4:ncol(clbp2_s1_dk_f)], 
                                function(region) {
                                  
  t_test <- t.test(clbp2_s1_dk_f[[region]] ~ clbp2_s1_dk_f$cohort)
  
  temp_df <- data.frame(
    value = clbp2_s1_dk_f[[region]],
    group = clbp2_s1_dk_f$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  n1 <- sum(clbp2_s1_dk_f$cohort == "control")
  n2 <- sum(clbp2_s1_dk_f$cohort == "cbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp2_s1_dk_f[[region]][clbp2_s1_dk_f$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp2_s1_dk_f[[region]][clbp2_s1_dk_f$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp2_s1_dk_f[[region]][clbp2_s1_dk_f$cohort == "cbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp2_s1_dk_f[[region]][clbp2_s1_dk_f$cohort == "cbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp2_s1_dk_f_summary <- do.call(rbind, clbp2_s1_dk_f_results)

clbp2_s1_dk_f_summary$significant <- clbp2_s1_dk_f_summary$p_value < 0.05 & abs(clbp2_s1_dk_f_summary$Hedges_g) > 0.5

clbp2_s1_dk_f_summary_long <- clbp2_s1_dk_f_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp2_s1_dk_f_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp2_s1_dk_f_summary_long_2 <- clbp2_s1_dk_f_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp2_s1_dk_f_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp2_s1_dk_f_summary_long_2 <- clbp2_s1_dk_f_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp2_s1_dk_f_summary_long_2 <- clbp2_s1_dk_f_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_s1_f_Cortical_Table <- subset(clbp2_s1_dk_f_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                                    'GausCurv'))

write_xlsx(clbp_s1_f_Cortical_Table, "CLBP_2_s1_f_Cortical.xlsx")


clbp2_s1_dk_f_figure <- subset(clbp2_s1_dk_f_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                               select = c('hemi','region','Hedges_g','Measurement','p_value'))

clbp2_s1_dk_f_figure$Measurement[clbp2_s1_dk_f_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp2_s1_dk_f_figure$Measurement[clbp2_s1_dk_f_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp2_s1_dk_f_figure$Measurement[clbp2_s1_dk_f_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp2_s1_dk_f_figure$Measurement[clbp2_s1_dk_f_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp2_s1_dk_f_figure$Measurement[clbp2_s1_dk_f_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp2_s1_dk_f_figure)[which(names(clbp2_s1_dk_f_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp2_s1_dk_f_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.5, 1.5)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp2_s1_dk_f_figure <- clbp2_s1_dk_f_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

######################################################################

clbp2_s2_dk_m_results <- lapply(colnames(clbp2_s2_dk_m)[4:ncol(clbp2_s2_dk_m)], 
                                function(region) {
                                  
  t_test <- t.test(clbp2_s2_dk_m[[region]] ~ clbp2_s2_dk_m$cohort)
  
  temp_df <- data.frame(
    value = clbp2_s2_dk_m[[region]],
    group = clbp2_s2_dk_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  n1 <- sum(clbp2_s2_dk_m$cohort == "control")
  n2 <- sum(clbp2_s2_dk_m$cohort == "cbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp2_s2_dk_m[[region]][clbp2_s2_dk_m$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp2_s2_dk_m[[region]][clbp2_s2_dk_m$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp2_s2_dk_m[[region]][clbp2_s2_dk_m$cohort == "cbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp2_s2_dk_m[[region]][clbp2_s2_dk_m$cohort == "cbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp2_s2_dk_m_summary <- do.call(rbind, clbp2_s2_dk_m_results)

clbp2_s2_dk_m_summary$significant <- clbp2_s2_dk_m_summary$p_value < 0.05 & abs(clbp2_s2_dk_m_summary$Hedges_g) > 0.5

clbp2_s2_dk_m_summary_long <- clbp2_s2_dk_m_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp2_s2_dk_m_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp2_s2_dk_m_summary_long_2 <- clbp2_s2_dk_m_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp2_s2_dk_m_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp2_s2_dk_m_summary_long_2 <- clbp2_s2_dk_m_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp2_s2_dk_m_summary_long_2 <- clbp2_s2_dk_m_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_s2_m_Cortical_Table <- subset(clbp2_s2_dk_m_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                                    'GausCurv'))

write_xlsx(clbp_s2_m_Cortical_Table, "CLBP_2_s2_m_Cortical.xlsx")


clbp2_s2_dk_m_figure <- subset(clbp2_s2_dk_m_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                               select = c('hemi','region','Hedges_g','Measurement','p_value'))

clbp2_s2_dk_m_figure$Measurement[clbp2_s2_dk_m_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp2_s2_dk_m_figure$Measurement[clbp2_s2_dk_m_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp2_s2_dk_m_figure$Measurement[clbp2_s2_dk_m_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp2_s2_dk_m_figure$Measurement[clbp2_s2_dk_m_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp2_s2_dk_m_figure$Measurement[clbp2_s2_dk_m_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp2_s2_dk_m_figure)[which(names(clbp2_s2_dk_m_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp2_s2_dk_m_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-2, 2)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp2_s2_dk_m_figure <- clbp2_s2_dk_m_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

#########################################################################

clbp2_s2_dk_f_results <- lapply(colnames(clbp2_s2_dk_f)[4:ncol(clbp2_s2_dk_f)], 
                                function(region) {
                                  
  t_test <- t.test(clbp2_s2_dk_f[[region]] ~ clbp2_s2_dk_f$cohort)
  
  temp_df <- data.frame(
    value = clbp2_s2_dk_f[[region]],
    group = clbp2_s2_dk_f$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  n1 <- sum(clbp2_s2_dk_f$cohort == "control")
  n2 <- sum(clbp2_s2_dk_f$cohort == "cbp")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbp2_s2_dk_f[[region]][clbp2_s2_dk_f$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbp2_s2_dk_f[[region]][clbp2_s2_dk_f$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbp2_s2_dk_f[[region]][clbp2_s2_dk_f$cohort == "cbp"], na.rm = TRUE),
    SD_Group2 = sd(clbp2_s2_dk_f[[region]][clbp2_s2_dk_f$cohort == "cbp"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbp2_s2_dk_f_summary <- do.call(rbind, clbp2_s2_dk_f_results)

clbp2_s2_dk_f_summary$significant <- clbp2_s2_dk_f_summary$p_value < 0.05 & abs(clbp2_s2_dk_f_summary$Hedges_g) > 0.5

clbp2_s2_dk_f_summary_long <- clbp2_s2_dk_f_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(clbp2_s2_dk_f_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

clbp2_s2_dk_f_summary_long_2 <- clbp2_s2_dk_f_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- clbp2_s2_dk_f_summary_long_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

clbp2_s2_dk_f_summary_long_2 <- clbp2_s2_dk_f_summary_long_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

clbp2_s2_dk_f_summary_long_2 <- clbp2_s2_dk_f_summary_long_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

clbp_s2_f_Cortical_Table <- subset(clbp2_s2_dk_f_summary_long_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                                                    'GausCurv'))

write_xlsx(clbp_s2_f_Cortical_Table, "CLBP_2_s2_f_Cortical.xlsx")


clbp2_s2_dk_f_figure <- subset(clbp2_s2_dk_f_summary_long_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                               select = c('hemi','region','Hedges_g','Measurement','p_value'))

clbp2_s2_dk_f_figure$Measurement[clbp2_s2_dk_f_figure$Measurement == 'SurfArea'] <- 'Surface Area'
clbp2_s2_dk_f_figure$Measurement[clbp2_s2_dk_f_figure$Measurement == 'GrayVol'] <- 'Volume'
clbp2_s2_dk_f_figure$Measurement[clbp2_s2_dk_f_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
clbp2_s2_dk_f_figure$Measurement[clbp2_s2_dk_f_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
clbp2_s2_dk_f_figure$Measurement[clbp2_s2_dk_f_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(clbp2_s2_dk_f_figure)[which(names(clbp2_s2_dk_f_figure) == "Hedges_g")] <- "Hedge's G"

ggplot(clbp2_s2_dk_f_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-2, 2)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in CLBP vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

clbp2_s2_dk_f_figure <- clbp2_s2_dk_f_figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

#############################################################################

clbp_vol <- clbp_dk %>%
  select(ends_with("GrayVol"))

clbp_vol <- cbind(clbp_icv, clbp_vol)

clbp_vol_results <- lapply(colnames(clbp_vol)[11:ncol(clbp_vol)], function(region) {
  
  # Raw ROI volume
  value_raw <- clbp_vol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- clbp_vol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(clbp_vol$code)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ clbp_vol$code)
  
  temp_df <- data.frame(
    value = value_adj,
    group = clbp_vol$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "clbp"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(clbp_vol$code == "control" & !is.na(value_adj))
  n2 <- sum(clbp_vol$code == "clbp" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[clbp_vol$code == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[clbp_vol$code == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[clbp_vol$code == "clbp"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[clbp_vol$code == "clbp"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

clbp_vol_summary <- do.call(rbind, clbp_vol_results)

#############################################################################

clbp2_s1_vol <- clbp2_s1_dk %>%
  select(ends_with("GrayVol"))

clbps1_vol <- cbind(clbp2_s1_icv, clbp2_s1_vol)

clbps1_vol_results <- lapply(colnames(clbps1_vol)[4:ncol(clbps1_vol)], function(region) {
  
  # Raw ROI volume
  value_raw <- clbps1_vol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- clbps1_vol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(clbps1_vol$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ clbps1_vol$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = clbps1_vol$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(clbps1_vol$cohort == "control" & !is.na(value_adj))
  n2 <- sum(clbps1_vol$cohort == "cbp" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[clbps1_vol$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[clbps1_vol$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[clbps1_vol$cohort == "cbp"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[clbps1_vol$cohort == "cbp"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

clbps1_vol_summary <- do.call(rbind, clbps1_vol_results)


#############################################################################

clbp2_s2_vol <- clbp2_s2_dk %>%
  select(ends_with("GrayVol"))

clbps2_vol <- cbind(clbp2_s2_icv, clbp2_s2_vol)

clbps2_vol_results <- lapply(colnames(clbps2_vol)[4:ncol(clbps2_vol)], function(region) {
  
  # Raw ROI volume
  value_raw <- clbps2_vol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- clbps2_vol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(clbps2_vol$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ clbps2_vol$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = clbps2_vol$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "cbp"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(clbps2_vol$cohort == "control" & !is.na(value_adj))
  n2 <- sum(clbps2_vol$cohort == "cbp" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[clbps2_vol$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[clbps2_vol$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[clbps2_vol$cohort == "cbp"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[clbps2_vol$cohort == "cbp"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

clbps2_vol_summary <- do.call(rbind, clbps2_vol_results)





