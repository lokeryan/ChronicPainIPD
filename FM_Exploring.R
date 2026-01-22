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

FM_Metadata <- data.frame(
  readr::read_tsv("R:\\43_Ryan_Loke\\from the lab computer\\FM_Data\\participants.tsv"))

FM_Metadata$sex <- "Female"

FM_cortical_long <- read.csv(
  "R:/43_Ryan_Loke/from the lab computer/FM_Data/cortical_stats_long.csv",
  sep = ","
)

FM_Metadata$participant_id <- 77:116

FM_cortical_long <- FM_cortical_long %>%
  left_join(dplyr::select(FM_Metadata, participant_id, age, sex, group, fm_years,
                          pi, pcs, hlpnss, mgnftn, rmntn, psp, stai, state, trait,
                          cesd), by = c("Subject" = "participant_id"))

#######################################################
#Compile all the cortical statistics
#######################################################

FM_Data <- FM_cortical_long %>%
  mutate(hemisphere_region_measure = paste(Hemisphere, Region, Measure, sep = "_")) %>%
  dplyr::select(-Region, -Hemisphere, -Measure) %>%
  pivot_wider(names_from = hemisphere_region_measure, values_from = Value)
  
FM_Results <- lapply(colnames(FM_Data)[16:ncol(FM_Data)], 
                             function(region) {
                               
   t_test <- t.test(FM_Data[[region]] ~ FM_Data$group)
   
   d_result <- cohen.d(FM_Data[[region]] ~ FM_Data$group)
   d_value <- d_result$estimate
   
   n1 <- sum(FM_Data$group == "FM")
   n2 <- sum(FM_Data$group == "HC")
   
   se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
   ci_lower <- d_value - 1.96 * se_d
   ci_upper <- d_value + 1.96 * se_d
   
   data.frame(
     Region = region,
     p_value = t_test$p.value,
     Mean_Group1 = mean(FM_Data[[region]][FM_Data$group == "FM"], na.rm = TRUE),
     SD_Group1 = sd(FM_Data[[region]][FM_Data$group == "FM"], na.rm = TRUE),
     Mean_Group2 = mean(FM_Data[[region]][FM_Data$group == "HC"], na.rm = TRUE),
     SD_Group2 = sd(FM_Data[[region]][FM_Data$group == "HC"], na.rm = TRUE),
     t_statistic = t_test$statistic,
     Cohen_d = d_value,
     SE_Cohen_d = se_d,
     CI_lower = ci_lower,
     CI_upper = ci_upper
   )
})
  
FM_Summary <- do.call(rbind, FM_Results)

which(FM_Summary$p_value < 0.05 & abs(FM_Summary$Cohen_d) > 0.8)

write_xlsx(FM_summary, "FM_results.xlsx") 

#######################################################
#Analyze subcortical volumes
#######################################################

FM_Subcort <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_Data/subcortical_volumes.csv",
                       sep = "\t")

FM_Subcort <- FM_Subcort[ ,colSums(FM_Subcort != 0) > 0]

FM_Subcort <- cbind(FM_Subcort[ , 1, drop = F], FM_Metadata[c("group","sex","age",
                                                              "fm_years","pi","pcs",
                                                              "hlpnss","mgnftn","rmntn",
                                                              "psp","stai","state",
                                                              "trait","cesd")],
                             FM_Subcort[, -1, drop = F])

colnames(FM_Subcort)[1] <- "SubjectID"

FM_Sub_Results <- lapply(colnames(FM_Subcort)[16:ncol(FM_Subcort)], 
                     function(region) {
                       
   t_test <- t.test(FM_Subcort[[region]] ~ FM_Subcort$group)
   
   d_result <- cohen.d(FM_Subcort[[region]] ~ FM_Subcort$group)
   d_value <- d_result$estimate
   
   n1 <- sum(FM_Subcort$group == "FM")
   n2 <- sum(FM_Subcort$group == "HC")
   
   se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
   ci_lower <- d_value - 1.96 * se_d
   ci_upper <- d_value + 1.96 * se_d
   
   data.frame(
     Region = region,
     p_value = t_test$p.value,
     Mean_Group1 = mean(FM_Subcort[[region]][FM_Subcort$group == "FM"], na.rm = TRUE),
     SD_Group1 = sd(FM_Subcort[[region]][FM_Subcort$group == "FM"], na.rm = TRUE),
     N_Group1 = n1,
     Mean_Group2 = mean(FM_Subcort[[region]][FM_Subcort$group == "HC"], na.rm = TRUE),
     SD_Group2 = sd(FM_Subcort[[region]][FM_Subcort$group == "HC"], na.rm = TRUE),
     N_Group2 = n2,
     t_statistic = t_test$statistic,
     Cohen_d = d_value,
     SE_Cohen_d = se_d,
     CI_lower = ci_lower,
     CI_upper = ci_upper
   )
})

FM_Sub_Summary <- do.call(rbind, FM_Sub_Results)

which(FM_Sub_Summary$p_value < 0.05 & abs(FM_Sub_Summary$Cohen_d) > 0.8)

FM_Sub_Summary <- FM_Sub_Summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

#######################################################
#look at intracranial volume
#######################################################

FM_ICV <- read.csv(
  "R:/43_Ryan_Loke/from the lab computer/FM_Data/ICV_Data.csv", 
  row.names =  NULL
)
FM_ICV$ICV <- NULL
colnames(FM_ICV)[1] <- "SubjectID"
colnames(FM_ICV)[2] <- "ICV"

FM_ICV <- cbind(FM_ICV[ , 1:2, drop = F], FM_Metadata[c("group","sex","age",
                                                              "fm_years","pi","pcs",
                                                              "hlpnss","mgnftn","rmntn",
                                                              "psp","stai","state",
                                                              "trait","cesd")])

FM_ICV_Summary <- FM_ICV %>%
  group_by(group) %>%
  summarize(
    mean_ICV = mean(ICV, na.rm = T),
    sd_ICV = sd(ICV, na.rm = T),
    n = n()
  )
#######################################################
#Take a look at cortical thickness
#######################################################

FM_ACT <- read.csv(
  "R:/43_Ryan_Loke/from the lab computer/FM_Data/cortical_thickness.csv"
)

FM_ACT <- cbind(FM_ACT[ , 1:3, drop = F], FM_Metadata[c("group","sex","age",
                                                        "fm_years","pi","pcs",
                                                        "hlpnss","mgnftn","rmntn",
                                                        "psp","stai","state",
                                                        "trait","cesd")])

FM_CT_Summary <- FM_ACT %>%
  group_by(group) %>%
  summarize(
    mean_rh_CT = mean(rh_thickness, na.rm = T),
    mean_lh_CT = mean(lh_thickness, na.rm = T),
    sd_rh_CT = sd(rh_thickness, na.rm = T),
    sd_lh_CT = sd(lh_thickness, na.rm = T),
    n = n()
  )

ggplot(FM_ACT, aes(x = group, y = lh_thickness, fill = group)) +
  geom_boxplot(width = .3, alpha = .3) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  stat_compare_means(method = 't.test')

FM_ACT %>%
  group_by(group) %>%
  summarise(
    Mean_rh = mean(rh_thickness),
    SD_rh = sd(rh_thickness),
    N_rh = n(),
    Mean_lh = mean(lh_thickness),
    SD_lh = sd(lh_thickness),
    N_lh = n()
  )

FM_ICV %>%
  group_by(group) %>%
  summarise(
    Mean_icv = mean(ICV),
    SD_icv = sd(ICV),
    N_rh = n()
  )

ggplot(FM_ICV, aes(x= group, y = ICV)) + 
  geom_boxplot() + 
  theme_minimal() + 
  stat_compare_means(method = 't.test')

#######################################################
#VISUALIZATION
#######################################################

FM_Summary$significant <- FM_Summary$p_value < 0.05 & abs(FM_Summary$Cohen_d) > 0.8

ggplot(FM_Summary, aes(x = Cohen_d, y = -log10(p_value))) +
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
  xlim(-2,2) + ylim(0,10)

FM_Sub_Summary$significant <- FM_Sub_Summary$p_value < 0.05 & abs(FM_Sub_Summary$Cohen_d) > 0.8

ggplot(FM_Sub_Summary, aes(x = Cohen_d, y = -log10(p_value))) +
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
  xlim(-2,2) + ylim(0,4)


ggplot(FM_Data, aes(x =group, y = `rh_G_front_sup_gauscurv`)) + 
  geom_boxplot()+ 
  geom_jitter()

FM_CT_long <- FM_CT_Summary %>%
  pivot_longer(
    cols = c(mean_rh_CT, mean_lh_CT, sd_rh_CT, sd_lh_CT),
    names_to = c("Measure", "Hemisphere"),
    names_pattern = "^(mean|sd)_(.*)_CT$",
    values_to = "Value"
  ) %>%
  pivot_wider(
    names_from = Measure,
    values_from = Value
  ) %>%
  mutate(se = sd / sqrt(n))

ggplot(FM_CT_long, aes(x = group, y = mean, color = group)) +
  geom_point(position = position_dodge(0.5), size = 3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                position = position_dodge(0.5), width = 0.2) +
  facet_wrap(~ Hemisphere, scales = 'free') +
  labs(title = "Cortical Thickness by Group, Sex, and Hemisphere",
       x = "Group", y = "Mean Cortical Thickness") +
  theme_minimal() +
  scale_color_manual(values = c("FM" = "coral", "HC" = "lightblue"))

FM_long <- FM_Summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(FM_long, aes(x = Cohen_d, y = -log10(p_value))) +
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
  facet_wrap(~Measurement, scales = 'free')

FM_top_regions <- FM_long %>%
  group_by(Measurement) %>%
  slice_min(order_by = p_value, n = 10) %>%
  ungroup() %>%
  mutate(Region = fct_reorder(Region, p_value))

ggplot(FM_top_regions, aes(x = -log10(p_value), y = Region)) +
  geom_point(aes(size = abs(Cohen_d), color = p_value)) +
  scale_color_gradient(low = "red", high = "blue", name = "p-value") +
  scale_size_continuous(name = "Effect Size (|Cohen's d|)") +
  facet_wrap(~Measurement, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Top 10 Regions per Measurement Type",
    x = "-log10(p-value)",
    y = "Region"
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )

ggplot(FM_ICV_Summary, aes(x=group, y=mean_ICV)) +
  geom_bar(stat="identity", position=position_dodge()) +
  geom_errorbar(aes(ymin=mean_ICV - sd_ICV, ymax=mean_ICV + sd_ICV),
                position=position_dodge(0.9), width=0.2) +
  labs(x="Group", y="Mean ICV", fill="Sex") +
  theme_minimal()

ggplot(FM_ICV_Summary, aes(x=group, y=mean_ICV)) +
  geom_point(position = position_dodge(0.5), size = 3) +
  geom_errorbar(aes(ymin = mean_ICV - sd_ICV, ymax = mean_ICV + sd_ICV),
                position = position_dodge(0.5), width = 0.2) +
  labs(title = "ICV by Group",
       x = "Group", y = "Mean ICV") +
  theme_minimal()


FM <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_Data/dk_all_stats.csv",
               sep = ',')

FM <- data.frame(FM)
view(FM)

fmtest <- FM %>%
  select(ends_with(c("GrayVol","SurfArea","ThickAvg","GausCurv","MeanCurv")))
fmoutlier <- scale(fmtest)

which(abs(fmoutlier) > 5, arr.ind = T)

FM <- add_column(FM, FM_Metadata$group, .after = 'subject')
names(FM)[names(FM) == "FM_Metadata$group"] <- "cohort"

FM_Subcort <- FM[,615:ncol(FM)]

FM <- FM[,1:614]

FM_DK_Results <- lapply(colnames(FM)[3:ncol(FM)], 
                        function(region) {
                          
  t_test <- t.test(FM[[region]] ~ FM$cohort)
  
  d_result <- cohen.d(FM[[region]] ~ FM$cohort)
  d_value <- d_result$estimate
  
  n1 <- sum(FM$cohort == "FM")
  n2 <- sum(FM$cohort == "HC")
  
  se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
  ci_lower <- d_value - 1.96 * se_d
  ci_upper <- d_value + 1.96 * se_d
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(FM[[region]][FM$cohort == "FM"], na.rm = TRUE),
    Mean_Group2 = mean(FM[[region]][FM$cohort == "HC"], na.rm = TRUE),
    t_statistic = t_test$statistic,
    Cohen_d = d_value,
    SE_Cohen_d = se_d,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

FM_DK_Summary <- do.call(rbind, FM_DK_Results)

FM_DK_Summary$significant <- FM_DK_Summary$p_value < 0.05 & abs(FM_DK_Summary$Cohen_d) > 0.5

FM_DK_Summary_long <- FM_DK_Summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(FM_DK_Summary_long, aes(x = Cohen_d, y = -log10(p_value))) +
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
  xlim(-2,2)

FM_WM <- read.csv("R:/43_Ryan_Loke/from the lab computer/FM_Data/wm_volumes.csv",
               sep = ',')

FM_WM <- add_column(FM_WM, FM_Metadata$group, .after = 'subjectID')
names(FM_WM)[names(FM_WM) == "FM_Metadata$group"] <- "cohort"

FM_WM_Results <- lapply(colnames(FM_WM)[3:ncol(FM_WM)], 
                        function(region) {
                          
  t_test <- t.test(FM_WM[[region]] ~ FM_WM$cohort)
  
  d_result <- cohen.d(FM_WM[[region]] ~ FM_WM$cohort)
  d_value <- d_result$estimate
  
  n1 <- sum(FM_WM$cohort == "FM")
  n2 <- sum(FM_WM$cohort == "HC")
  
  se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
  ci_lower <- d_value - 1.96 * se_d
  ci_upper <- d_value + 1.96 * se_d
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(FM_WM[[region]][FM_WM$cohort == "FM"], na.rm = TRUE),
    SD_Group1 = sd(FM_WM[[region]][FM_WM$cohort == "FM"], na.rm = TRUE),
    Mean_Group2 = mean(FM_WM[[region]][FM_WM$cohort == "HC"], na.rm = TRUE),
    SD_Group2 = sd(FM_WM[[region]][FM_WM$cohort == "HC"], na.rm = TRUE),
    t_statistic = t_test$statistic,
    Cohen_d = d_value,
    SE_Cohen_d = se_d,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

FM_WM_Summary <- do.call(rbind, FM_WM_Results)

FM_WM_Summary$significant <- FM_WM_Summary$p_value < 0.05 & abs(FM_WM_Summary$Cohen_d) > 0.5

ggplot(FM_WM_Summary, aes(x = Cohen_d, y = -log10(p_value))) +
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
  theme(legend.position = "top")+ 
  xlim(-2,2)

FM_WM_Summary <- FM_WM_Summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))



#########################################################################
#Lasso
#########################################################################

#Time to work on visualizing 
#This is all the data from the DK atlas
view(FM)

fmlong <- FM %>%
  pivot_longer(
    cols = starts_with("lh_") | starts_with("rh_"),
    names_to = c('hemi', 'region', 'measure'),
    names_pattern = "(.{2})_(.*?)_(.*)",
    values_to = 'value'
  )

fmlong$hemi[fmlong$hemi == 'lh'] <- 'left'
fmlong$hemi[fmlong$hemi == 'rh'] <- 'right'

regions <- fmlong$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

fmlong <- fmlong %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))


fmlong <- FM_DK_Summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

fmlonger <- fmlong %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- fmlonger$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

fmlonger <- fmlonger %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

fmfigure <- subset(fmlonger, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg'),
                   select = c('hemi','region','Cohen_d','Measurement','p_value'))

fmfigure$Measurement[fmfigure$Measurement == 'SurfArea'] <- 'Surface Area'
fmfigure$Measurement[fmfigure$Measurement == 'GrayVol'] <- 'Volume'
fmfigure$Measurement[fmfigure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
fmfigure$Measurement[fmfigure$Measurement == 'MeanCurv'] <- 'Mean Curvature'

fmfigure <- fmfigure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup() 

fmfilt <- fmfigure %>%
  filter(p_value < 0.05)

which(fmfigure$Cohen_d < -1)

fmfigure$Cohen_d[fmfigure$Cohen_d < -1] <- -.9

ggplot(fmfigure, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature")), ncol = 1) + 
  theme(legend.position = c(1,.63)) 

ggplot(fmfilt, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1, 1)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature")), ncol = 1) + 
  theme(legend.position = c(1,.63)) 

filt <- fmfigure %>%
  filter(FDR < 0.05)

ggplot(filt, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.8, 1.8)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature")), ncol = 1) + 
  theme(legend.position = c(1,.63)) 

#########################################################################
#SPLSDA
#########################################################################

library(mixOmics)

FM_outcome <- factor(FM$cohort, levels = c("HC","FM"))

FM_filtered <- FM[, grepl("ThickAvg|MeanCurv|SurfArea|GrayVol", colnames(FM))]

FM_scaled <- scale(FM_filtered)

FM_splsda <- splsda(FM_scaled, FM_outcome, ncomp = 2, keepX = c(5,5))

plotIndiv(FM_splsda, comp = c(1,2), group = FM_outcome, 
          legend = T, title = 'HC vs FM')

plotLoadings(FM_splsda, method = 'mean', contrib = 'max')

plotVar(FM_splsda)

print(selectVar(FM_splsda, comp = 1)$value)
print(selectVar(FM_splsda, comp = 2)$value)

which(abs(FM_scaled) > 4, arr.ind = T)

which(abs(FM_scaled) > 4, arr.ind = T)

data_part <- FM[, -(1:2)]
data_part[abs(FM_scaled) > 5] <- NA

FM[,-(1:2)] <- data_part

#########################################################################
#Rerun with hedge's g instead
#########################################################################

FM_Results_2 <- lapply(colnames(FM)[3:ncol(FM)], 
                       function(region) {
  
  t_test <- t.test(FM[[region]] ~ FM$cohort)
  
  temp_df <- data.frame(
    value = FM[[region]],
    group = FM$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "FM"]
  
  n1 <- sum(FM$cohort == "HC")
  n2 <- sum(FM$cohort == "FM")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(FM[[region]][FM$cohort == "HC"], na.rm = TRUE),
    SD_Group1 = sd(FM[[region]][FM$cohort == "HC"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(FM[[region]][FM$cohort == "FM"], na.rm = TRUE),
    SD_Group2 = sd(FM[[region]][FM$cohort == "FM"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

FM_Summary_2 <- do.call(rbind, FM_Results_2)

FM_Summary_2$significant <- FM_Summary_2$p_value < 0.05 & abs(FM_Summary_2$Hedges_g) > 0.5

FM_Summary_2_long <- FM_Summary_2 %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(FM_Summary_2_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

FM_Data
FM

ggplot(, aes(x = FM_Data$pcs, y = FM$lh_entorhinal_GrayVol)) + 
  geom_point() + 
  geom_smooth(method = 'lm') + 
  theme_minimal()

cor.test(FM_Data$pcs, FM$lh_entorhinal_SurfArea, method = 'pearson')

fmlonger_2 <- FM_Summary_2_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))


regions <- fmlonger_2$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

fmlonger_2 <- fmlonger_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

fmlonger_2 <- fmlonger_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

FM_cortical_table <- subset(fmlonger_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                            'GausCurv'))

write_xlsx(FM_cortical_table, "FM1_Cortical.xlsx")

fmfigure_2 <- subset(fmlonger_2, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'),
                   select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

fmfigure_2$Measurement[fmfigure_2$Measurement == 'SurfArea'] <- 'Surface Area'
fmfigure_2$Measurement[fmfigure_2$Measurement == 'GrayVol'] <- 'Volume'
fmfigure_2$Measurement[fmfigure_2$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
fmfigure_2$Measurement[fmfigure_2$Measurement == 'MeanCurv'] <- 'Mean Curvature'
fmfigure_2$Measurement[fmfigure_2$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(fmfigure_2)[which(names(fmfigure_2) == "Hedges_g")] <- "Hedge's G"

ggplot(fmfigure_2, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in FM vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

fmfigure_2 <- fmfigure_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

FM_CT <- subset(fmfigure_2, Measurement == 'Cortical Thickness' & FDR < 0.05)

ggplot(FM_CT, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75,1.75)) + 
  theme_void() + 
  labs(title = 'Mean curvature effect size by only significant regions') + 
  theme(legend.position = 'none')

fm_ct_figure <- subset(fmfigure_2, Measurement == 'Cortical Thickness')

ggplot(fm_ct_figure, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes of Cortical Thickness in FM vs Controls")  + 
  theme(legend.position = 'bottom', legend.key.width = unit(1,'cm')) 

fm_ct_filt <- fm_ct_figure %>%
  filter(FDR < 0.05)

ggplot(fm_ct_filt, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes of Cortical Thickness in FM vs Controls")  + 
  theme(legend.position = 'bottom', legend.key.width = unit(1,'cm')) 

#Subcortical analysis redo

FM_Subcort <- add_column(FM_Subcort, FM$subject, .before = 'Left.Lateral.Ventricle')
colnames(FM_Subcort)[1] <- 'subjectID'

FM_Subcort <- add_column(FM_Subcort, FM$cohort, .after = 'subjectID')
colnames(FM_Subcort)[2] <- 'group'

FM_sub_results_2 <- lapply(colnames(FM_Subcort)[3:ncol(FM_Subcort)], 
                             function(region) {
                               
 t_test <- t.test(FM_Subcort[[region]] ~ FM_Subcort$group)
 
 d_result <- cohen.d(FM_Subcort[[region]] ~ FM_Subcort$group)
 d_value <- d_result$estimate
 
 n1 <- sum(FM_Subcort$group == "HC")
 n2 <- sum(FM_Subcort$group == "FM")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(FM_Subcort[[region]][FM_Subcort$group == "HC"], na.rm = TRUE),
   SD_Group1 = sd(FM_Subcort[[region]][FM_Subcort$group == "HC"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(FM_Subcort[[region]][FM_Subcort$group == "FM"], na.rm = TRUE),
   SD_Group2 = sd(FM_Subcort[[region]][FM_Subcort$group == "FM"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

FM_sub_summary_2 <- do.call(rbind, FM_sub_results_2)

fmicv <- FM_ICV[1:3]

fmvol <- FM %>%
  select(ends_with("GrayVol"))

fm_vol <- cbind(fmicv, fmvol)

fm_vol

fm_vol_results <- lapply(colnames(fm_vol)[4:ncol(fm_vol)], function(region) {
  
  # Raw ROI volume
  value_raw <- fm_vol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- fm_vol$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(fm_vol$group)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ fm_vol$group)
  
  temp_df <- data.frame(
    value = value_adj,
    group = fm_vol$group
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "HC" & g_result$group_foc == "FM"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(fm_vol$group == "HC" & !is.na(value_adj))
  n2 <- sum(fm_vol$group == "FM" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[fm_vol$group == "HC"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[fm_vol$group == "HC"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[fm_vol$group == "FM"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[fm_vol$group == "FM"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

fm_vol_summary <- do.call(rbind, fm_vol_results)


