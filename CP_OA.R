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
library(ggseg)
library(stringdist)
library(paletteer)
library(ggthemes)
library(boot)
library(dplyr)
library(purrr)
library(stringr)
library(readr)

df <- data.frame(Summary)

df$significant <- df$p_value < 0.05 & abs(df$Cohen_d) > 0.8

OA_Sub <- data.frame(SUB_PvH_Summary)

OA_ICV <- data.frame(icv_Summary)

p <- ggplot(df, aes(x = Cohen_d, y = -log10(p_value))) +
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

ggplotly(p, tooltip = 'text')

# heatmap_data <- melt(df, id.vars = "Region", measure.vars = c("Cohen_d", "p_value"))


ggplot(heatmap_data, aes(x = variable, y = Region, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0) +
  labs(x = "Metric", y = "Brain Region", title = "Heatmap of Metrics") +
  theme_minimal()

df_long <- melt(df, id.vars = "Region", measure.vars = c("Mean_Group1", "Mean_Group2"))

# Add corresponding CI for each group
df_long$CI_lower <- ifelse(df_long$variable == "Mean_Group1", df$Mean_Group1 - 1.96 * df$SE_Cohen_d, df$Mean_Group2 - 1.96 * df$SE_Cohen_d)
df_long$CI_upper <- ifelse(df_long$variable == "Mean_Group1", df$Mean_Group1 + 1.96 * df$SE_Cohen_d, df$Mean_Group2 + 1.96 * df$SE_Cohen_d)

ggplot(df_long, aes(x = value, y = reorder(Region, value), color = variable)) +
  geom_point(position = position_dodge(width = 0.5)) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.2, position = position_dodge(width = 0.5)) +
  labs(x = "Mean Value", y = "Brain Region", color = "Group", title = "Dot Plot with Error Bars") +
  theme_minimal()

ggplot(df, aes(x = Cohen_d, y = reorder(Region, Cohen_d))) +
  geom_point() +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.2) +
  labs(x = "Cohen's d (Effect Size)", y = "Brain Region", title = "Forest Plot of Effect Sizes") +
  theme_minimal()

df_long <- melt(df, id.vars = "Region", measure.vars = c("Mean_Group1", "Mean_Group2"))

ggplot(df_long, aes(x = Region, y = value, fill = variable)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  labs(x = "Brain Region", y = "Mean Value", fill = "Group", title = "Grouped Bar Plot") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  theme_minimal()

long <- df %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(long, aes(x = Cohen_d, y = -log10(p_value))) +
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

top_regions <- long %>%
  group_by(Measurement) %>%
  slice_min(order_by = p_value, n = 10) %>%
  ungroup() %>%
  mutate(Region = fct_reorder(Region, p_value))

ggplot(top_regions, aes(x = -log10(p_value), y = Region)) +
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

CT <- data.frame(CT_Summary)

#pivot longer and calculate SE
CT_long <- CT %>%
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

#Plot

ggplot(CT_long, aes(x = V9, y = mean, color = V3, shape = V3)) +
  geom_point(position = position_dodge(0.5), size = 3) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                position = position_dodge(0.5), width = 0.2) +
  facet_wrap(~ Hemisphere, scales = 'free') +
  labs(title = "Cortical Thickness by Group, Sex, and Hemisphere",
       x = "Group", y = "Mean Cortical Thickness") +
  theme_minimal() +
  scale_color_manual(values = c("Female" = "coral", "Male" = "lightblue"))

ggplot(CT_long, aes(x = V9, y = mean, fill = V3)) +
  geom_violin(position = position_dodge(0.9), alpha = 0.6) +
  geom_point(position = position_dodge(0.9), shape = 21, color = "black") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                position = position_dodge(0.9), width = 0.2) +
  facet_wrap(~ Hemisphere) +
  labs(title = "Cortical Thickness by Group, Sex, and Hemisphere",
       x = "Group", y = "Mean Cortical Thickness") +
  theme_minimal() +
  scale_fill_manual(values = c("Female" = "coral", "Male" = "lightblue"))


OA_Sub$significant <- OA_Sub$p_value < 0.05 & abs(OA_Sub$Cohen_d) > 0.8

OA_Sub <- OA_Sub %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) 

length(which(OA_Sub$FDR < 0.05))

ggplot(OA_Sub, aes(x = Cohen_d, y = -log10(p_value))) +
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

ggplot(OA_ICV, aes(x=V9, y=mean_icv, fill=V3)) +
  geom_boxplot() +
  labs(x="Group", y="ICV", fill="Sex") +
  theme_minimal()

ggplot(OA_ICV, aes(x=V9, y=mean_icv, fill=V3)) +
  geom_bar(stat="identity", position=position_dodge()) +
  geom_errorbar(aes(ymin=mean_icv - sd_ICV, ymax=mean_icv + sd_ICV),
                position=position_dodge(0.9), width=0.2) +
  labs(x="Group", y="Mean ICV", fill="Sex") +
  theme_minimal()

ggplot(OA_ICV, aes(x=V9, y=mean_icv, shape=V3, color = V3)) +
  geom_point(position = position_dodge(0.5), size = 3) +
  geom_errorbar(aes(ymin = mean_icv - sd_ICV, ymax = mean_icv + sd_ICV),
                position = position_dodge(0.5), width = 0.2) +
  labs(title = "ICV by Group and Sex",
       x = "Group", y = "Mean ICV") +
  theme_minimal() +
  scale_color_manual(values = c("Female" = "coral", "Male" = "lightblue"))


OA <- read.csv("R:/43_Ryan_Loke/from the lab computer/OA_Data/dk_all_stats.csv",
               sep = ',')

OA_DK <- data.frame(OA)

colnames(OA)[613]
OA_subcort <- OA[,614:ncol(OA)]


OA_DK <- OA_DK[,1:614]

OA_WM <- read.csv("R:/43_Ryan_Loke/from the lab computer/OA_Data/wm_volumes.csv",
               sep = ',')

OA_WM <- data.frame(OA_WM)

OA_Meta <- data.frame(
  readr::read_tsv("R:\\43_Ryan_Loke\\Ch_3\\OABIDS\\participants.tsv"))

OA_DK <- add_column(OA_DK, OA_Meta$type, .after = 'subject')

names(OA_DK)[names(OA_DK) == "OA_Meta$type"] <- "cohort"

OA_Meta %>%
  group_by(type) %>%
  summarise(
    Mean_age = mean(Age),
    SD_Age = sd(Age),
    N = n()
  )

OA_Meta %>%
  group_by(type, gender) %>%
  summarise(
    Mean_age = mean(Age),
    SD_Age = sd(Age),
    N = n()
  )

###################################################################
#Analysis 
###################################################################

OA_DK_Results <- lapply(colnames(OA_DK)[3:ncol(OA_DK)], 
                         function(region) {
                           
 t_test <- t.test(OA_DK[[region]] ~ OA_DK$cohort)
 
 d_result <- cohen.d(OA_DK[[region]] ~ OA_DK$cohort)
 d_value <- d_result$estimate
 
 n1 <- sum(OA_DK$cohort == "patient")
 n2 <- sum(OA_DK$cohort == "control")
 
 se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
 ci_lower <- d_value - 1.96 * se_d
 ci_upper <- d_value + 1.96 * se_d
 
 data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(OA_DK[[region]][OA_DK$cohort == "patient"], na.rm = TRUE),
   SD_Group1 = sd(OA_DK[[region]][OA_DK$cohort == "patient"], na.rm = TRUE),
   Mean_Group2 = mean(OA_DK[[region]][OA_DK$cohort == "control"], na.rm = TRUE),
   SD_Group2 = sd(OA_DK[[region]][OA_DK$cohort == "control"], na.rm = TRUE),
   t_statistic = t_test$statistic,
   Cohen_d = d_value,
   SE_Cohen_d = se_d,
   CI_lower = ci_lower,
   CI_upper = ci_upper
 )
})

OA_DK_Summary <- do.call(rbind, OA_DK_Results)

OA_DK_Summary$significant <- OA_DK_Summary$p_value < 0.05 & abs(OA_DK_Summary$Cohen_d) > 0.5

OA_DK_Summary_long <- OA_DK_Summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(OA_DK_Summary_long, aes(x = Cohen_d, y = -log10(p_value))) +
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

OA_WM <- read.csv("R:/43_Ryan_Loke/from the lab computer/OA_Data/wm_volumes.csv",
                  sep = ",")

OA_WM <- data.frame(OA_WM)

OA_WM <- add_column(OA_WM, OA_Meta$type, .after = 'subjectID')

names(OA_WM)[names(OA_WM) == "OA_Meta$type"] <- "cohort"

OA_WM_Results <- lapply(colnames(OA_WM)[3:ncol(OA_WM)], 
                        function(region) {

  t_test <- t.test(OA_WM[[region]] ~ OA_WM$cohort)
  
  d_result <- cohen.d(OA_WM[[region]] ~ OA_WM$cohort)
  d_value <- d_result$estimate
  
  n1 <- sum(OA_WM$cohort == "patient")
  n2 <- sum(OA_WM$cohort == "control")
  
  se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
  ci_lower <- d_value - 1.96 * se_d
  ci_upper <- d_value + 1.96 * se_d
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(OA_WM[[region]][OA_WM$cohort == "patient"], na.rm = TRUE),
    Mean_Group2 = mean(OA_WM[[region]][OA_WM$cohort == "control"], na.rm = TRUE),
    t_statistic = t_test$statistic,
    Cohen_d = d_value,
    SE_Cohen_d = se_d,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

OA_WM_Summary <- do.call(rbind, OA_WM_Results)

OA_WM_Summary$significant <- OA_WM_Summary$p_value < 0.05 & abs(OA_WM_Summary$Cohen_d) > 0.5

OA_WM_Summary <- OA_WM_Summary %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) 

ggplot(OA_WM_Summary, aes(x = Cohen_d, y = -log10(p_value))) +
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

#########################################################################
#Lasso
#########################################################################

OA_Data <- OA[,2:ncol(OA)]

OA_Data <- OA_Data[, !grepl("NumVert", colnames(OA_Data))]
OA_Data <- OA_Data[,1:544]

OA_outcome <- OA_DK$cohort
OA_outcome[OA_outcome == 'control'] <- as.numeric(0)
OA_outcome[OA_outcome == 'patient'] <- as.numeric(1)
OA_outcome <- as.numeric(OA_outcome)

OA_Data <- data.matrix(OA_Data)

cv_model <- cv.glmnet(OA_Data, OA_outcome, family = 'binomial', alpha = 1,
                      type.measure = 'class')
lambda <- cv_model$lambda.min
plot(cv_model)

cv_best_model <- glmnet(OA_Data, OA_outcome, family = 'binomial',
                        alpha = 1, lambda = lambda)

coef_list <- as.data.frame(as.matrix(coef(cv_best_model)))

coef_list <- rownames_to_column(coef_list, var = 'Region')

coef_filt <- coef_list[abs(coef_list$s0) > 0, ]
coef_filt

OA_Z <- scale(OA_Data)

##########################################################################
#GGSEG time
##########################################################################

OA_Data_df <- as.data.frame(OA_Data)

OA_Data_df <- add_column(OA_Data_df, OA_Meta[1:2], .before = 1)

OA_long <- OA_Data_df %>%
  pivot_longer(
    cols = starts_with("lh_") | starts_with("rh_"),
    names_to = c('hemi', 'region', 'measure'),
    names_pattern = "(.{2})_(.*?)_(.*)",
    values_to = 'value'
  )

OA_long$hemi[OA_long$hemi == 'lh'] <- 'left'
OA_long$hemi[OA_long$hemi == 'rh'] <- 'right'

regions <- OA_long$region %>% str_to_lower()
atlas_regions <- unique(ggseg::dk$data$region) %>% str_to_lower() 

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(region){
  distances <- stringdist(region, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

OA_long <- OA_long %>%
  mutate(region = str_to_lower(regions),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region)) 

colnames(OA_long)[2] <- 'code'

OA_Curve <- OA_long %>%
  filter(measure == 'MeanCurv') %>%
  group_by(region, hemi, code) %>%
  summarise(value = mean(value, na.rm = T), .groups = 'drop')

ggplot(OA_Curve, aes(fill = value)) +
  geom_brain(atlas = dk, position = position_brain(hemi~side)) +
  scale_fill_distiller(palette = 'RdBu') +
  facet_wrap(~code) +
  theme_void() +
  labs(title = "Average Mean Curve by Group", fill = "MeanCurve")

OA_Curve <- OA_Curve %>%
  mutate(x_pos = ifelse(code == "control", 1, 2))

ggplot(OA_Curve, aes(x = code, y = value, fill = code)) +
  geom_boxplot(width = .3, alpha = .5) +
  geom_point(position = position_jitter(width = 0.05)) +
  geom_line(aes(group = region, x = x_pos), color = "gray50") +
  theme_minimal() +
  labs(x = "Group", y = "Mean curvature of each region") + 
  stat_compare_means(method = 't.test') + 
  geom_violin(alpha = .3, color = NA) + 
  scale_fill_manual(values = c('lightblue','coral')) +
  theme(legend.position = 'none') 
  
OA_longer <- OA_DK_Summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

#Recode the regions

atlas_regions
my_regions <- OA_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

OA_longer <- OA_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

MeanCurve <- subset(OA_longer, Measurement == 'MeanCurv', select = c('hemi','region','Cohen_d','p_value'))
MeanCurve$FDR <- p.adjust(MeanCurve$p_value, method = 'BH',n = length(MeanCurve$p_value))

maxcurve <- max(abs(MeanCurve$Cohen_d))

ggplot(MeanCurve, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, position = position_brain(hemi~side)) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-maxcurve, maxcurve)) + 
  theme_void() +
  labs(title = "Effect size of mean curvature by region")+ 
  theme(legend.text = element_text(size = 12), plot.title = element_text(size = 20))

curvefilt <- MeanCurve %>%
  filter(FDR < 0.05) 

ggplot(curvefilt, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, position = position_brain(hemi~side)) + 
  scale_fill_distiller(palette = 'RdBu',
                        limits = c(-maxcurve, maxcurve)) + 
  theme_void() + 
  labs(title = "Effect size of mean curvature by only significant regions (FDR)")


GausCurve <- subset(OA_longer, Measurement == 'GausCurv', select = c('hemi', 'region', 'Cohen_d'))

maxgaus <- max(abs(GausCurve$Cohen_d))

ggplot(GausCurve, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, position = position_brain(hemi~side)) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-maxgaus, maxgaus)) + 
  theme_void() + 
  labs(title = "Effect size of Gaussian curve by region") + 
  theme(legend.text = element_text(size = 12), plot.title = element_text(size = 20))

GrayVol <- subset(OA_longer, Measurement == 'GrayVol', select = c('hemi', 'region','Cohen_d','p_value'))

GrayVol$FDR <- p.adjust(GrayVol$p_value, method = 'BH')

maxvol <- max(abs(GrayVol$Cohen_d))

ggplot(GrayVol, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, position = position_brain(hemi~side)) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-maxcurve, maxcurve)) + 
  theme_void() + 
  labs(title = "Effect size of volumetric measurements by region")

ThickAvg <- subset(OA_longer, Measurement == 'ThickAvg', select = c('hemi', 'region','Cohen_d','p_value'))
 
ThickAvg$FDR <-  p.adjust(ThickAvg$p_value, method = 'BH')

ggplot(ThickAvg, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, position = position_brain(hemi~side)) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-maxcurve, maxcurve)) + 
  theme_void() + 
  labs(title = "Effect size of cortical thickness measurements by region")

SurfaceArea <- subset(OA_longer, Measurement == 'SurfArea', select = c('hemi', 'region','Cohen_d','p_value'))

SurfaceArea$FDR <- p.adjust(SurfaceArea$p_value, method = 'BH')

ggplot(SurfaceArea, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, position = position_brain(hemi~side)) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-maxcurve, maxcurve)) + 
  theme_void() + 
  labs(title = "Effect size of Surface Area measurements by region")

Figure <- subset(OA_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv'), 
                 select = c('hemi','region','Cohen_d','Measurement','p_value'))

Figure$Measurement[Figure$Measurement == 'SurfArea'] <- 'Surface Area'
Figure$Measurement[Figure$Measurement == 'GrayVol'] <- 'Volume'
Figure$Measurement[Figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
Figure$Measurement[Figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'

colnames(Figure)[which(names(Figure) == "Cohen_d")] <- "Cohen's d"

ggplot(Figure, aes(fill = `Cohen's d`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area","Cortical Thickness","Mean Curvature")), ncol = 1) + 
  theme(legend.position = c(1,.63)) 
  
Figure <- Figure %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

figurefilt <- Figure %>%
  filter(p_value < 0.05)

ggplot(figurefilt, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1, 1)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region") + 
  facet_wrap(~Measurement, ncol = 1) + 
  theme(legend.position = c(1,.63)) 

OA_Vol <- OA_long %>%
  filter(measure == 'GrayVol') %>%
  group_by(region, hemi, code) %>%
  summarise(value = mean(value, na.rm = T), .groups = 'drop')

OA_Vol <- OA_Vol %>%
  mutate(x_pos = ifelse(code == "control", 1, 2))

ggplot(OA_Vol, aes(x = code, y = value, fill = code)) +
  geom_boxplot(width = .3, alpha = .5) +
  geom_point(position = position_jitter(width = 0.05)) +
  geom_line(aes(group = region, x = x_pos), color = "gray50") +
  theme_minimal() +
  labs(x = "Group", y = "Volume of each region") + 
  stat_compare_means(method = 'wilcox.test') + 
  geom_violin(alpha = .3, color = NA) + 
  scale_fill_manual(values = c('lightblue','coral')) +
  theme(legend.position = 'none') 

OA_Vol %>%
  group_by(code) %>%
  summarise(
    shapiro_test = list(shapiro.test(value)),
    .groups = 'drop'
  ) %>%
  mutate(
    statistics = map_dbl(shapiro_test,'statistic'),
    p_value = map_dbl(shapiro_test,'p.value')
  )

wmsubset <- subset(OA_WM, select = -c(TotalCerebralWM, RightCerebralWM, LeftCerebralWM))

OA_WM_long <- wmsubset %>%
  pivot_longer(
    cols = !c(subjectID, cohort),
    names_to ='Region',
    values_to = 'Volume'
  )

wmsummary <- OA_WM_long %>%
  group_by(Region, cohort) %>%
  summarise(value = mean(Volume, na.rm = T), .groups = 'drop')

wmsummary <- wmsummary %>%
  mutate(x_pos = ifelse(cohort == "control", 1, 2))

ggplot(wmsummary, aes(x = cohort, y = value, fill = cohort)) +
  geom_boxplot(width = .3, alpha = .5) +
  geom_point(position = position_jitter(width = 0.05)) +
  geom_line(aes(group = Region, x = x_pos), color = "gray50") +
  theme_minimal() +
  labs(x = "Group", y = "Volume of each region") + 
  stat_compare_means(method = 'wilcox.test') + 
  geom_violin(alpha = .3, color = NA) + 
  scale_fill_manual(values = c('lightblue','coral')) +
  theme(legend.position = 'none') 

ggplot(OA_WM, aes(x = cohort, y = wm.lh.insula, fill = cohort)) + 
  geom_boxplot(width = .3, alpha = .5) +
  geom_point(position = position_jitter(width = 0.05)) +
  theme_minimal() +
  labs(x = "Group", y = "White matter volume under the left insula") + 
  stat_compare_means(method = 't.test', label.x = 1.4) + 
  geom_violin(alpha = .3, color = NA) + 
  scale_fill_manual(values = c('lightblue','coral')) +
  theme(legend.position = 'none') 

ggplot(, aes(x = OA_Data_df$lh_insula_MeanCurv, y = OA_WM$wm.lh.insula, color = OA_Data_df$type)) + 
  geom_point() + 
  geom_smooth(method = 'lm' ) +
  theme_minimal() + 
  sm_statCorr(corr_method = 'pearson')



PC <- subset(OA_long, region == 'posterior cingulate', select = 
               c('participant_id', 'code', 'hemi', 'region','measure','value'))

PC <- subset(PC, hemi == 'left')

PC <- PC[PC$measure %in% c("SurfArea","GrayVol","ThickAvg","MeanCurv"), ]

PC$measure[PC$measure == 'SurfArea'] <- 'Surface Area'
PC$measure[PC$measure == 'GrayVol'] <- 'Volume'
PC$measure[PC$measure == 'ThickAvg'] <- 'Cortical Thickness'
PC$measure[PC$measure == 'MeanCurv'] <- 'Mean Curvature'

PC$code[PC$code == 'control'] <- 'Healthy Control'
PC$code[PC$code == 'patient'] <- 'Osteoarthritis'

ggplot(PC, aes(x = code, y = value, fill = code)) + 
  geom_boxplot(alpha = .7, width = .3) + 
  theme_minimal() + 
  facet_wrap(~factor(measure, c("Volume","Surface Area","Cortical Thickness","Mean Curvature")), scales = 'free', ncol = 4) + 
  stat_compare_means(method = 't.test', label.x = 1.4) + 
  scale_fill_manual(values = c('lightblue','coral')) + 
  xlab(" ") + 
  ylab("Measurement value") + 
  ggtitle("A comparison with the posterior cingulate") + 
  geom_jitter(width = .1) + 
  geom_violin(alpha = .2) +
  theme(legend.position = 'bottom')
  
ggplot(, aes(x = OA_WM$wm.rh.superiorfrontal, y = OA_Data_df$rh_superiorfrontal_MeanCurv, color = OA_WM$cohort)) + 
  geom_point() + 
  geom_smooth(method = 'lm')+
  theme_minimal()

fig <- subset(OA_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv'),
              select = c('hemi','region','Cohen_d','Measurement','p_value'))

fig$Measurement[fig$Measurement == 'SurfArea'] <- 'Surface Area'
fig$Measurement[fig$Measurement == 'GrayVol'] <- 'Volume'
fig$Measurement[fig$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
fig$Measurement[fig$Measurement == 'MeanCurv'] <- 'Mean Curvature'

ggplot(fig, aes(fill = Cohen_d)) + 
  geom_brain(atlas = dk, hemi = 'left') + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.2, 1.2)) + 
  theme_void() + 
  labs(title = "Effect size of measurements by region") + 
  facet_wrap(~factor(Measurement, c('Cortical Thickness',
                                    'Surface Area','Mean Curvature','Volume')), ncol = 1) + 
  theme(legend.position = c(1.05,.8)) 


sf <- subset(OA_long, region == 'superior frontal', select = 
               c('participant_id', 'code', 'hemi', 'region','measure','value'))

sf <- sf[sf$measure %in% c("SurfArea","GrayVol","ThickAvg","MeanCurv"), ]

sf$measure[sf$measure == 'SurfArea'] <- 'Surface Area'
sf$measure[sf$measure == 'GrayVol'] <- 'Volume'
sf$measure[sf$measure == 'ThickAvg'] <- 'Cortical Thickness'
sf$measure[sf$measure == 'MeanCurv'] <- 'Mean Curvature'

sf$code[sf$code == 'control'] <- 'Healthy Control'
sf$code[sf$code == 'patient'] <- 'Osteoarthritis'

ggplot(sf, aes(x = code, y = value, fill = code)) + 
  geom_boxplot(alpha = .7, width = .3) + 
  theme_minimal() + 
  facet_wrap(~factor(measure, 
                     c("Cortical Thickness","Surface Area","Volume", "Mean Curvature")), 
             scales = 'free', ncol = 2) + 
  stat_compare_means(comparisons = list(c('Healthy Control','Osteoarthritis')),
                     method = 't.test', 
                     label.x = 1.4, 
                     label.y.npc = 'top', 
                     label = 'p.signif') + 
  scale_fill_manual(values = c('lightblue','coral')) + 
  xlab(" ") + 
  ylab("Measurement value") + 
  ggtitle("A comparison of measurements in the superior frontal gyrus") + 
  geom_jitter(width = .1) + 
  geom_violin(alpha = .2) +
  theme(legend.position = 'bottom')

###########################################################################
#sparse partial least squares
###########################################################################

OA_outcome
OA_Data

OA_legend <- factor(OA_outcome, levels = c(0,1), labels = c("HC","OA"))

OA_filtered <- OA_Data[, !grepl("NumVert|ThickStd|GausCurv|CurvInd|FoldInd", colnames(OA_Data))]

OA_scaled <- scale(OA_filtered)

OA_splsda <- splsda(OA_scaled, OA_legend, ncomp = 2, keepX = c(5,5))

plotIndiv(OA_splsda, comp = c(1,2), group = OA_legend, 
          legend = T, title = 'HC vs OA')

plotLoadings(OA_splsda, method = 'mean', contrib = 'max')

plotVar(OA_splsda)

print(selectVar(OA_splsda, comp = 1)$value)
print(selectVar(OA_splsda, comp = 2)$value)

which(abs(OA_scaled) > 4, arr.ind = T)

data_part <- OA_DK[, -(1:2)]
data_part[abs(OA_splsda) > 5] <- NA

OA_DK[,-(1:2)] <- data_part


###########################################################################
#Rerun with hedges G
###########################################################################

oatest <- OA_DK %>%
  select(ends_with(c("GrayVol","SurfArea","ThickAvg","GausCurv","MeanCurv")))

oa_outlier <- scale(oatest)

which(abs(oa_outlier) > 5, arr.ind = T)


OA_DK_Results <- lapply(colnames(OA_DK)[3:ncol(OA_DK)], function(region) {
  
  t_test <- t.test(OA_DK[[region]] ~ OA_DK$cohort)
  
  temp_df <- data.frame(
    value = OA_DK[[region]],
    group = OA_DK$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "patient"]
  
  n1 <- sum(OA_DK$cohort == "control")
  n2 <- sum(OA_DK$cohort == "patient")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(OA_DK[[region]][OA_DK$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(OA_DK[[region]][OA_DK$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(OA_DK[[region]][OA_DK$cohort == "patient"], na.rm = TRUE),
    SD_Group2 = sd(OA_DK[[region]][OA_DK$cohort == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

OA_DK_Summary_2 <- do.call(rbind, OA_DK_Results)

OA_DK_Summary_2$significant <- OA_DK_Summary_2$p_value < 0.05 & abs(OA_DK_Summary_2$Hedges_g) > 0.5

OA_DK_Summary_2_long <- OA_DK_Summary_2 %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(OA_DK_Summary_2_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

OA_longer_2 <- OA_DK_Summary_2_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

atlas_regions
my_regions <- OA_longer_2$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

OA_longer_2 <- OA_longer_2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

OA_longer_2 <- OA_longer_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

OA_cortical_table <- subset(OA_longer_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                  'GausCurv'))

write_xlsx(OA_cortical_table, "OA_Cortical.xlsx")

Figure_2 <- subset(OA_longer_2, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                 select = c('hemi','region','Hedges_g','SE_Hedges_g','CI_lower','CI_upper','Measurement','p_value'))

Figure_2$Measurement[Figure_2$Measurement == 'SurfArea'] <- 'Surface Area'
Figure_2$Measurement[Figure_2$Measurement == 'GrayVol'] <- 'Volume'
Figure_2$Measurement[Figure_2$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
Figure_2$Measurement[Figure_2$Measurement == 'MeanCurv'] <- 'Mean Curvature'
Figure_2$Measurement[Figure_2$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(Figure_2)[which(names(Figure_2) == "Hedges_g")] <- "Hedge's G"

ggplot(Figure_2, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls") + 
  facet_wrap(~factor(Measurement, c("Surface Area","Volume",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.02,.60)) 

Figure_2 <- Figure_2 %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

OA_MC <- subset(Figure_2, Measurement == 'Mean Curvature' & FDR < 0.05)

ggplot(OA_MC, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25,1.25)) + 
  theme_void() + 
  labs(title = 'Mean curvature effect size by only significant regions') + 
  theme(legend.position = 'none')
  

OA_GC <- subset(Figure_2, Measurement == 'Gaussian Curvature' & FDR < 0.05)

ggplot(OA_GC, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25, 1.25 )) + 
  theme_void() + 
  labs(title = "Gaussian curvature effect size by only significant regions") +
  theme(legend.position = 'bottom', legend.key.width = unit(1,'cm'))

OA_CT <- read.csv("R:/43_Ryan_Loke/from the lab computer/OA_Data/cortical_thickness.csv",
                   sep = ',')

OA_CT$code <- OA_Meta$type
OA_CT$sex <- OA_Meta$gender

ggplot(OA_CT, aes(x = code, y = rh_thickness)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  stat_compare_means(method = 't.test') + 
  facet_wrap(~sex)

###########################################################################
#Rerun with models adjusting for age and sex, also stratify by sex
###########################################################################


view(OA_DK)
OA_DK <- add_column(OA_DK, OA_Meta$gender, .after = 'cohort')
OA_DK <- add_column(OA_DK, OA_Meta$Age, .after = 'cohort')

colnames(OA_DK)[3] <- "age"
colnames(OA_DK)[4] <- "sex"

library(broom)

OA_DK_Results_2 <- lapply(colnames(OA_DK)[5:ncol(OA_DK)], function(region) {
  
  # Define variables
  values <- OA_DK[[region]]
  cohort <- relevel(factor(OA_DK$cohort), ref = "control")
  sex <- OA_DK$sex
  age <- OA_DK$age
  
  # Group-level descriptive stats
  n1 <- sum(cohort == "control")
  n2 <- sum(cohort == "patient")
  
  mean1 <- mean(values[cohort == "control"], na.rm = TRUE)
  sd1   <- sd(values[cohort == "control"], na.rm = TRUE)
  
  mean2 <- mean(values[cohort == "patient"], na.rm = TRUE)
  sd2   <- sd(values[cohort == "patient"], na.rm = TRUE)
  
  # Pooled SD
  sd_pooled <- sqrt(((n1 - 1)*sd1^2 + (n2 - 1)*sd2^2) / (n1 + n2 - 2))
  
  # Degrees of freedom and correction factor
  df_total <- n1 + n2 - 2
  J <- 1 - (3 / (4*df_total - 1))  # Hedges' correction factor
  
  # Function to compute Hedges' g and SE from beta
  compute_hedges <- function(beta) {
    g <- (beta / sd_pooled) * J
    se_g <- sqrt((n1 + n2) / (n1 * n2) + (g^2 / (2 * (n1 + n2))))
    return(list(g = g, se = se_g))
  }
  
  # Unadjusted model
  model1 <- lm(values ~ cohort)
  tidy1 <- tidy(model1)
  beta1 <- tidy1$estimate[tidy1$term == "cohortpatient"]
  se1   <- tidy1$std.error[tidy1$term == "cohortpatient"]
  pval1 <- tidy1$p.value[tidy1$term == "cohortpatient"]
  hedges1 <- compute_hedges(beta1)
  
  # Sex-adjusted model
  model2 <- lm(values ~ cohort + sex)
  tidy2 <- tidy(model2)
  beta2 <- tidy2$estimate[tidy2$term == "cohortpatient"]
  se2   <- tidy2$std.error[tidy2$term == "cohortpatient"]
  pval2 <- tidy2$p.value[tidy2$term == "cohortpatient"]
  hedges2 <- compute_hedges(beta2)
  
  sex_beta2 <- tidy2$estimate[tidy2$term == "sexmale"]
  sex_se2   <- tidy2$std.error[tidy2$term == "sexmale"]
  sex_pval2 <- tidy2$p.value[tidy2$term == "sexmale"]
  
  # Sex + age adjusted model
  model3 <- lm(values ~ cohort + sex + age)
  tidy3 <- tidy(model3)
  beta3 <- tidy3$estimate[tidy3$term == "cohortpatient"]
  se3   <- tidy3$std.error[tidy3$term == "cohortpatient"]
  pval3 <- tidy3$p.value[tidy3$term == "cohortpatient"]
  hedges3 <- compute_hedges(beta3)
  
  sex_beta3 <- tidy3$estimate[tidy3$term == "sexmale"]
  sex_se3   <- tidy3$std.error[tidy3$term == "sexmale"]
  sex_pval3 <- tidy3$p.value[tidy3$term == "sexmale"]
  
  age_beta3 <- tidy3$estimate[tidy3$term == "age"]
  age_se3   <- tidy3$std.error[tidy3$term == "age"]
  age_pval3 <- tidy3$p.value[tidy3$term == "age"]
  
  # Output dataframe
  data.frame(
    Region = region,
    Mean_Control = mean1,
    SD_Control = sd1,
    N_Control = n1,
    Mean_Patient = mean2,
    SD_Patient = sd2,
    N_Patient = n2,
    
    # Unadjusted model
    Beta_Unadjusted = beta1,
    SE_Unadjusted = se1,
    P_Unadjusted = pval1,
    HedgesG_Unadjusted = hedges1$g,
    SE_HedgesG_Unadjusted = hedges1$se,
    
    # Sex-adjusted model
    Beta_SexAdjusted = beta2,
    SE_SexAdjusted = se2,
    P_SexAdjusted = pval2,
    HedgesG_SexAdjusted = hedges2$g,
    SE_HedgesG_SexAdjusted = hedges2$se,
    Sex_Beta_SexAdjusted = sex_beta2,
    Sex_SE_SexAdjusted = sex_se2,
    Sex_P_SexAdjusted = sex_pval2,
    
    # Fully adjusted model (sex + age)
    Beta_SexAgeAdjusted = beta3,
    SE_SexAgeAdjusted = se3,
    P_SexAgeAdjusted = pval3,
    HedgesG_SexAgeAdjusted = hedges3$g,
    SE_HedgesG_SexAgeAdjusted = hedges3$se,
    Sex_Beta_SexAgeAdjusted = sex_beta3,
    Sex_SE_SexAgeAdjusted = sex_se3,
    Sex_P_SexAgeAdjusted = sex_pval3,
    Age_Beta_SexAgeAdjusted = age_beta3,
    Age_SE_SexAgeAdjusted = age_se3,
    Age_P_SexAgeAdjusted = age_pval3
  )
})

# Combine results
OA_DK_model_summary <- do.call(rbind, OA_DK_Results_2)

OA_DK_model_long <- OA_DK_model_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

OA_DK_model_long <- OA_DK_model_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- OA_DK_model_long$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

OA_DK_model_long <- OA_DK_model_long %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

OA_DK_model_figure <- subset(OA_DK_model_long, Measurement %in% c('SurfArea','GrayVol','MeanCurv','ThickAvg','GausCurv'))

OA_DK_model_figure$Measurement[OA_DK_model_figure$Measurement == 'SurfArea'] <- 'Surface Area'
OA_DK_model_figure$Measurement[OA_DK_model_figure$Measurement == 'GrayVol'] <- 'Volume'
OA_DK_model_figure$Measurement[OA_DK_model_figure$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
OA_DK_model_figure$Measurement[OA_DK_model_figure$Measurement == 'MeanCurv'] <- 'Mean Curvature'
OA_DK_model_figure$Measurement[OA_DK_model_figure$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

ggplot(OA_DK_model_figure, aes(fill = -HedgesG_Unadjusted)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25,1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = 'bottom') 


ggplot(OA_DK_model_figure, aes(fill = -HedgesG_SexAdjusted)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25,1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = 'bottom') 

ggplot(OA_DK_model_figure, aes(fill = -HedgesG_SexAgeAdjusted)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.25,1.25)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls") + 
  facet_wrap(~factor(Measurement, levels = c("Surface Area","Volume","Cortical Thickness",
                                             "Mean Curvature",'Gaussian Curvature')), ncol = 1) + 
  theme(legend.position = 'bottom') 

OA_beta <- subset(OA_DK_model_figure, select = c('Beta_Unadjusted','Beta_SexAdjusted',
                                                 'Beta_SexAgeAdjusted','Measurement'))
OA_beta <- OA_beta %>% pivot_longer(
  !Measurement, names_to = 'Adjustment', values_to = 'Beta'
)

ggplot(OA_beta, aes(x = Adjustment, y = Beta)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  facet_wrap(~Measurement, scales = 'free') + 
  theme_minimal()

OA_hedge <- subset(OA_DK_model_figure, select = c('HedgesG_Unadjusted','HedgesG_SexAdjusted',
                                                  'HedgesG_SexAgeAdjusted','Measurement'))

OA_hedge <- OA_hedge %>%
  pivot_longer(!Measurement, names_to = 'Adjustment', values_to = 'Hedges')

ggplot(OA_hedge, aes(x = Adjustment, y = Hedges)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  facet_wrap(~Measurement, scales = 'free')

OA_P <- subset(OA_DK_model_figure, select = c('P_Unadjusted','P_SexAdjusted',
                                              'P_SexAgeAdjusted','Measurement'))
OA_P <- OA_P %>%
  pivot_longer(!Measurement, names_to = 'Adjustment',values_to = 'P')

ggplot(OA_P, aes(x = Adjustment, y = P)) + 
  geom_boxplot(width = .4) + 
  geom_jitter(width = .1) + 
  theme_minimal() + 
  facet_wrap(~Measurement, scales = 'free')

OA_All_Pvalue <- subset(OA_DK_model_long, select = c('hemi','region','P_Unadjusted',
                                                     'P_SexAdjusted','P_SexAgeAdjusted',
                                                     'Sex_P_SexAdjusted','Sex_P_SexAgeAdjusted',
                                                     'Age_P_SexAgeAdjusted','Measurement'))

OA_All_Pvalue <- OA_All_Pvalue %>%
  group_by(Measurement) %>%
  mutate(FDR_P_Unadjusted = p.adjust(P_Unadjusted, method = 'BH')) %>%
  ungroup()

OA_All_Pvalue <- OA_All_Pvalue %>%
  group_by(Measurement) %>%
  mutate(FDR_P_SexAdjusted = p.adjust(P_SexAdjusted, method = 'BH')) %>%
  ungroup()

OA_All_Pvalue <- OA_All_Pvalue %>%
  group_by(Measurement) %>%
  mutate(FDR_P_SexAgeAdjusted = p.adjust(P_SexAgeAdjusted, method = 'BH')) %>%
  ungroup()

OA_All_Pvalue <- OA_All_Pvalue %>%
  group_by(Measurement) %>%
  mutate(FDR_Sex_P_SexAdjusted = p.adjust(Sex_P_SexAdjusted, method = 'BH')) %>%
  ungroup()

OA_All_Pvalue <- OA_All_Pvalue %>%
  group_by(Measurement) %>%
  mutate(FDR_Sex_P_SexAgeAdjusted = p.adjust(Sex_P_SexAgeAdjusted, method = 'BH')) %>%
  ungroup()

OA_All_Pvalue <- OA_All_Pvalue %>%
  group_by(Measurement) %>%
  mutate(FDR_Age_P_SexAgeAdjusted = p.adjust(Age_P_SexAgeAdjusted, method = 'BH')) %>%
  ungroup()

ggplot(OA_DK, aes(x = sex, y = rh_isthmuscingulate_GrayVol, fill = cohort))+
  geom_boxplot() + 
  theme_minimal() + 
  stat_compare_means(method = 't.test')

###########################################################################
#Rerun but stratify by sex
###########################################################################

OA_DK

OA_M <- subset(OA_DK, sex == 'male')
OA_F <- subset(OA_DK, sex == 'female')

OA_M_Results <- lapply(colnames(OA_M)[5:ncol(OA_M)], function(region) {
  
  t_test <- t.test(OA_M[[region]] ~ OA_M$cohort)
  
  temp_df <- data.frame(
    value = OA_M[[region]],
    group = OA_M$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "patient"]
  
  n1 <- sum(OA_M$cohort == "control")
  n2 <- sum(OA_M$cohort == "patient")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(OA_M[[region]][OA_M$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(OA_M[[region]][OA_M$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(OA_M[[region]][OA_M$cohort == "patient"], na.rm = TRUE),
    SD_Group2 = sd(OA_M[[region]][OA_M$cohort == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

OA_M_summary <- do.call(rbind, OA_M_Results)

OA_M_summary$significant <- OA_M_summary$p_value < 0.05 & abs(OA_M_summary$Hedges_g) > 0.5

OA_M_summary_long <- OA_M_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(OA_M_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim (-2,2)

OA_M_longer <- OA_M_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- OA_M_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

OA_M_longer <- OA_M_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

OA_M_longer <- OA_M_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

OA_M_Cortical_Table <- subset(OA_M_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                           'GausCurv'))

write_xlsx(OA_M_Cortical_Table, "OA_M_Cortical.xlsx")


Figure_M <- subset(OA_M_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                   select = c('hemi','region','Hedges_g','Measurement','p_value'))

Figure_M$Measurement[Figure_M$Measurement == 'SurfArea'] <- 'Surface Area'
Figure_M$Measurement[Figure_M$Measurement == 'GrayVol'] <- 'Volume'
Figure_M$Measurement[Figure_M$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
Figure_M$Measurement[Figure_M$Measurement == 'MeanCurv'] <- 'Mean Curvature'
Figure_M$Measurement[Figure_M$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(Figure_M)[which(names(Figure_M) == "Hedges_g")] <- "Hedge's G"

ggplot(Figure_M, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls in Males") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

Figure_M <- Figure_M %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

#############################################################################
#Female
#############################################################################

OA_F

OA_F_Results <- lapply(colnames(OA_F)[5:ncol(OA_F)], function(region) {
  
  t_test <- t.test(OA_F[[region]] ~ OA_F$cohort)
  
  temp_df <- data.frame(
    value = OA_F[[region]],
    group = OA_F$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "patient"]
  
  n1 <- sum(OA_F$cohort == "control")
  n2 <- sum(OA_F$cohort == "patient")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(OA_F[[region]][OA_F$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(OA_F[[region]][OA_F$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(OA_F[[region]][OA_F$cohort == "patient"], na.rm = TRUE),
    SD_Group2 = sd(OA_F[[region]][OA_F$cohort == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

OA_F_summary <- do.call(rbind, OA_F_Results)

OA_F_summary$significant <- OA_F_summary$p_value < 0.05 & abs(OA_F_summary$Hedges_g) > 0.5

OA_F_summary_long <- OA_F_summary %>%
  mutate(Measurement = str_extract(Region, "(?<=)[^_]+$"),
         Region = str_remove(Region, "_[^_]+$"))

ggplot(OA_F_summary_long, aes(x = Hedges_g, y = -log10(p_value))) +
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

OA_F_longer <- OA_F_summary_long %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

my_regions <- OA_F_longer$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

OA_F_longer <- OA_F_longer %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

OA_F_longer <- OA_F_longer %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

OA_F_Cortical_Table <- subset(OA_F_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv',
                                                              'GausCurv'))

write_xlsx(OA_F_Cortical_Table, "OA_F_Cortical.xlsx")


Figure_F <- subset(OA_F_longer, Measurement %in% c('SurfArea','GrayVol','ThickAvg','MeanCurv','GausCurv'), 
                   select = c('hemi','region','Hedges_g','Measurement','p_value'))

Figure_F$Measurement[Figure_F$Measurement == 'SurfArea'] <- 'Surface Area'
Figure_F$Measurement[Figure_F$Measurement == 'GrayVol'] <- 'Volume'
Figure_F$Measurement[Figure_F$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
Figure_F$Measurement[Figure_F$Measurement == 'MeanCurv'] <- 'Mean Curvature'
Figure_F$Measurement[Figure_F$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

colnames(Figure_F)[which(names(Figure_F) == "Hedges_g")] <- "Hedge's G"

ggplot(Figure_F, aes(fill = `Hedge's G`)) + 
  geom_brain(atlas = dk) + 
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1.75, 1.75)) + 
  theme_void() + 
  labs(title = "Regional Effect Sizes in OA vs Controls in Males") + 
  facet_wrap(~factor(Measurement, c("Volume","Surface Area",
                                    "Cortical Thickness","Mean Curvature", 
                                    "Gaussian Curvature")), ncol = 1) + 
  theme(legend.position = c(1.05,.60)) 

Figure_F <- Figure_F %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()


OA_subcort <- read.csv("R:/43_Ryan_Loke/Ryan_freesurfer/subcortical_volumes.csv",
                  sep = '\t')

colnames(OA_subcort)[1] <- 'subjectID'

OA_DK <- as.data.frame(OA_DK)

OA_subcort <- add_column(OA_subcort, OA_DK$subject, .before = 'Left.Lateral.Ventricle')
colnames(OA_subcort)[1] <- 'subjectID'
OA_subcort <- add_column(OA_subcort, OA_DK$cohort, .after = 'subjectID')

colnames(OA_subcort)[2] <- 'cohort'

OA_subcort$`OA_DK$subject` <- NULL

OA_subcort_results <- lapply(colnames(OA_subcort)[3:ncol(OA_subcort)], 
                                function(region) {
                                  
  t_test <- t.test(OA_subcort[[region]] ~ OA_subcort$cohort)
  
  d_result <- effsize::cohen.d(OA_subcort[[region]] ~ OA_subcort$cohort)
  d_value <- d_result$estimate
  
  n1 <- sum(OA_subcort$cohort == "control")
  n2 <- sum(OA_subcort$cohort == "patient")
  
  se_d <- sqrt((n1 + n2) / (n1 * n2) + (d_value^2) / (2 * (n1 + n2)))
  ci_lower <- d_value - 1.96 * se_d
  ci_upper <- d_value + 1.96 * se_d
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(OA_subcort[[region]][OA_subcort$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(OA_subcort[[region]][OA_subcort$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(OA_subcort[[region]][OA_subcort$cohort == "patient"], na.rm = TRUE),
    SD_Group2 = sd(OA_subcort[[region]][OA_subcort$cohort == "patient"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Cohen_d = d_value,
    SE_Cohen_d = se_d,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

OA_subcort_summary <- do.call(rbind, OA_subcort_results)

deriv_dir <- "Z:/1_Project_Data_Raw/freesurfer_data/freesurfer_OA/derivatives/"

subs <- list.dirs(deriv_dir, recursive = FALSE, full.names = TRUE)

oa_aseg <- file.path(subs, "stats","aseg.stats")

get_sub_id <- function(path) {
  m <- str_match(path, "(sub-[A-Za-z0-9]+)")
  m[, 2]
}

get_etiv <- function(file) {
  x <- readLines(file, n = 200, warn = FALSE)  # much faster than reading entire file
  line <- x[grep("EstimatedTotalIntraCranialVol", x)][1]
  if (is.na(line)) return(NA_real_)
  nums <- regmatches(line, gregexpr("[0-9]+\\.?[0-9]*", line))[[1]]
  as.numeric(nums[length(nums) - 1])
}

etiv_df <- tibble(
  subject = map_chr(oa_aseg, get_sub_id),
  aseg_path = oa_aseg,
  eTIV_mm3 = map_dbl(oa_aseg, get_etiv)
) %>%
  arrange(subject)

oa_volumes <- OA_DK %>%
  select(ends_with("GrayVol"))

etiv_df$code <- OA_DK$cohort

oavol <- cbind(etiv_df, oa_volumes)
oavol$aseg_path <- NULL

oavol_results <- lapply(colnames(oavol)[4:ncol(oavol)], function(region) {
  
  # Raw ROI volume
  value_raw <- oavol[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- oavol$eTIV_mm3
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(oavol$code)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ oavol$code)
  
  temp_df <- data.frame(
    value = value_adj,
    group = oavol$code
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "patient"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(oavol$code == "control" & !is.na(value_adj))
  n2 <- sum(oavol$code == "patient" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[oavol$code == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[oavol$code == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[oavol$code == "patient"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[oavol$code == "patient"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

oa_vol_summary <- do.call(rbind, oavol_results)




sci_dir <- "Z:/1_Project_Data_Raw/freesurfer_data/freesurfer_SCI/derivatives/"

sci_subs <- list.dirs(sci_dir, recursive = FALSE, full.names = TRUE)

sci_aseg <- file.path(sci_subs, "stats","aseg.stats")

get_sub_id <- function(path) {
  m <- str_match(path, "(sub-[A-Za-z0-9]+)")
  m[, 2]
}

get_etiv <- function(file) {
  x <- readLines(file, n = 200, warn = FALSE)  # much faster than reading entire file
  line <- x[grep("EstimatedTotalIntraCranialVol", x)][1]
  if (is.na(line)) return(NA_real_)
  nums <- regmatches(line, gregexpr("[0-9]+\\.?[0-9]*", line))[[1]]
  as.numeric(nums[length(nums) - 1])
}

icv_sci <- tibble(
  subject = map_chr(sci_aseg, get_sub_id),
  eTIV_mm3 = map_dbl(sci_aseg, get_etiv)
) %>%
  arrange(subject)

write_xlsx(icv_sci, "SCI_ICV.xlsx")



