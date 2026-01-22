####################################################################
#Make Tables
####################################################################

library(gt)
library(tidyverse)
library(finalfit)
library(gtsummary)
library(meta)

OA_Meta
FM_Metadata
clbp_demo
migraine_demo_merged

OA_table <- OA_Meta
OA_table$type[OA_table$type == 'control'] <- 'Healthy Control'
OA_table$type[OA_table$type == 'patient'] <- 'Osteoarthritis'
OA_table$gender[OA_table$gender == 'male'] <- 'Male'
OA_table$gender[OA_table$gender == 'female'] <- 'Female'

tbl1 <- OA_table %>%
  select(gender, type, Age) %>%
  tbl_summary(by = 'type',
              label = gender ~ "Sex",
              statistic = list(all_continuous() ~ "{mean} ({sd})",
              all_categorical() ~ "{n}"),
              digits = list(all_continuous() ~1)) %>%
  modify_caption("**Demographics by study**")

FM_table <- FM_Metadata

FM_table$group[FM_table$group == 'FM'] <- 'Fibromyalgia'
FM_table$group[FM_table$group == 'HC'] <- 'Healthy Control'

FM_table$group <- factor(FM_table$group, levels = c("Healthy Control","Fibromyalgia"))

tbl2 <- FM_table %>%
  select(sex, group, age, fm_years, pi, pcs, mgnftn) %>%
  tbl_summary(by = 'group',
              type = list(pi ~ "continuous"),
              label = list(sex ~ "Sex",
                           age ~ "Age",
                           fm_years ~ "Years with Fibromyalgia",
                           pi ~ "Pain intensity (NRS)",
                           pcs ~ "Pain catastrophization",
                           mgnftn ~ "Pain magnification"
                           ),
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical() ~ "{n}"),
              digits = list(all_continuous() ~1)) %>%
  bold_labels() %>%
  modify_caption("**Fibromyalgia Study Demographics**")

tbl2_2 <- FM_table %>%
  select(sex, group, age) %>%
  tbl_summary(by = 'group',
              label = list(sex ~ "Sex",
                           age ~ "Age"
                          ),
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical() ~ "{n}"),
              digits = list(all_continuous() ~1)) 

clbp_table <- demo

clbp_table$`Sex (F=1)`[clbp_table$`Sex (F=1)` == 1] <- 'Female'
clbp_table$`Sex (F=1)`[clbp_table$`Sex (F=1)` == 0] <- 'Male'

clbp_table$code[clbp_table$code == 'clbp'] <- "Chronic Back Pain"
clbp_table$code[clbp_table$code == 'control'] <- "Healthy Control"

clbp_table$code <- factor(clbp_table$code, levels = c("Healthy Control","Chronic Back Pain"))

colnames(clbp_table)[3] <- "Sex"
colnames(clbp_table)[5] <- "Duration"

tbl3 <- clbp_table %>%
  select(Sex, Age, VAS, Duration, BDI, BAI, code) %>%
  tbl_summary(by = 'code',
              label = list(VAS ~ "Visual Analogue Scale",
                           BDI ~ "Beck Depression Inventory",
                           BAI ~ "Beck Anxiety Inventory",
                           Duration ~ "Duration (Years)"),
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical () ~ "{n}"),
              digits = list(all_continuous() ~ 1)) %>%
  bold_labels() %>%
  modify_caption("**Chronic Back Pain Study Demographics**")

tbl3_2 <- clbp_table %>%
  select(Sex, Age, code) %>%
  tbl_summary(by = 'code',
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical () ~ "{n}"),
              digits = list(all_continuous() ~ 1))

tbl3_3 <- clbp2_demo_site1 %>%
  select(gender, Age, type) %>%
  tbl_summary(by = 'type',
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical () ~ "{n}"),
              digits = list(all_continuous() ~ 1))

tbl3_4 <- clbp2_demo_site2 %>%
  select(gender, Age, type) %>%
  tbl_summary(by = 'type',
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical () ~ "{n}"),
              digits = list(all_continuous() ~ 1))

migraine_table <- migraine_demo_merged

migraine_table$sex[migraine_table$sex == 1] <- 'Male'
migraine_table$sex[migraine_table$sex == 2] <- 'Female'
colnames(migraine_table)[11] <- "Age"
colnames(migraine_table)[12] <- "Sex"

migraine_table$meanpain[migraine_table$meanpain == '.'] <- 0 
migraine_table$pcs_total[migraine_table$pcs_total == '.'] <- 0
migraine_table$pcs_migraine_total[migraine_table$pcs_migraine_total == '.'] <- 0

migraine_table$code[migraine_table$code == 'healthy control'] <- 'Healthy Control'
migraine_table$code[migraine_table$code == 'migraine'] <- 'Migraine'

tbl4 <- migraine_table %>%
  select(code, Sex, Age, meanpain, pcs_total, pcs_migraine_total) %>%
  tbl_summary(by = 'code',
              type = list(meanpain ~ "continuous",
                          pcs_total ~"continuous",
                          pcs_migraine_total ~ "continuous"),
              label = list(meanpain ~ "Average headache pain",
                           pcs_total ~ "Total pain catastrophization",
                           pcs_migraine_total ~ "Pain catastrophization of migraine"),
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical () ~ "{n}"),
              digits = list(all_continuous() ~ 1),
              missing = 'no') %>%
  bold_labels() %>%
  modify_caption("**Migraine Study Demographics**")

tbl4_2 <- migraine_table %>%
  select(code, Sex, Age) %>%
  tbl_summary(by = 'code',
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical () ~ "{n}"),
              digits = list(all_continuous() ~ 1),
              missing = 'no') 

ptn_table <- ptn_demo

ptn_table$sex[ptn_table$sex == 1] <- 'Male'
ptn_table$sex[ptn_table$sex == 0] <- 'Female'

tbl5_2 <- ptn_table %>%
  select(group, age, sex) %>%
  tbl_summary(by = 'group',
              statistic = list(all_continuous() ~ "{mean} ({sd})",
                               all_categorical() ~ "{n}"),
              digits = list(all_continuous() ~ 1))

ptn_table %>%
  group_by(group, ptn_table$sex) %>%
  summarise(
    Mean_age = mean(age),
    SD_Age = sd(age),
    N= n()
  )

clbp2_demo_site1 %>%
  group_by(type, gender) %>%
  summarise(
    Mean_age = mean(Age),
    SD_Age = sd(Age),
    N= n()
  )

clbp2_demo_site2 %>%
  group_by(type, gender) %>%
  summarise(
    Mean_age = mean(Age),
    SD_Age = sd(Age),
    N= n()
  )

#0 is FM, 1 is HC
fm2_demo %>%
  group_by(gp) %>%
  summarise(
    Mean_age = mean(`1_age`),
    SD_age = sd(`1_age`),
    N = n()
  )

#sex 1 = male 2 = female
migraine_demo_merged %>%
  group_by(code, sex) %>%
  summarise(
    Mean_age = mean(age_at_screening),
    SD_age = sd(age_at_screening),
    N = n()
  )

ptn_demo %>%
  group_by(group, sex) %>%
  summarise(
    Mean_age = mean(age),
    SD_age = sd(age),
    N = n()
  )

stacked_table <- tbl_stack(
  tbls = list(tbl1, tbl2_2, tbl3_2, tbl4_2),
  group_header = c("Osteoarthritis","Fibromyalgia",
                   "Chronic Back Pain","Migraine")
)

gt_tbl <- stacked_table %>%
  as_gt() %>%
  tab_style(
    style = cell_text(weight = 'bold'),
    locations = cells_row_groups()
  )

gt_tbl


#################################################################
#Combine rawdata frames for shiny app
#################################################################

OA_DK
FM
fm2_dk
clbp_dk_updated
clbp2_s1_dk
clbp2_s2_dk
migraine_dk
ptn_dk

oatemp <- OA_DK
oatemp$study <- 'OA'
oatemp$cohort[oatemp$cohort == 'patient'] <- 'chronic pain'


fmtemp <- FM
fmtemp <- add_column(fmtemp, FM_Metadata$sex, .after = 'cohort' )
fmtemp <- add_column(fmtemp, FM_Metadata$age, .after = 'cohort')
colnames(fmtemp)[3] <- 'age'
fmtemp$sex <- 'female'
fmtemp$cohort[fmtemp$cohort == 'HC'] <- 'control'
fmtemp$cohort[fmtemp$cohort == 'FM'] <- 'chronic pain'
fmtemp$study <- 'FM1'

fm2temp <- fm2_dk
fm2temp <- add_column(fm2temp, sex = 'female', .after = 'code')
colnames(fm2temp)[2] <- 'cohort'
fm2temp <- add_column(fm2temp, fm2_demo$`1_age`, .after ='cohort')
colnames(fm2temp)[3] <- 'age'
fm2temp$cohort[fm2temp$cohort == 'HC'] <- 'control'
fm2temp$cohort[fm2temp$cohort == 'FM'] <- 'chronic pain'
fm2temp$study <- 'FM2'

clbp_dk_updated
clbptemp <- clbp_dk_updated
clbptemp <- clbptemp[,-c(4:8)]
clbptemp <- clbptemp[,c(1,4,2,3,5:ncol(clbptemp))]

colnames(clbptemp)[2] <- 'cohort'
colnames(clbptemp)[4] <- 'sex'
colnames(clbptemp)[3] <- 'age'
clbptemp$cohort[clbptemp$cohort == 'clbp'] <- 'chronic pain'
#F = 1
clbptemp$sex[clbptemp$sex == 1] <- 'female'
clbptemp$sex[clbptemp$sex == 0] <- 'male'
clbptemp$study <- 'CLBP1'
clbptemp

#subject, cohort, sex
clbptemp_s1 <- clbp_temp
colnames(clbptemp_s1)[1] <- 'subject'
colnames(clbptemp_s1)[2] <- 'cohort'
colnames(clbptemp_s1)[3] <- 'sex'
clbptemp_s1$cohort[clbptemp_s1$cohort == 'cbp'] <- 'chronic pain'
clbptemp_s1$study <- 'CLBP_S1'
clbptemp_s1 <- add_column(clbptemp_s1, clbp2_demo_site1$Age, .after = 'cohort')
colnames(clbptemp_s1)[3] <- 'age'

clbptemp_s2 <- clbp_temp2

colnames(clbptemp_s2)[1] <- 'subject'
colnames(clbptemp_s2)[2] <- 'cohort'
colnames(clbptemp_s2)[3] <- 'sex'
clbptemp_s2$cohort[clbptemp_s2$cohort == 'cbp'] <- 'chronic pain'
clbptemp_s2 <- add_column(clbptemp_s2, clbp2_demo_site2$Age, .after = 'cohort')
clbptemp_s2$study <- 'CLBP_S2'
colnames(clbptemp_s2)[3] <- 'age'


mtemp <- migraine
colnames(mtemp)[2] <- 'cohort'
mtemp$cohort[mtemp$cohort == 'migraine'] <- 'chronic pain'
mtemp$cohort[mtemp$cohort == 'healthy control'] <- 'control'
mtemp$study <- 'migraine'
mtemp <- add_column(mtemp, migraine_demo_merged$age_at_screening, .after = 'cohort')
colnames(mtemp)[3] <- 'age'


ptntemp <- ptn
colnames(ptntemp)[2] <- 'cohort'
ptntemp$cohort[ptntemp$cohort == 'patient'] <- 'chronic pain'
ptntemp$cohort[ptntemp$cohort == 'HC'] <- 'control'
ptntemp$study <- 'PTN'

colnames(ptntemp)[3] <- 'sex'

ptntemp <- ptntemp %>%
  relocate(age.x, .after = cohort)

colnames(ptntemp)[3] <- 'age'

rawdata2 <- rbind(oatemp, fmtemp, fm2temp, clbptemp,clbptemp_s1, clbptemp_s2,
                 mtemp, ptntemp)


rawdata <- rawdata %>%
  pivot_longer(cols = !c(subject, cohort, sex, study),
               names_to = c('hemi','region','measurement'),
               names_sep = "_",
               values_to = 'value'
               )

rawdata2 <- rawdata2 %>%
  pivot_longer(cols = !c(subject, cohort, sex, age, study),
               names_to = c('hemi','region','measurement'),
               names_sep = "_",
               values_to = 'value'
  )

rawdata <- rawdata %>%
  filter(measurement %in% target_measures)

rawdata2 <- rawdata2 %>%
  filter(measurement %in% target_measures)

rawdata2$hemi[rawdata2$hemi == 'rh'] <- 'right'
rawdata2$hemi[rawdata2$hemi == 'lh'] <- 'left'

rawdata2$measurement[rawdata2$measurement == 'SurfArea'] <- 'Surface Area'
rawdata2$measurement[rawdata2$measurement == 'GrayVol'] <- 'Volume'
rawdata2$measurement[rawdata2$measurement == 'ThickAvg'] <- 'Cortical Thickness'
rawdata2$measurement[rawdata2$measurement == 'MeanCurv'] <- 'Mean Curvature'
rawdata2$measurement[rawdata2$measurement == 'GausCurv'] <- 'Gaussian Curvature'

my_regions <- rawdata2$region %>% str_to_lower()
missing <- setdiff(my_regions, atlas_regions)
missing

match_table <- sapply(missing, function(region) {
  distances <- stringdist(region, atlas_regions, method = 'jw')
  atlas_regions[which.min(distances)]
})

recode_vec <- setNames(match_table, missing)

rawdata2 <- rawdata2 %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recode_vec),
                         recode_vec[region], region))

library(qs)

qs::qsave(rawdata, "rawdata.qs", preset = 'high')

rawdata2 <- rawdata[-c(1)]

saveRDS(rawdata2, file = 'rawdata.rds', compress = "xz")

rawdata

write_xlsx(rawdata2, "chronic_pain_raw_data2.xlsx")

###################################################################
#subjectid, lh, rh, code, sex
###################################################################

OA_CT
head(OA_CT)
OA_CT$code[OA_CT$code == 'patient'] <- 'chronic pain'
oacttemp <- OA_CT
oacttemp$study <- 'OA'

fmcttemp <- FM_ACT
fmcttemp <- fmcttemp[,1:5]
colnames(fmcttemp)[4] <- 'code'
fmcttemp$study <- 'FM'
fmcttemp$sex[fmcttemp$sex == 'Female'] <- 'female'
fmcttemp$code[fmcttemp$code == 'FM'] <- 'chronic pain'
fmcttemp$code[fmcttemp$code == 'HC'] <- 'control'

fm2cttemp <- fm2_ct
fm2cttemp$sex <- 'female'
fm2cttemp$study <- 'FM2'
fm2cttemp$code[fm2cttemp$code == 'FM'] <- 'chronic pain'
fm2cttemp$code[fm2cttemp$code == 'HC'] <- 'control'

clbpcttemp <- clbp_ct
clbpcttemp <- clbpcttemp[,c(1,3,9,10,11)]
clbpcttemp <- clbpcttemp[,c(1,4,5,3,2)]
#Sex F = 1
colnames(clbpcttemp)[5] <- 'sex'
clbpcttemp$sex[clbpcttemp$sex == 1] <- 'female'
clbpcttemp$sex[clbpcttemp$sex == 0] <- 'male'
clbpcttemp$code[clbpcttemp$code == 'clbp'] <- 'chronic pain'
clbpcttemp$study <- 'CLBP1'

clbps1_cttemp <- clbp2_s1_ct
clbps1_cttemp$sex <- clbp2_demo_site1$gender
colnames(clbps1_cttemp)[1] <- 'code'
clbps1_cttemp$code[clbps1_cttemp$code == 'cbp'] <- 'chronic pain'
clbps1_cttemp$study <- 'CLBP_S1'

clbps1_cttemp <- clbps1_cttemp[,c(4,2,3,1,5,6)]

clbps2_cttemp <- clbp2_s2_ct
clbps2_cttemp$sex <- clbp2_demo_site2$gender
colnames(clbps2_cttemp)[1] <- 'code'
clbps2_cttemp$code[clbps2_cttemp$code == 'cbp'] <- 'chronic pain'
clbps2_cttemp$study <- 'CLBP_S2'
clbps2_cttemp <- clbps2_cttemp[,c(4,2,3,1,5,6)]
 
mcttemp <- migraine_ct
mcttemp$sex <- migraine_demo_merged$sex
colnames(mcttemp)[5]
#1 = M, 2 = F
mcttemp$sex[mcttemp$sex == 1] <- 'male'
mcttemp$sex[mcttemp$sex == 2] <- 'female'
mcttemp$code[mcttemp$code == 'migraine'] <- 'chronic pain'
mcttemp$code[mcttemp$code == 'healthy control'] <- 'control'
mcttemp$study <- 'migraine'

ptncttemp <- ptn_ct
ptncttemp$sex <- ptn$sex
ptncttemp$code[ptncttemp$code == 'HC'] <- 'control'
ptncttemp$code[ptncttemp$code == 'patient'] <- 'chronic pain'
ptncttemp$study <- 'PTN'

raw_ct <- rbind(oacttemp, fmcttemp, fm2cttemp, clbpcttemp,
                clbps1_cttemp, clbps2_cttemp,mcttemp, ptncttemp)

raw_ct <- raw_ct %>%
  pivot_longer(cols = c(lh_thickness, rh_thickness),
               names_to = c('hemi','metric'),
               names_sep = "_",
               values_to = 'thickness'
  )

raw_ct$hemi[raw_ct$hemi == 'lh'] <- 'left'
raw_ct$hemi[raw_ct$hemi == 'rh'] <- 'right'

df <- mydata[ -c(1,3:4) ]

raw_ct <- raw_ct[-c(6)] 

raw_ct$study[raw_ct$study == 'FM'] <- 'FM1'

saveRDS(raw_ct, file = 'raw_ct.rds')

###########################################################################
#ICV
###########################################################################

#subjectid, icv, sex, study, cohort

oaicv_temp <- read.csv("R:/43_Ryan_Loke/Ryan_freesurfer/icv_data.csv",
                    sep = ',',
                    row.names = NULL)

oaicv_temp$X <- NULL

oaicv_temp$sex <- oacttemp$sex
oaicv_temp$study <- oacttemp$study
oaicv_temp$cohort <- oacttemp$code

fmicv_temp <- FM_ICV
fmicv_temp <- fmicv_temp[,c(1,2,4,3)]
fmicv_temp$study <- 'FM1'
colnames(fmicv_temp)[4] <- 'cohort'
fmicv_temp$cohort[fmicv_temp$cohort == 'FM'] <- 'chronic pain'
fmicv_temp$cohort[fmicv_temp$cohort == 'HC'] <- 'control'
fmicv_temp$sex[fmicv_temp$sex == 'Female'] <- 'female'
fmicv_temp <- fmicv_temp[,c(1,2,3,5,4)]

fm2icv_temp <- fm2_icv
fm2icv_temp$sex <- fm2cttemp$sex
fm2icv_temp$study <- fm2cttemp$study
colnames(fm2icv_temp)[3] <- 'cohort'
fm2icv_temp$cohort[fm2icv_temp$cohort == 'FM'] <- 'chronic pain'
fm2icv_temp$cohort[fm2icv_temp$cohort == 'HC'] <- 'control'
fm2icv_temp <- fm2icv_temp[,c(1,2,4,5,3)]

clbpicv_temp <- clbp_icv
clbpicv_temp <- clbpicv_temp[,c(1,10,3,9)]
clbpicv_temp$study <- 'CLBP1'
#F = 1
colnames(clbpicv_temp)[4] <- 'cohort'
clbpicv_temp$cohort[clbpicv_temp$cohort == 'clbp'] <- 'chronic pain'
colnames(clbpicv_temp)[3] <- 'sex'
clbpicv_temp$sex[clbpicv_temp$sex == 1] <- 'female'
clbpicv_temp$sex[clbpicv_temp$sex == 0] <- 'male'
clbpicv_temp <- clbpicv_temp[,c(1,2,3,5,4)]

clbps1icv_temp <- clbp2_s1_icv
clbps1icv_temp$study <- 'CLBP_S1'
clbps1icv_temp$sex <- clbps1_cttemp$sex
clbps1icv_temp <- clbps1icv_temp[,c(3,2,5,4,1)]
colnames(clbps1icv_temp)[1] <- 'SubjectID'
clbps1icv_temp$cohort[clbps1icv_temp$cohort == 'cbp'] <- 'chronic pain'

clbps2icv_temp <- clbp2_s2_icv
clbps2icv_temp$study <- 'CLBP_S2'
clbps2icv_temp$sex <- clbps2_cttemp$sex
colnames(clbps2icv_temp)[3] <- 'SubjectID'
clbps2icv_temp$cohort[clbps2icv_temp$cohort == 'cbp'] <- 'chronic pain'
clbps2icv_temp <- clbps2icv_temp[,c(3,2,5,4,1)]

migraineicv_temp <- migraine_icv
identical(migraineicv_temp$SubjectID, mcttemp$subjectid)
migraineicv_temp$sex <- mcttemp$sex
migraineicv_temp$study <- 'migraine'
colnames(migraineicv_temp)[3] <- 'cohort'
migraineicv_temp$cohort[migraineicv_temp$cohort == 'migraine'] <- 'chronic pain'
migraineicv_temp$cohort[migraineicv_temp$cohort == 'healthy control'] <- 'control'
migraineicv_temp <- migraineicv_temp[,c(1,2,4,5,3)]

ptnicv_temp <- ptn_icv
identical(ptnicv_temp$SubjectID, ptncttemp$subjectid)
ptnicv_temp$sex <- ptncttemp$sex
ptnicv_temp$study <- 'PTN'
colnames(ptnicv_temp)[3] <- 'cohort'
ptnicv_temp$cohort[ptnicv_temp$cohort == 'HC'] <- 'control'
ptnicv_temp$cohort[ptnicv_temp$cohort == 'patient'] <- 'chronic pain'
ptnicv_temp <- ptnicv_temp[,c(1,2,4,5,3)]

raw_icv <- rbind(oaicv_temp, fmicv_temp, fm2icv_temp, clbpicv_temp,
                 clbps1icv_temp, clbps2icv_temp, migraineicv_temp,
                 ptnicv_temp)

saveRDS(raw_icv, file = 'raw_icv.rds')

#################################################################
#subcortical volumes 
#################################################################
library(stringr)

data('aseg')
subcort_regions <- aseg$data$region

OA_subcort$sex <- OA_CT$sex

#Set up functions and misc
clean_region <- function(x) {
  x %>%
    str_to_lower() %>%
    str_replace_all("\\.", "") %>%
    str_replace_all("_", "") %>%
    str_replace_all(" ", "") %>%
    str_trim()
}

clean_subcort_regions <- clean_region(subcort_regions) %>% unique()


#transform dataframe
oa_long <- OA_subcort %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_oa <- oa_long %>%
  filter(region_clean %in% clean_subcort_regions)

# Optional: add "pretty name" from subcort_regions
region_lookup <- tibble(
  pretty_name = subcort_regions,
  region_clean = clean_region(subcort_regions)
) %>% distinct()

# Final merged dataset
filtered_oa <- filtered_oa %>%
  left_join(region_lookup, by = "region_clean")

filtered_oa$study <- 'OA'
filtered_oa$cohort[filtered_oa$cohort == 'patient'] <- 'chronic pain'

fptnsub_temp <- FM_Subcort

fptnsub_temp <- fptnsub_temp[,-c(4:15)]
colnames(fptnsub_temp)[1] <- 'subjectID'
colnames(fptnsub_temp)[2] <- 'cohort'
fptnsub_temp$sex <- 'female'
fptnsub_temp$cohort[fptnsub_temp$cohort == 'FM'] <- 'chronic pain'
fptnsub_temp$cohort[fptnsub_temp$cohort == 'HC'] <- 'control'

fm_long <- fptnsub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_fm <- fm_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_fm <- filtered_fm %>%
  left_join(region_lookup, by = "region_clean")

filtered_fm$study <- 'FM1'

fm2_sub

colnames(fm2_sub)[1] <- 'subjectID'
colnames(fm2_sub)[2] <- 'cohort'
fm2_sub$sex <- 'female'

fm2sub_temp <- fm2_sub

fm2sub_temp$cohort[fm2sub_temp$cohort == 'FM'] <- 'chronic pain'
fm2sub_temp$cohort[fm2sub_temp$cohort == 'HC'] <- 'control'

fm2_long <- fm2sub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_fm2 <- fm2_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_fm2 <- filtered_fm2 %>%
  left_join(region_lookup, by = "region_clean")

filtered_fm2$study <- 'FM2'

clbpsub_temp <- clbp_sub
clbpsub_temp <- clbpsub_temp[,-c(2,4:8)]

#F = 1

colnames(clbpsub_temp)[2] <- 'sex'
colnames(clbpsub_temp)[1] <- 'subjectID'
colnames(clbpsub_temp)[3] <- 'cohort'
clbpsub_temp$cohort[clbpsub_temp$cohort == 'clbp'] <- 'chronic pain'
clbpsub_temp$sex[clbpsub_temp$sex == 1] <- 'female'
clbpsub_temp$sex[clbpsub_temp$sex == 0] <- 'male'

clbpsub_long <- clbpsub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_clbp <- clbpsub_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_clbp <- filtered_clbp %>%
  left_join(region_lookup, by = "region_clean")

filtered_clbp$study <- 'CLBP1'

clbps1sub_temp <- clbp2_s1_sub
colnames(clbps1sub_temp)[1] <- 'subjectID'

clbps1sub_temp$cohort[clbps1sub_temp$cohort == 'cbp'] <- 'chronic pain'
clbps1sub_temp$sex <- clbps1_cttemp$sex

clbps1sub_long <- clbps1sub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_clbps1 <- clbps1sub_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_clbps1 <- filtered_clbps1 %>%
  left_join(region_lookup, by = "region_clean")

filtered_clbps1$study <- 'CLBP_S1'

clbps2sub_temp <- clbp2_s2_sub
colnames(clbps2sub_temp)[1] <- 'subjectID'

clbps2sub_temp$cohort[clbps2sub_temp$cohort == 'cbp'] <- 'chronic pain'
clbps2sub_temp$sex <- clbps2_cttemp$sex

clbps2sub_long <- clbps2sub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_clbps2 <- clbps2sub_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_clbps2 <- filtered_clbps2 %>%
  left_join(region_lookup, by = "region_clean")

filtered_clbps2$study <- 'CLBP_S2'

ptnsub_temp <- migraine_sub
colnames(ptnsub_temp)[2] <- 'cohort'
ptnsub_temp$sex <- mcttemp$sex
ptnsub_temp$cohort[ptnsub_temp$cohort == 'migraine'] <- 'chronic pain'
ptnsub_temp$cohort[ptnsub_temp$cohort == 'healthy control'] <- 'control'

ptnsub_long <- ptnsub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_m <- msub_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_m <- filtered_m %>%
  left_join(region_lookup, by = "region_clean")

filtered_m$study <- 'migraine'

ptnsub_temp <- ptn_sub

colnames(ptnsub_temp)[1] <- 'subjectID'
colnames(ptnsub_temp)[2] <- 'cohort'
identical(ptnsub_temp$subjectID, ptncttemp$subjectid)

ptnsub_temp$sex <- ptncttemp$sex

ptnsub_temp$cohort[ptnsub_temp$cohort == 'HC'] <- 'control'
ptnsub_temp$cohort[ptnsub_temp$cohort == 'patient'] <- 'chronic pain'


ptnsub_long <- ptnsub_temp %>%
  pivot_longer(
    cols = -c(subjectID, cohort, sex),
    names_to = "region",
    values_to = "value"
  ) %>%
  mutate(
    # Extract hemisphere from prefix
    hemisphere = case_when(
      str_detect(region, regex("^left\\.", ignore_case = TRUE)) ~ "left",
      str_detect(region, regex("^right\\.", ignore_case = TRUE)) ~ "right",
      TRUE ~ NA_character_
    ),
    # Remove hemisphere prefix
    region_base = str_remove(region, regex("^left\\.|^right\\.", ignore_case = TRUE)),
    # Clean region for matching
    region_clean = clean_region(region_base)
  )

# Filter to only subcortical regions
filtered_ptn <- ptnsub_long %>%
  filter(region_clean %in% clean_subcort_regions)


# Final merged dataset
filtered_ptn <- filtered_ptn %>%
  left_join(region_lookup, by = "region_clean")

filtered_ptn$study <- 'PTN'

raw_sub <- rbind(filtered_oa, filtered_fm, filtered_fm2, filtered_clbp,
                 filtered_clbps1, filtered_clbps2, filtered_m, filtered_ptn)

raw_sub$pretty_name[raw_sub$pretty_name == 'Thalamus Proper'] <- 'thalamus proper'
raw_sub$pretty_name[raw_sub$pretty_name == '4th Ventricle'] <- '4th ventricle'
raw_sub$pretty_name[raw_sub$pretty_name == '3rd Ventricle'] <- '3rd ventricle'
raw_sub$pretty_name[raw_sub$pretty_name == 'accumbens area'] <- 'accumbens'
raw_sub$pretty_name[raw_sub$pretty_name == 'inflatvent'] <- 'inferior lateral ventricle'

saveRDS(raw_sub, file = 'raw_sub.rds')



####################################################################
#Rerun because need to include thalamus and 3rd 4th ventricle 
####################################################################


data('aseg')
subcort_regions <- aseg$data$region

# Manual name correction table (key fix!)
region_name_corrections <- tibble(
  pretty_name = c("Thalamus Proper", "3rd Ventricle", "4th Ventricle"),
  region_clean = clean_region(c("Thalamus", "x3rdventricle", "x4thventricle"))
)

# Set up functions and misc
clean_region <- function(x) {
  x %>%
    str_to_lower() %>%
    str_replace_all("\\.", "") %>%
    str_replace_all("_", "") %>%
    str_replace_all(" ", "") %>%
    str_trim()
}

###############################################################################

#ADD ACCUMBENS AND INFLATVENT AND REDO CAN UNDO IF NEEDED

###############################################################################

subcort_regions <- c(subcort_regions, 'accumbens area')
subcort_regions <- c(subcort_regions, 'inflatvent')

clean_subcort_regions <- clean_region(subcort_regions) %>% unique()

# Optional: add "pretty name" from subcort_regions and add manual corrections
region_lookup <- tibble(
  pretty_name = subcort_regions,
  region_clean = clean_region(subcort_regions)
) %>%
  bind_rows(region_name_corrections) %>%
  distinct()

# For example:
filtered_oa <- oa_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_oa$study <- 'OA'
filtered_oa$cohort[filtered_oa$cohort == 'patient'] <- 'chronic pain'

# Repeat same filter update for all datasets
filtered_fm <- fm_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_fm$study <- 'FM1'

filtered_fm2 <- fm2_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_fm2$study <- 'FM2'

filtered_clbp <- clbpsub_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_clbp$study <- 'CLBP1'

filtered_clbps1 <- clbps1sub_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_clbps1$study <- 'CLBP_S1'

filtered_clbps2 <- clbps2sub_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_clbps2$study <- 'CLBP_S2'

filtered_m <- msub_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_m$study <- 'migraine'

filtered_ptn <- ptnsub_long %>%
  filter(region_clean %in% region_lookup$region_clean) %>%
  left_join(region_lookup, by = "region_clean")
filtered_ptn$study <- 'PTN'

# Final merge
raw_sub <- rbind(
  filtered_oa, filtered_fm, filtered_fm2, filtered_clbp,
  filtered_clbps1, filtered_clbps2, filtered_m, filtered_ptn
)

saveRDS(raw_sub, file = 'raw_sub.rds')

#########################################################################
#rerun some analyses here, just cus it's filtered already
#########################################################################


oasub_wide <- filtered_oa %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

fm1sub_wide <- filtered_fm %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

fm2sub_wide <- filtered_fm2 %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

clbpsub_wide <- filtered_clbp %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

clbpsubs1_wide <- filtered_clbps1 %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

clbpsubs2_wide <- filtered_clbps2 %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

msub_wide <- filtered_m %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

ptnsub_wide <- filtered_ptn %>%
  select(subjectID, cohort, sex, region, value) %>%
  pivot_wider(
    names_from = region,
    values_from = value
  )

colnames(oasub_wide)

######################################################################

# NOW ADD ICV AND REDOOOOOOOOOOOOOOOOOOOOOOOOOOOOOO

######################################################################


identical(oasub_wide$subjectID, etiv_df$subject)

oasub_wide <- cbind(
  oasub_wide[, 1, drop = FALSE],
  etiv_df[, 3, drop = FALSE],
  oasub_wide[, -1, drop = FALSE]
)

identical(fm1sub_wide$subjectID, fmicv$SubjectID)

fm1sub_wide <- cbind(
  fm1sub_wide[, 1, drop = FALSE],
  fmicv[, 2, drop = FALSE],
  fm1sub_wide[, -1, drop = FALSE]
)

identical(fm2sub_wide$subjectID, fm2_icv$SubjectID)

fm2sub_wide <- cbind(
  fm2sub_wide[, 1, drop = FALSE],
  fm2_icv[, 2, drop = FALSE],
  fm2sub_wide[, -1, drop = FALSE]
)

identical(clbpsub_wide$subjectID, clbp_icv$SubjectID)

clbpsub_wide <- cbind(
  clbpsub_wide[, 1, drop = FALSE],
  clbp_icv[, 10, drop = FALSE],
  clbpsub_wide[, -1, drop = FALSE]
)

identical(clbpsubs1_wide$subjectID, clbps1icv_temp$SubjectID)

clbpsubs1_wide <- cbind(
  clbpsubs1_wide[, 1, drop = FALSE],
  clbps1icv_temp[, 2, drop = FALSE],
  clbpsubs1_wide[, -1, drop = FALSE]
)

identical(clbpsubs2_wide$subjectID, clbps2icv_temp$SubjectID)

clbpsubs2_wide <- cbind(
  clbpsubs2_wide[, 1, drop = FALSE],
  clbps2icv_temp[, 2, drop = FALSE],
  clbpsubs2_wide[, -1, drop = FALSE]
)

identical(msub_wide$subjectID, migraineicv_temp$SubjectID)

msub_wide <- cbind(
  msub_wide[, 1, drop = FALSE],
  migraineicv_temp[, 2, drop = FALSE],
  msub_wide[, -1, drop = FALSE]
)

identical(ptnsub_wide$subjectID, ptnicv_temp$SubjectID)

ptnsub_wide <- cbind(
  ptnsub_wide[, 1, drop = FALSE],
  ptnicv_temp[, 2, drop = FALSE],
  ptnsub_wide[, -1, drop = FALSE]
)

oasub_results <- lapply(colnames(oasub_wide)[5:ncol(oasub_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- oasub_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- oasub_wide$eTIV_mm3
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(oasub_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ oasub_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = oasub_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(oasub_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(oasub_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[oasub_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[oasub_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[oasub_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[oasub_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

oasub_summary <- do.call(rbind, oasub_results)

oasub_summary_2$significant <- oasub_summary_2$p_value < 0.05 & abs(oasub_summary_2$Hedges_g) > 0.5

ggplot(oasub_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top")

oasub_summary_2 <- oasub_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(oasub_summary_2, "OA_Subcort.xlsx")

fm2sub_results <- lapply(colnames(fm2sub_wide)[5:ncol(fm2sub_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- fm2sub_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- fm2sub_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(fm2sub_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ fm2sub_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = fm2sub_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(fm2sub_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(fm2sub_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[fm2sub_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[fm2sub_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[fm2sub_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[fm2sub_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

fm2sub_summary <- do.call(rbind, fm2sub_results)

fm1sub_summary_2$significant <- fm1sub_summary_2$p_value < 0.05 & abs(fm1sub_summary_2$Hedges_g) > 0.5

ggplot(fm1sub_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

fm1sub_summary_2 <- fm1sub_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(fm1sub_summary_2, "FM1_Subcort.xlsx")

fm1sub_results <- lapply(colnames(fm1sub_wide)[5:ncol(fm1sub_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- fm1sub_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- fm1sub_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(fm1sub_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ fm1sub_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = fm1sub_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(fm1sub_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(fm1sub_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[fm1sub_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[fm1sub_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[fm1sub_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[fm1sub_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

fm1sub_summary <- do.call(rbind, fm1sub_results)

fm2sub_summary_2$significant <- fm2sub_summary_2$p_value < 0.05 & abs(fm2sub_summary_2$Hedges_g) > 0.5

ggplot(fm2sub_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

fm2sub_summary_2 <- fm2sub_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(fm2sub_summary_2, "FM2_Subcort.xlsx")

clbpsub_results <- lapply(colnames(clbpsub_wide)[5:ncol(clbpsub_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- clbpsub_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- clbpsub_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(clbpsub_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ clbpsub_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = clbpsub_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(clbpsub_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(clbpsub_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[clbpsub_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[clbpsub_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[clbpsub_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[clbpsub_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

clbpsub_summary <- do.call(rbind, clbpsub_results)

clbpsub_summary_2$significant <- clbpsub_summary_2$p_value < 0.05 & abs(clbpsub_summary_2$Hedges_g) > 0.5

ggplot(clbpsub_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

clbpsub_summary_2 <- clbpsub_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsub_summary_2, "CLBP1_Subcort.xlsx")


clbpsubs2_results <- lapply(colnames(clbpsubs2_wide)[5:ncol(clbpsubs2_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- clbpsubs2_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- clbpsubs2_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(clbpsubs2_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ clbpsubs2_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = clbpsubs2_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(clbpsubs2_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(clbpsubs2_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[clbpsubs2_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[clbpsubs2_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[clbpsubs2_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[clbpsubs2_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

clbpsubs2_summary <- do.call(rbind, clbpsubs2_results)

clbpsubs1_summary_2$significant <- clbpsubs1_summary_2$p_value < 0.05 & abs(clbpsubs1_summary_2$Hedges_g) > 0.5

ggplot(clbpsubs1_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

clbpsubs1_summary_2 <- clbpsubs1_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsubs1_summary_2, "CLBP2_S1_Subcort.xlsx")

clbpsubs1_results <- lapply(colnames(clbpsubs1_wide)[5:ncol(clbpsubs1_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- clbpsubs1_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- clbpsubs1_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(clbpsubs1_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ clbpsubs1_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = clbpsubs1_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(clbpsubs1_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(clbpsubs1_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[clbpsubs1_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[clbpsubs1_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[clbpsubs1_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[clbpsubs1_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

clbpsubs1_summary <- do.call(rbind, clbpsubs1_results)

clbpsubs2_summary_2$significant <- clbpsubs2_summary_2$p_value < 0.05 & abs(clbpsubs2_summary_2$Hedges_g) > 0.5

ggplot(clbpsubs2_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

clbpsubs2_summary_2 <- clbpsubs2_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsubs2_summary_2, "CLBP2_S2_Subcort.xlsx")

msub_results <- lapply(colnames(msub_wide)[5:ncol(msub_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- msub_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- msub_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(msub_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ msub_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = msub_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(msub_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(msub_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[msub_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[msub_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[msub_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[msub_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

msub_summary <- do.call(rbind, msub_results)

ptnsub_summary_2$significant <- ptnsub_summary_2$p_value < 0.05 & abs(ptnsub_summary_2$Hedges_g) > 0.5

ggplot(ptnsub_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

ptnsub_summary_2 <- ptnsub_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(ptnsub_summary_2, "PTN_Subcort.xlsx")

ptnsub_results <- lapply(colnames(ptnsub_wide)[5:ncol(ptnsub_wide)], function(region) {
  
  # Raw ROI volume
  value_raw <- ptnsub_wide[[region]]
  
  # ICV vector (change to ptn_vol$ICV if that's your column)
  icv_vec <- ptnsub_wide$ICV
  
  # Residualize ROI volume by ICV within-study
  ok <- is.finite(value_raw) & is.finite(icv_vec) & !is.na(ptnsub_wide$cohort)
  value_adj <- rep(NA_real_, length(value_raw))
  value_adj[ok] <- resid(lm(value_raw[ok] ~ icv_vec[ok]))
  
  # Group comparison on ICV-adjusted values
  t_test <- t.test(value_adj ~ ptnsub_wide$cohort)
  
  temp_df <- data.frame(
    value = value_adj,
    group = ptnsub_wide$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  # Ns used in this region (post-NA, post-residualization)
  n1 <- sum(ptnsub_wide$cohort == "control" & !is.na(value_adj))
  n2 <- sum(ptnsub_wide$cohort == "chronic pain" & !is.na(value_adj))
  
  # SE and CI (your existing approach)
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(value_adj[ptnsub_wide$cohort == "control"], na.rm = TRUE),
    SD_Group1   = sd(value_adj[ptnsub_wide$cohort == "control"], na.rm = TRUE),
    N_Group1    = n1,
    Mean_Group2 = mean(value_adj[ptnsub_wide$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2   = sd(value_adj[ptnsub_wide$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2    = n2,
    t_statistic = unname(t_test$statistic),
    Hedges_g    = g_value,
    SE_Hedges_g = se_g,
    CI_lower    = ci_lower,
    CI_upper    = ci_upper
  )
})

ptnsub_summary <- do.call(rbind, ptnsub_results)

msub_summary_2$significant <- msub_summary_2$p_value < 0.05 & abs(msub_summary_2$Hedges_g) > 0.5

ggplot(msub_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

msub_summary_2 <- msub_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(msub_summary_2, "Migraine_Subcort.xlsx")

oasub_summary_2
fm1sub_summary_2
fm2sub_summary_2
clbpsub_summary_2
clbpsubs1_summary_2
clbpsubs2_summary_2
msub_summary_2
ptnsub_summary_2

oasub_summary
fm1sub_summary
fm2sub_summary
clbpsub_summary
clbpsubs1_summary
clbpsubs2_summary
msub_summary
ptnsub_summary

oasub_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = oasub_summary
)

fm1sub_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = fm1sub_summary
)

fm2sub_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = fm2sub_summary
)

clbpsub_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = clbpsub_summary
)

clbpsubs1_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = clbpsubs1_summary
)

clbpsubs2_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = clbpsubs2_summary
)

msub_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = msub_summary
)

ptnsub_escalc <- escalc(
  measure = 'SMDH',
  m1i = Mean_Group1,
  sd1i = SD_Group1,
  n1i = N_Group1,
  m2i = Mean_Group2,
  sd2i = SD_Group2,
  n2i = N_Group2,
  data = ptnsub_summary
)

meta_sub_462 <- rbind(oasub_escalc, fm1sub_escalc, fm2sub_escalc,
                      clbpsub_escalc, clbpsubs1_escalc, clbpsubs2_escalc,
                      msub_escalc, ptnsub_escalc)

meta_sub_results_462 <- do.call(rbind, lapply(split(meta_sub_462, list(meta_sub_462$Region)), 
                                            
function(dfm){
  if(nrow(dfm) >= 2) {
    res <- rma(yi = dfm$yi, vi = dfm$vi, method = 'REML')
    pred <- predict(res)  
    
    data.frame(
      Region = dfm$Region[1],
      k = res$k,
      Estimate = res$b,
      SE = res$se,
      zval = res$zval,
      pval = res$pval,
      CI_lb = res$ci.lb,
      CI_ub = res$ci.ub,
      PI_lb = pred$pi.lb,
      PI_ub = pred$pi.ub,
      I2 = res$I2,
      Q = res$QE,
      pval_Q = res$QEp,
      t2 = res$tau2
    )
  } else {
    NULL
  }
}))

meta_sub_results_462 <- meta_sub_results_462 %>%
  mutate(FDR = p.adjust(pval, method = 'BH'))

meta_sub_results_462$Region_clean <- meta_sub_results_462$Region

meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Lateral.Ventricle'] <- 'Right Lateral Ventricle'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Lateral.Ventricle'] <- 'Left Lateral Ventricle'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Pallidum'] <- 'Left Pallidum'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Pallidum'] <- 'Right Pallidum'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Cerebellum.White.Matter'] <- 'Left Cerebellum White Matter'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Cerebellum.White.Matter'] <- 'Right Cerebellum White Matter'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'X3rd.Ventricle'] <- '3rd Ventricle'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'CC_Anterior'] <- 'CC Anterior'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'X4th.Ventricle'] <- '4th Ventricle'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'CC_Mid_Anterior'] <- 'CC Mid Anterior'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Caudate'] <- 'Left Caudate'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Caudate'] <- 'Right Caudate'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'CC_Posterior'] <- 'CC Posterior'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'CC_Mid_Posterior'] <- 'CC Mid Posterior'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'CC_Central'] <- 'CC Central'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.VentralDC'] <- 'Left Ventral Diencephalon'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.VentralDC'] <- 'Right Ventral Diencephalon'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Brain.Stem'] <- 'Brain Stem'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Putamen'] <- 'Left Putamen'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Putamen'] <- 'Right Putamen'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Thalamus'] <- 'Right Thalamus'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Thalamus'] <- 'Left Thalamus'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Hippocampus'] <- 'Left Hippocampus'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Hippocampus'] <- 'Right Hippocampus'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Cerebellum.Cortex'] <- 'Right Cerebellum Cortex'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Cerebellum.Cortex'] <- 'Left Cerebellum Cortex'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Amygdala'] <- 'Left Amygdala'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Amygdala'] <- 'Right Amygdala'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Accumbens.area'] <- 'Left Accumbens'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Accumbens.area'] <- 'Right Accumbens'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Right.Inf.Lat.Vent'] <- 'Right Inferior Lateral Ventricle'
meta_sub_results_462$Region_clean[meta_sub_results_462$Region_clean == 'Left.Inf.Lat.Vent'] <- 'Left Inferior Lateral Ventricle'

meta_sub_results_462 <- meta_sub_results_462 %>%
  mutate(Region_clean = fct_reorder(Region_clean, Estimate, .desc = TRUE))

sub_graph_unadjusted <- ggplot(meta_sub_results_462, aes(y = Region_clean, x = -Estimate)) +
  geom_errorbarh(aes(xmin = -PI_ub, xmax = -PI_lb), color = "gray70", height = 0.4, size = 1) +
  geom_errorbarh(aes(xmin = -CI_ub, xmax = -CI_lb), color = "black", height = 0.2, size = 0.8) +
  geom_point(aes(color = FDR < 0.05), size = 2) +
  geom_vline(xintercept = 0, linetype = "twodash") +
  scale_color_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "black")) +
  labs(
    title = "Forest Plot of Effect Sizes with Prediction Intervals",
    x = "Hedges' g", y = "Region",
    color = "FDR < 0.05"
  ) +
  theme_bw(base_size = 24) +
  theme(
    strip.text = element_text(face = "bold", size = 24),
    axis.text.y = element_text(size = 24),
    legend.position = "bottom"
  )
sub_graph_unadjusted

ggsave("sub_meta_unadjusted.png", plot = sub_graph_unadjusted, dpi = 500, width = 9, height = 12, units = 'in', bg = 'white')




########################################################################
#stratify by sex and redo
########################################################################

oasub_wide
fm1sub_wide
fm2sub_wide
clbpsub_wide
clbpsubs1_wide
clbpsubs2_wide
msub_wide
ptnsub_wide

oasub_m <- filter(oasub_wide, sex == 'male')
oasub_f <- filter(oasub_wide, sex == 'female')

clbpsub_m <- filter(clbpsub_wide, sex == 'male')
clbpsub_f <- filter(clbpsub_wide, sex == 'female')

clbpsubs1_m <- filter(clbpsubs1_wide, sex == 'male')
clbpsubs1_f <- filter(clbpsubs1_wide, sex == 'female')

clbpsubs2_m <- filter(clbpsubs2_wide, sex == 'male')
clbpsubs2_f <- filter(clbpsubs2_wide, sex == 'female')

msub_m <- filter(msub_wide, sex == 'male')
msub_f <- filter(msub_wide, sex == 'female')

ptnsub_m <- filter(ptnsub_wide, sex == 'male')
ptnsub_f <- filter(ptnsub_wide, sex == 'female')

#########################################################################
#Analyze
#########################################################################

oasub_m_results_2 <- lapply(colnames(oasub_m)[4:ncol(oasub_m)], 
                          function(region) {
                            
  t_test <- t.test(oasub_m[[region]] ~ oasub_m$cohort)
  
  temp_df <- data.frame(
    value = oasub_m[[region]],
    group = oasub_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(oasub_m$cohort == "control")
  n2 <- sum(oasub_m$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(oasub_m[[region]][oasub_m$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(oasub_m[[region]][oasub_m$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(oasub_m[[region]][oasub_m$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(oasub_m[[region]][oasub_m$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

oasub_m_summary_2 <- do.call(rbind, oasub_m_results_2)

oasub_m_summary_2$significant <- oasub_m_summary_2$p_value < 0.05 & abs(oasub_m_summary_2$Hedges_g) > 0.5

ggplot(oasub_m_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

oasub_m_summary_2 <- oasub_m_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(oasub_m_summary_2, "oa_m_subcort.xlsx")


oasub_f_results_2 <- lapply(colnames(oasub_f)[4:ncol(oasub_f)], 
                            function(region) {
                              
  t_test <- t.test(oasub_f[[region]] ~ oasub_f$cohort)
  
  temp_df <- data.frame(
    value = oasub_f[[region]],
    group = oasub_f$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(oasub_f$cohort == "control")
  n2 <- sum(oasub_f$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(oasub_f[[region]][oasub_f$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(oasub_f[[region]][oasub_f$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(oasub_f[[region]][oasub_f$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(oasub_f[[region]][oasub_f$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

oasub_f_summary_2 <- do.call(rbind, oasub_f_results_2)

oasub_f_summary_2$significant <- oasub_f_summary_2$p_value < 0.05 & abs(oasub_f_summary_2$Hedges_g) > 0.5

ggplot(oasub_f_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  xlim(-2,2)

oasub_f_summary_2 <- oasub_f_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(oasub_f_summary_2, "oa_f_subcort.xlsx")

#################################################################

clbpsub_m_results_2 <- lapply(colnames(clbpsub_m)[4:ncol(clbpsub_m)], 
                            function(region) {
                              
  t_test <- t.test(clbpsub_m[[region]] ~ clbpsub_m$cohort)
  
  temp_df <- data.frame(
    value = clbpsub_m[[region]],
    group = clbpsub_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(clbpsub_m$cohort == "control")
  n2 <- sum(clbpsub_m$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbpsub_m[[region]][clbpsub_m$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbpsub_m[[region]][clbpsub_m$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbpsub_m[[region]][clbpsub_m$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(clbpsub_m[[region]][clbpsub_m$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbpsub_m_summary_2 <- do.call(rbind, clbpsub_m_results_2)

clbpsub_m_summary_2$significant <- clbpsub_m_summary_2$p_value < 0.05 & abs(clbpsub_m_summary_2$Hedges_g) > 0.5

ggplot(clbpsub_m_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

clbpsub_m_summary_2 <- clbpsub_m_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsub_m_summary_2, "clbp_m_subcort.xlsx")

clbpsub_f_results_2 <- lapply(colnames(clbpsub_f)[4:ncol(clbpsub_f)], 
                              function(region) {
                                
  t_test <- t.test(clbpsub_f[[region]] ~ clbpsub_f$cohort)
  
  temp_df <- data.frame(
    value = clbpsub_f[[region]],
    group = clbpsub_f$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(clbpsub_f$cohort == "control")
  n2 <- sum(clbpsub_f$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbpsub_f[[region]][clbpsub_f$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbpsub_f[[region]][clbpsub_f$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbpsub_f[[region]][clbpsub_f$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(clbpsub_f[[region]][clbpsub_f$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbpsub_f_summary_2 <- do.call(rbind, clbpsub_f_results_2)

clbpsub_f_summary_2$significant <- clbpsub_f_summary_2$p_value < 0.05 & abs(clbpsub_f_summary_2$Hedges_g) > 0.5

ggplot(clbpsub_f_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

clbpsub_f_summary_2 <- clbpsub_f_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsub_f_summary_2, "clbp_f_subcort.xlsx")

#######################################################################

clbpsubs1_m_results_2 <- lapply(colnames(clbpsubs1_m)[4:ncol(clbpsubs1_m)], 
                              function(region) {
                                
  t_test <- t.test(clbpsubs1_m[[region]] ~ clbpsubs1_m$cohort)
  
  temp_df <- data.frame(
    value = clbpsubs1_m[[region]],
    group = clbpsubs1_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(clbpsubs1_m$cohort == "control")
  n2 <- sum(clbpsubs1_m$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbpsubs1_m[[region]][clbpsubs1_m$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbpsubs1_m[[region]][clbpsubs1_m$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbpsubs1_m[[region]][clbpsubs1_m$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(clbpsubs1_m[[region]][clbpsubs1_m$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbpsubs1_m_summary_2 <- do.call(rbind, clbpsubs1_m_results_2)

clbpsubs1_m_summary_2$significant <- clbpsubs1_m_summary_2$p_value < 0.05 & abs(clbpsubs1_m_summary_2$Hedges_g) > 0.5

ggplot(clbpsubs1_m_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

clbpsubs1_m_summary_2 <- clbpsubs1_m_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsubs1_m_summary_2, "clbp_s1_m_subcort.xlsx")

clbpsubs1_f_results_2 <- lapply(colnames(clbpsubs1_f)[4:ncol(clbpsubs1_f)], 
                                function(region) {
                                  
  t_test <- t.test(clbpsubs1_f[[region]] ~ clbpsubs1_f$cohort)
  
  temp_df <- data.frame(
    value = clbpsubs1_f[[region]],
    group = clbpsubs1_f$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(clbpsubs1_f$cohort == "control")
  n2 <- sum(clbpsubs1_f$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbpsubs1_f[[region]][clbpsubs1_f$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbpsubs1_f[[region]][clbpsubs1_f$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbpsubs1_f[[region]][clbpsubs1_f$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(clbpsubs1_f[[region]][clbpsubs1_f$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbpsubs1_f_summary_2 <- do.call(rbind, clbpsubs1_f_results_2)

clbpsubs1_f_summary_2$significant <- clbpsubs1_f_summary_2$p_value < 0.05 & abs(clbpsubs1_f_summary_2$Hedges_g) > 0.5

ggplot(clbpsubs1_f_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

clbpsubs1_f_summary_2 <- clbpsubs1_f_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsubs1_f_summary_2, "clbp_s1_f_subcort.xlsx")

###########################################################site2 

clbpsubs2_m_results_2 <- lapply(colnames(clbpsubs2_m)[4:ncol(clbpsubs2_m)], 
                                function(region) {
                                  
  t_test <- t.test(clbpsubs2_m[[region]] ~ clbpsubs2_m$cohort)
  
  temp_df <- data.frame(
    value = clbpsubs2_m[[region]],
    group = clbpsubs2_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(clbpsubs2_m$cohort == "control")
  n2 <- sum(clbpsubs2_m$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbpsubs2_m[[region]][clbpsubs2_m$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbpsubs2_m[[region]][clbpsubs2_m$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbpsubs2_m[[region]][clbpsubs2_m$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(clbpsubs2_m[[region]][clbpsubs2_m$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbpsubs2_m_summary_2 <- do.call(rbind, clbpsubs2_m_results_2)

clbpsubs2_m_summary_2$significant <- clbpsubs2_m_summary_2$p_value < 0.05 & abs(clbpsubs2_m_summary_2$Hedges_g) > 0.5

ggplot(clbpsubs2_m_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

clbpsubs2_m_summary_2 <- clbpsubs2_m_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsubs2_m_summary_2, "clbp_s2_m_subcort.xlsx")


clbpsubs2_f_results_2 <- lapply(colnames(clbpsubs2_f)[4:ncol(clbpsubs2_f)], 
                                function(region) {
                                  
  t_test <- t.test(clbpsubs2_f[[region]] ~ clbpsubs2_f$cohort)
  
  temp_df <- data.frame(
    value = clbpsubs2_f[[region]],
    group = clbpsubs2_f$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(clbpsubs2_f$cohort == "control")
  n2 <- sum(clbpsubs2_f$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(clbpsubs2_f[[region]][clbpsubs2_f$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(clbpsubs2_f[[region]][clbpsubs2_f$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(clbpsubs2_f[[region]][clbpsubs2_f$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(clbpsubs2_f[[region]][clbpsubs2_f$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

clbpsubs2_f_summary_2 <- do.call(rbind, clbpsubs2_f_results_2)

clbpsubs2_f_summary_2$significant <- clbpsubs2_f_summary_2$p_value < 0.05 & abs(clbpsubs2_f_summary_2$Hedges_g) > 0.5

ggplot(clbpsubs2_f_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

clbpsubs2_f_summary_2 <- clbpsubs2_f_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(clbpsubs2_f_summary_2, "clbp_s2_f_subcort.xlsx")

#######################################################################

msub_m_results_2 <- lapply(colnames(msub_m)[4:ncol(msub_m)], 
                                function(region) {
                                  
  t_test <- t.test(msub_m[[region]] ~ msub_m$cohort)
  
  temp_df <- data.frame(
    value = msub_m[[region]],
    group = msub_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(msub_m$cohort == "control")
  n2 <- sum(msub_m$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
    Region = region,
    p_value = t_test$p.value,
    Mean_Group1 = mean(msub_m[[region]][msub_m$cohort == "control"], na.rm = TRUE),
    SD_Group1 = sd(msub_m[[region]][msub_m$cohort == "control"], na.rm = TRUE),
    N_Group1 = n1,
    Mean_Group2 = mean(msub_m[[region]][msub_m$cohort == "chronic pain"], na.rm = TRUE),
    SD_Group2 = sd(msub_m[[region]][msub_m$cohort == "chronic pain"], na.rm = TRUE),
    N_Group2 = n2,
    t_statistic = t_test$statistic,
    Hedges_g = g_value,
    SE_Hedges_g = se_g,
    CI_lower = ci_lower,
    CI_upper = ci_upper
  )
})

msub_m_summary_2 <- do.call(rbind, msub_m_results_2)

msub_m_summary_2$significant <- msub_m_summary_2$p_value < 0.05 & abs(msub_m_summary_2$Hedges_g) > 0.5

ggplot(msub_m_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

msub_m_summary_2 <- msub_m_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(msub_m_summary_2, "migraine_m_subcort.xlsx")


msub_f_results_2 <- lapply(colnames(msub_f)[4:ncol(msub_f)], 
                           function(region) {
                             
   t_test <- t.test(msub_f[[region]] ~ msub_f$cohort)
   
   temp_df <- data.frame(
     value = msub_f[[region]],
     group = msub_f$cohort
   )
   
   g_result <- hedg_g(value ~ group, data = temp_df)
   g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
   
   n1 <- sum(msub_f$cohort == "control")
   n2 <- sum(msub_f$cohort == "chronic pain")
   
   se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
   ci_lower <- g_value - 1.96 * se_g
   ci_upper <- g_value + 1.96 * se_g
   
   data.frame(
     Region = region,
     p_value = t_test$p.value,
     Mean_Group1 = mean(msub_f[[region]][msub_f$cohort == "control"], na.rm = TRUE),
     SD_Group1 = sd(msub_f[[region]][msub_f$cohort == "control"], na.rm = TRUE),
     N_Group1 = n1,
     Mean_Group2 = mean(msub_f[[region]][msub_f$cohort == "chronic pain"], na.rm = TRUE),
     SD_Group2 = sd(msub_f[[region]][msub_f$cohort == "chronic pain"], na.rm = TRUE),
     N_Group2 = n2,
     t_statistic = t_test$statistic,
     Hedges_g = g_value,
     SE_Hedges_g = se_g,
     CI_lower = ci_lower,
     CI_upper = ci_upper
   )
 })

msub_f_summary_2 <- do.call(rbind, msub_f_results_2)

msub_f_summary_2$significant <- msub_f_summary_2$p_value < 0.05 & abs(msub_f_summary_2$Hedges_g) > 0.5


ggplot(msub_f_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

msub_f_summary_2 <- msub_f_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(msub_f_summary_2, "migraine_f_subcort.xlsx")

#########################################################################

ptnsub_m_results_2 <- lapply(colnames(ptnsub_m)[4:ncol(ptnsub_m)], 
                           function(region) {
                             
  t_test <- t.test(ptnsub_m[[region]] ~ ptnsub_m$cohort)
  
  temp_df <- data.frame(
   value = ptnsub_m[[region]],
   group = ptnsub_m$cohort
  )
  
  g_result <- hedg_g(value ~ group, data = temp_df)
  g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
  
  n1 <- sum(ptnsub_m$cohort == "control")
  n2 <- sum(ptnsub_m$cohort == "chronic pain")
  
  se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
  ci_lower <- g_value - 1.96 * se_g
  ci_upper <- g_value + 1.96 * se_g
  
  data.frame(
   Region = region,
   p_value = t_test$p.value,
   Mean_Group1 = mean(ptnsub_m[[region]][ptnsub_m$cohort == "control"], na.rm = TRUE),
   SD_Group1 = sd(ptnsub_m[[region]][ptnsub_m$cohort == "control"], na.rm = TRUE),
   N_Group1 = n1,
   Mean_Group2 = mean(ptnsub_m[[region]][ptnsub_m$cohort == "chronic pain"], na.rm = TRUE),
   SD_Group2 = sd(ptnsub_m[[region]][ptnsub_m$cohort == "chronic pain"], na.rm = TRUE),
   N_Group2 = n2,
   t_statistic = t_test$statistic,
   Hedges_g = g_value,
   SE_Hedges_g = se_g,
   CI_lower = ci_lower,
   CI_upper = ci_upper
  )
})

ptnsub_m_summary_2 <- do.call(rbind, ptnsub_m_results_2)

ptnsub_m_summary_2$significant <- ptnsub_m_summary_2$p_value < 0.05 & abs(ptnsub_m_summary_2$Hedges_g) > 0.5

ggplot(ptnsub_m_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

ptnsub_m_summary_2 <- ptnsub_m_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(ptnsub_m_summary_2, "ptn_m_subcort.xlsx")

ptnsub_f_results_2 <- lapply(colnames(ptnsub_f)[4:ncol(ptnsub_f)], 
                             function(region) {
                               
   t_test <- t.test(ptnsub_f[[region]] ~ ptnsub_f$cohort)
   
   temp_df <- data.frame(
     value = ptnsub_f[[region]],
     group = ptnsub_f$cohort
   )
   
   g_result <- hedg_g(value ~ group, data = temp_df)
   g_value <- g_result$hedg_g[g_result$group_ref == "control" & g_result$group_foc == "chronic pain"]
   
   n1 <- sum(ptnsub_f$cohort == "control")
   n2 <- sum(ptnsub_f$cohort == "chronic pain")
   
   se_g <- sqrt((n1 + n2) / (n1 * n2) + (g_value^2) / (2 * (n1 + n2)))
   ci_lower <- g_value - 1.96 * se_g
   ci_upper <- g_value + 1.96 * se_g
   
   data.frame(
     Region = region,
     p_value = t_test$p.value,
     Mean_Group1 = mean(ptnsub_f[[region]][ptnsub_f$cohort == "control"], na.rm = TRUE),
     SD_Group1 = sd(ptnsub_f[[region]][ptnsub_f$cohort == "control"], na.rm = TRUE),
     N_Group1 = n1,
     Mean_Group2 = mean(ptnsub_f[[region]][ptnsub_f$cohort == "chronic pain"], na.rm = TRUE),
     SD_Group2 = sd(ptnsub_f[[region]][ptnsub_f$cohort == "chronic pain"], na.rm = TRUE),
     N_Group2 = n2,
     t_statistic = t_test$statistic,
     Hedges_g = g_value,
     SE_Hedges_g = se_g,
     CI_lower = ci_lower,
     CI_upper = ci_upper
   )
 })

ptnsub_f_summary_2 <- do.call(rbind, ptnsub_f_results_2)

ptnsub_f_summary_2$significant <- ptnsub_f_summary_2$p_value < 0.05 & abs(ptnsub_f_summary_2$Hedges_g) > 0.5

ggplot(ptnsub_f_summary_2, aes(x = Hedges_g, y = -log10(p_value))) +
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
  theme(legend.position = "top") + xlim(-2,2)

ptnsub_f_summary_2 <- ptnsub_f_summary_2 %>%
  mutate(FDR = p.adjust(p_value, method = 'BH'))

write_xlsx(ptnsub_f_summary_2, "ptn_f_subcort.xlsx")

#Compile for RShiny

ptn_figure_2
migraine_figure_2
clbp_figure_2
clbp2_s1_figure
clbp2_s2_figure
fmfigure_2
fm2_figure

ptn_figure_2$study <- 'PTN'
migraine_figure_2$study <- 'migraine'
clbp_figure_2$study <- 'CLBP1'
clbp2_s1_figure$study <- 'CLBP_S1'
clbp2_s2_figure$study <- 'CLBP_S2'
fmfigure_2$study <- 'FM1'
fm2_figure$study <- 'FM2'
Figure_2$study <- 'OA'

colnames(migraine_figure_2)[which(names(migraine_figure_2) == "Hegde's G")] <- "Hedge's G"
colnames(clbp_figure_2)[which(names(clbp_figure_2) == "Hegde's G")] <- "Hedge's G"


study_level <- rbind(ptn_figure_2, migraine_figure_2, clbp_figure_2,
                     clbp2_s1_figure, clbp2_s2_figure, 
                     fmfigure_2, fm2_figure, Figure_2)


study_level$sig_outline <- ifelse(study_level$FDR < 0.05, "sig", "ns")

study_flipper <- data.frame(hemi = study_level$hemi, region = study_level$region,
                            Hedges_g = -study_level$`Hedge's G`, SE_Hedges_g = study_level$SE_Hedges_g,
                            CI_lower = -study_level$CI_upper, CI_upper = -study_level$CI_lower,
                            Measurement = study_level$Measurement, p_value = study_level$p_value,
                            FDR = study_level$FDR, study = study_level$study, sig_outline = study_level$sig_outline)
colnames(study_flipper)[3] <- "Hedge's G"


saveRDS(study_flipper, file = 'study_level.rds')

###########################################################################
#Separate by sex
###########################################################################

male_cortical <- meta_df_m_2
female_cortical <- meta_df_f_2

female_cortical$sex <- 'female'

male_cortical <- male_cortical %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

female_cortical <- female_cortical %>%
  group_by(Measurement) %>%
  mutate(FDR = p.adjust(p_value, method = 'BH')) %>%
  ungroup()

m_cortical <- male_cortical[c("Region","Measurement","Hedges_g","SE_Hedges_g","CI_lower","CI_upper","FDR","study","sex")]
f_cortical <- female_cortical[c("Region","Measurement","Hedges_g","SE_Hedges_g","CI_lower","CI_upper","FDR","study","sex")]


m_cortical <- m_cortical %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- m_cortical$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

m_cortical <- m_cortical %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))


f_cortical <- f_cortical %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- f_cortical$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

f_cortical <- f_cortical %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))


sex_cortical <- rbind(m_cortical, f_cortical)

sex_cortical$Measurement[sex_cortical$Measurement == 'SurfArea'] <- 'Surface Area'
sex_cortical$Measurement[sex_cortical$Measurement == 'GrayVol'] <- 'Volume'
sex_cortical$Measurement[sex_cortical$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
sex_cortical$Measurement[sex_cortical$Measurement == 'MeanCurv'] <- 'Mean Curvature'
sex_cortical$Measurement[sex_cortical$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

sex_cortical$study[sex_cortical$study == 'oa'] <- 'OA'
sex_cortical$study[sex_cortical$study == 'clbp'] <- 'CLBP1'
sex_cortical$study[sex_cortical$study == 'ptn'] <- 'PTN'
sex_cortical$study[sex_cortical$study == 'cbp2_s1'] <- 'CLBP_S1'
sex_cortical$study[sex_cortical$study == 'cbp2_s2'] <- 'CLBP_S2'
sex_cortical$study[sex_cortical$study == 'FM'] <- 'FM1'

sex_cortical$sig_outline <- ifelse(sex_cortical$FDR < 0.05, "sig", "ns")

colnames(sex_cortical)[which(names(sex_cortical) == "Hedges_g")] <- "Hedge's G"

sex_cortical_flipped <- data.frame(hemi = sex_cortical$hemi, region = sex_cortical$region,
                                   Measurement = sex_cortical$Measurement, `Hedge's G` = -sex_cortical$`Hedge's G`,
                                   SE_Hedges_g = sex_cortical$SE_Hedges_g, CI_lower = -sex_cortical$CI_upper,
                                   CI_upper = -sex_cortical$CI_lower, FDR = sex_cortical$FDR, study = sex_cortical$study,
                                   sex = sex_cortical$sex, sig_outline = sex_cortical$sig_outline)

colnames(sex_cortical_flipped)[4] <- "Hedge's G"

saveRDS(sex_cortical_flipped, file = 'sex_cortical.rds')

#######################################################################
#Meta visual stuff
#######################################################################

shinymeta <- m5v

shinymeta <- shinymeta %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'Left', rh = 'Right'))

regions <- shinymeta$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

shinymeta <- shinymeta %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

write_xlsx(shinymeta, "Cortical_meta_results.xlsx")

metasubset <- shinymeta[c("hemi","region","Measurement","SE","Estimate","FDR","CI_lb","CI_ub",
                          "PI_lb","PI_ub")]

ggplot(metasubset, aes(y = region, x = Estimate)) +
  geom_errorbarh(aes(xmin = PI_lb, xmax = PI_ub), color = "gray70", height = 0.3, size = 2) +
  geom_errorbarh(aes(xmin = CI_lb, xmax = CI_ub), color = "black", height = 0.2, size = 2) +
  geom_point(aes(color = FDR < 0.05), size = 4) +
  geom_vline(xintercept = 0, linetype = "twodash") +
  scale_color_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "black")) +
  scale_y_discrete(labels = function(x) gsub("__.+", "", x)) +  # clean label if needed
  labs(
    title = "Forest Plot of Effect Sizes with Prediction Intervals",
    x = "Hedges' g", y = "Region",
    color = "FDR < 0.05"
  ) +
  ggplot2::theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "bottom"
  ) + 
  facet_wrap(~hemi * Measurement, ncol = 10) +
  tidytext::scale_y_reordered(position = 'right')

meta_df_4

gc_long
mc_long
gm_long
ct_long
sa_long

mastermeta <- rbind(gc_long, mc_long, gm_long, ct_long, sa_long)

mastermeta <- mastermeta[c("hemi","region","Measurement","SE","Estimate","FDR","CI_lb","CI_ub",
                          "PI_lb","PI_ub")]

ggplot(mastermeta, aes(y = region, x = Estimate)) +
  geom_errorbarh(aes(xmin = PI_lb, xmax = PI_ub), color = "gray70", height = 0.3, size = 2) +
  geom_errorbarh(aes(xmin = CI_lb, xmax = CI_ub), color = "black", height = 0.2, size = 2) +
  geom_point(aes(color = FDR < 0.05), size = 4) +
  geom_vline(xintercept = 0, linetype = "twodash") +
  scale_color_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "black")) +
  scale_y_discrete(labels = function(x) gsub("__.+", "", x)) +  # clean label if needed
  labs(
    title = "Forest Plot of Effect Sizes with Prediction Intervals",
    x = "Hedges' g", y = "Region",
    color = "FDR < 0.05"
  ) +
  ggplot2::theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "bottom"
  ) + 
  facet_grid(hemi ~ Measurement, scales = 'free_y') +
  tidytext::scale_y_reordered(position = 'right')

mastermeta$Measurement[mastermeta$Measurement == 'Gray Matter Volume'] <- 'Volume'
mastermeta$Measurement[mastermeta$Measurement == 'Average Thickness'] <- 'Cortical Thickness'

#Use mastermeta to make the summary forest plots

norm_region <- function(x) {
  x <- as.character(x)
  x <- gsub("’", "'", x)                              # curly -> straight apostrophe
  # remove any trailing Left/Right suffix preceded by __, _ or spaces (case-insensitive)
  x <- gsub("(?i)(?:__|_|\\s)+(left|right)$", "", x, perl = TRUE)
  x <- gsub("_+", " ", x)                             # underscores -> spaces
  x <- gsub("\\s+", " ", x)                           # squeeze spaces
  trimws(x)
}

norm_hemi <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    startsWith(x, "l") ~ "Left",
    startsWith(x, "r") ~ "Right",
    TRUE               ~ tools::toTitleCase(x)
  )
}


mastermeta_n <- mastermeta %>%
  mutate(
    hemi_n   = norm_hemi(hemi),
    region_n = norm_region(region),
    Measurement = trimws(as.character(Measurement))
  )

mastermeta_n

mastermeta_flipped <- data.frame(hemi = mastermeta_n$hemi, region = mastermeta_n$region,
                                 Measurement = mastermeta_n$Measurement, SE = mastermeta_n$SE,
                                 Estimate = -mastermeta_n$Estimate, FDR = mastermeta_n$FDR, 
                                 CI_lb = -mastermeta_n$CI_ub, CI_ub = -mastermeta_n$CI_lb, 
                                 PI_lb = -mastermeta_n$PI_ub, PI_ub = -mastermeta_n$PI_lb,
                                 hemi_n = mastermeta_n$hemi_n, region_n = mastermeta_n$region_n)

saveRDS(mastermeta_flipped, file = 'mastermeta_n.rds')

#Need hedges, SE for forest plot
#Use meta_df_4 -> subset for individual level forest plots

meta_df_4

metameta <- meta_df_4[c("Region","Hedges_g","SE_Hedges_g","CI_lower","CI_upper","study","Measurement")]

metameta <- metameta %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'left', rh = 'right'))

regions <- metameta$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

metameta <- metameta %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

metameta$study[metameta$study == 'FM'] <- 'FM1'
metameta$study[metameta$study == 'CLBP'] <- 'CLBP1'
metameta$study[metameta$study == 'CLBP2_S1'] <- 'CLBP_S1'
metameta$study[metameta$study == 'CLBP2_S2'] <- 'CLBP_S2'

metameta$hemi[metameta$hemi == 'left'] <- 'Left'
metameta$hemi[metameta$hemi == 'right'] <- 'Right'

metameta$Measurement[metameta$Measurement == 'SurfArea'] <- 'Surface Area'
metameta$Measurement[metameta$Measurement == 'GrayVol'] <- 'Volume'
metameta$Measurement[metameta$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
metameta$Measurement[metameta$Measurement == 'MeanCurv'] <- 'Mean Curvature'
metameta$Measurement[metameta$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

saveRDS(metameta, file = 'metameta.rds')


metameta_n <- metameta %>%
  mutate(
    hemi_n   = norm_hemi(hemi),
    region_n = norm_region(region),
    Measurement = trimws(as.character(Measurement))
  )

metameta_n$study[metameta_n$study == 'OA'] <- 'Osteoarthritis: Tétreault, 2016'
metameta_n$study[metameta_n$study == 'FM1'] <- 'Fibromyalgia: Pando-Naude, 2019'
metameta_n$study[metameta_n$study == 'FM2'] <- 'Fibromyalgia: Balducci, 2022'
metameta_n$study[metameta_n$study == 'CLBP1'] <- 'Chronic Low Back Pain: Makary, 2020'
metameta_n$study[metameta_n$study == 'CLBP_S1'] <- 'Chronic Low Back Pain: Mano, 2018 (UK Data)'
metameta_n$study[metameta_n$study == 'CLBP_S2'] <- 'Chronic Low Back Pain: Mano, 2018 (Japan Data)'
metameta_n$study[metameta_n$study == 'PTN'] <- 'Primary Trigeminal Neuralgia: Filimonova, 2025'
metameta_n$study[metameta_n$study == 'migraine'] <- 'Migraine: Seminowicz, 2020'
#need to subset based on region, and side and measurement, conduct metagen, then plot

metameta_n$study <- factor(metameta_n$study,
                           levels = c('Osteoarthritis: Tétreault, 2016',
                                      'Fibromyalgia: Pando-Naude, 2019',
                                      'Fibromyalgia: Balducci, 2022',
                                      'Chronic Low Back Pain: Makary, 2020',
                                      'Chronic Low Back Pain: Mano, 2018 (UK Data)',
                                      'Chronic Low Back Pain: Mano, 2018 (Japan Data)',
                                      'Migraine: Seminowicz, 2020',
                                      'Primary Trigeminal Neuralgia: Filimonova, 2025'))

metameta_flipped <- data.frame(hemi = metameta_n$hemi, region = metameta_n$region,
                               Hedges_g = -metameta_n$Hedges_g, SE_Hedges_g = metameta_n$SE_Hedges_g,
                               CI_lower = -metameta_n$CI_upper, CI_upper = metameta_n$CI_lower,
                               study = metameta_n$study, Measurement = metameta_n$Measurement, 
                               hemi_n = metameta_n$hemi_n, region_n = metameta_n$region_n)


saveRDS(metameta_flipped, file = 'metameta_n.rds')

#########################################################################
#Subcortical results now
#########################################################################

meta_sub_results_2
meta_sub_2

ggplot(meta_sub_flipped, aes(y = Region_clean, x = Estimate)) +
  geom_errorbarh(aes(xmin = PI_lb, xmax = PI_ub), color = "gray70", height = 0.4, size = 1) +
  geom_errorbarh(aes(xmin = CI_lb, xmax = CI_ub), color = "black", height = 0.2, size = 0.8) +
  geom_point(aes(color = FDR < 0.05), size = 2) +
  geom_vline(xintercept = 0, linetype = "twodash") +
  scale_color_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "black")) +
  labs(
    title = "Forest Plot of Effect Sizes with Prediction Intervals",
    x = "Hedges' g", y = "Region",
    color = "FDR < 0.05"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "bottom"
  )

saveRDS(meta_sub_results_2, file = 'meta_sub_results_2.rds')

meta_sub_results_3

meta_sub_flipped <- data.frame(Region = meta_sub_results_3$Region, Estimate = -meta_sub_results_3$Estimate,
                               SE = meta_sub_results_3$SE, CI_lb = -meta_sub_results_3$CI_ub, 
                               CI_ub = -meta_sub_results_3$CI_lb, PI_lb = -meta_sub_results_3$PI_ub,
                               PI_ub = -meta_sub_results_3$PI_lb, FDR = meta_sub_results_3$FDR,
                               Region_clean = meta_sub_results_3$Region_clean)

write_xlsx(meta_sub_results_3,"meta_sub_results.xlsx")

saveRDS(meta_sub_flipped, file = 'meta_sub_results_2.rds')

#Change study too, other data sheet is only for the big forest plot for interactions
#This is for the study breakdown

meta_sub_mastersheet <- meta_sub_3
meta_sub_mastersheet$Region_clean <- meta_sub_mastersheet$Region

meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Lateral.Ventricle'] <- 'Right Lateral Ventricle'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Lateral.Ventricle'] <- 'Left Lateral Ventricle'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Pallidum'] <- 'Left Pallidum'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Pallidum'] <- 'Right Pallidum'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Cerebellum.White.Matter'] <- 'Left Cerebellum White Matter'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Cerebellum.White.Matter'] <- 'Right Cerebellum White Matter'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'X3rd.Ventricle'] <- '3rd Ventricle'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'CC_Anterior'] <- 'CC Anterior'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'X4th.Ventricle'] <- '4th Ventricle'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'CC_Mid_Anterior'] <- 'CC Mid Anterior'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Caudate'] <- 'Left Caudate'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Caudate'] <- 'Right Caudate'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'CC_Posterior'] <- 'CC Posterior'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'CC_Mid_Posterior'] <- 'CC Mid Posterior'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'CC_Central'] <- 'CC Central'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.VentralDC'] <- 'Left Ventral Diencephalon'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.VentralDC'] <- 'Right Ventral Diencephalon'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Brain.Stem'] <- 'Brain Stem'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Putamen'] <- 'Left Putamen'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Putamen'] <- 'Right Putamen'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Thalamus'] <- 'Right Thalamus'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Thalamus'] <- 'Left Thalamus'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Hippocampus'] <- 'Left Hippocampus'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Hippocampus'] <- 'Right Hippocampus'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Cerebellum.Cortex'] <- 'Right Cerebellum Cortex'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Cerebellum.Cortex'] <- 'Left Cerebellum Cortex'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Amygdala'] <- 'Left Amygdala'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Amygdala'] <- 'Right Amygdala'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Inf.Lat.Vent'] <- 'Left Inferior Lateral Ventricle'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Inf.Lat.Vent'] <- 'Right Inferior Lateral Ventricle'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Left.Accumbens.area'] <- 'Left Accumbens'
meta_sub_mastersheet$Region_clean[meta_sub_mastersheet$Region_clean == 'Right.Accumbens.area'] <- 'Right Accumbens'

meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'OA'] <- 'Osteoarthritis: Tétreault, 2016'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'FM1'] <- 'Fibromyalgia: Pando-Naude, 2019'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'FM2'] <- 'Fibromyalgia: Balducci, 2022'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'CLBP1'] <- 'Chronic Low Back Pain: Makary, 2020'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'CLBP_S1'] <- 'Chronic Low Back Pain: Mano, 2018 (UK Data)'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'CLBP_S2'] <- 'Chronic Low Back Pain: Mano, 2018 (Japan Data)'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'PTN'] <- 'Primary Trigeminal Neuralgia: Filimonova, 2025'
meta_sub_mastersheet$study[meta_sub_mastersheet$study == 'migraine'] <- 'Migraine: Seminowicz, 2020'

meta_sub_mastersheet <- meta_sub_mastersheet[c("Region_clean","Hedges_g","SE_Hedges_g","CI_lower","CI_upper","study")]

meta_sub_ms_flipped <- data.frame(Region_clean = meta_sub_mastersheet$Region_clean, 
                                  Hedges_g = -meta_sub_mastersheet$Hedges_g, SE_Hedges_g = meta_sub_mastersheet$SE_Hedges_g,
                                  CI_lower = -meta_sub_mastersheet$CI_upper, CI_upper = -meta_sub_mastersheet$CI_lower,
                                  study = meta_sub_mastersheet$study)

saveRDS(meta_sub_ms_flipped, file = 'meta_sub_mastersheet.rds')


###########################################################################
#Separate by sex now 
###########################################################################

meta_df_m_2
meta_df_f_2

meta_df_f_2$sex <- 'female'

mdf_sex <- rbind(meta_df_m_2, meta_df_f_2)

mdf_sex <- mdf_sex[c("Region","Hedges_g","SE_Hedges_g","CI_lower","CI_upper","study","sex","Measurement")]

mdf_sex$Measurement[mdf_sex$Measurement == 'SurfArea'] <- 'Surface Area'
mdf_sex$Measurement[mdf_sex$Measurement == 'GrayVol'] <- 'Volume'
mdf_sex$Measurement[mdf_sex$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
mdf_sex$Measurement[mdf_sex$Measurement == 'MeanCurv'] <- 'Mean Curvature'
mdf_sex$Measurement[mdf_sex$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

mdf_sex$study[mdf_sex$study == 'oa'] <- 'Osteoarthritis: Tétreault, 2016'
mdf_sex$study[mdf_sex$study == 'FM'] <- 'Fibromyalgia: Pando-Naude, 2019'
mdf_sex$study[mdf_sex$study == 'FM2'] <- 'Fibromyalgia: Balducci, 2022'
mdf_sex$study[mdf_sex$study == 'clbp'] <- 'Chronic Low Back Pain: Makary, 2020'
mdf_sex$study[mdf_sex$study == 'cbp2_s1'] <- 'Chronic Low Back Pain: Mano, 2018 (UK Data)'
mdf_sex$study[mdf_sex$study == 'cbp2_s2'] <- 'Chronic Low Back Pain: Mano, 2018 (Japan Data)'
mdf_sex$study[mdf_sex$study == 'ptn'] <- 'Primary Trigeminal Neuralgia: Filimonova, 2025'
mdf_sex$study[mdf_sex$study == 'migraine'] <- 'Migraine: Seminowicz, 2020'

mdf_sex <- mdf_sex %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'Left', rh = 'Right'))

regions <- mdf_sex$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

mdf_sex <- mdf_sex %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

mdf_sex_flipped <- data.frame(hemi = mdf_sex$hemi, region = mdf_sex$region,
                              Hedges_g = -mdf_sex$Hedges_g, SE_Hedges_g = mdf_sex$SE_Hedges_g,
                              CI_lower = -mdf_sex$CI_upper, CI_upper = -mdf_sex$CI_lower,
                              study = mdf_sex$study, sex = mdf_sex$sex, Measurement = mdf_sex$Measurement)

saveRDS(mdf_sex_flipped, file = 'mdf_sex.rds')


meta_results_m_2$sex <- 'male'
meta_results_f_2$sex <- 'female'

mrsex <- rbind(meta_results_m_2, meta_results_f_2)

mrsex <- mrsex[c("hemi","region","Measurement","Estimate","SE","CI_lb","CI_ub","PI_lb","PI_ub","sex" ,"FDR")]

mrsex <- mrsex %>%
  separate(Region, into = c("hemi","region"), sep = "_") %>%
  mutate(hemi = dplyr::recode(hemi, lh = 'Left', rh = 'Right'))

regions <- mrsex$region %>% str_to_lower()

miss <- setdiff(regions, atlas_regions)

matching <- sapply(miss, function(regions){
  distances <- stringdist(regions, atlas_regions, method = 'jw') 
  atlas_regions[which.min(distances)]
})

recoding <- setNames(matching, miss)

recoding

mrsex <- mrsex %>%
  mutate(region = str_to_lower(region),
         region = ifelse(region %in% names(recoding),
                         recoding[region], region))

ggplot(mrsex, aes(x = Estimate, y = region)) + 
  geom_point(aes(color = FDR < 0.05)) + 
  geom_errorbarh(aes(xmin = CI_lb, xmax = CI_ub), color = 'black', height = 0.3) + 
  geom_errorbarh(aes(xmin = PI_lb, xmax = PI_ub), color = 'lightgrey', height = 0.3) +
  geom_vline(xintercept = 0, linetype = 'twodash', color = 'black', linewidth = 1) + 
  facet_grid(Measurement~sex, scales = 'free_y') + 
  theme_bw()

mrsex$Measurement[mrsex$Measurement == 'SurfArea'] <- 'Surface Area'
mrsex$Measurement[mrsex$Measurement == 'GrayVol'] <- 'Volume'
mrsex$Measurement[mrsex$Measurement == 'ThickAvg'] <- 'Cortical Thickness'
mrsex$Measurement[mrsex$Measurement == 'MeanCurv'] <- 'Mean Curvature'
mrsex$Measurement[mrsex$Measurement == 'GausCurv'] <- 'Gaussian Curvature'

mrsex_flipped <- data.frame(hemi = mrsex$hemi, region = mrsex$region, Measurement = mrsex$Measurement,
                            Estimate = -mrsex$Estimate, SE = mrsex$SE, CI_lb = -mrsex$CI_ub,
                            CI_ub = -mrsex$CI_lb, PI_lb = -mrsex$PI_ub, PI_ub = -mrsex$PI_lb,
                            sex = mrsex$sex, FDR = mrsex$FDR)

write_xlsx(meta_results_f_2, "meta_f_results.xlsx")

saveRDS(mrsex_flipped, file = 'mrsex.rds')


#########################################################################
#subcortical!!!!!!!!!! sex differeces
#########################################################################



meta_sub_f_results$sex <- 'female'
meta_sub_m_results$sex <- 'male'

meta_sub_m_results$Region_clean <- meta_sub_m_results$Region
meta_sub_f_results$Region_clean <- meta_sub_f_results$Region


sexsubms <- rbind(meta_sub_m_results, meta_sub_f_results) 

sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Lateral.Ventricle'] <- 'Right Lateral Ventricle'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Lateral.Ventricle'] <- 'Left Lateral Ventricle'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Pallidum'] <- 'Left Pallidum'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Pallidum'] <- 'Right Pallidum'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Cerebellum.White.Matter'] <- 'Left Cerebellum White Matter'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Cerebellum.White.Matter'] <- 'Right Cerebellum White Matter'
sexsubms$Region_clean[sexsubms$Region_clean == 'X3rd.Ventricle'] <- '3rd Ventricle'
sexsubms$Region_clean[sexsubms$Region_clean == 'CC_Anterior'] <- 'CC Anterior'
sexsubms$Region_clean[sexsubms$Region_clean == 'X4th.Ventricle'] <- '4th Ventricle'
sexsubms$Region_clean[sexsubms$Region_clean == 'CC_Mid_Anterior'] <- 'CC Mid Anterior'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Caudate'] <- 'Left Caudate'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Caudate'] <- 'Right Caudate'
sexsubms$Region_clean[sexsubms$Region_clean == 'CC_Posterior'] <- 'CC Posterior'
sexsubms$Region_clean[sexsubms$Region_clean == 'CC_Mid_Posterior'] <- 'CC Mid Posterior'
sexsubms$Region_clean[sexsubms$Region_clean == 'CC_Central'] <- 'CC Central'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.VentralDC'] <- 'Left Ventral Diencephalon'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.VentralDC'] <- 'Right Ventral Diencephalon'
sexsubms$Region_clean[sexsubms$Region_clean == 'Brain.Stem'] <- 'Brain Stem'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Putamen'] <- 'Left Putamen'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Putamen'] <- 'Right Putamen'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Thalamus'] <- 'Right Thalamus'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Thalamus'] <- 'Left Thalamus'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Hippocampus'] <- 'Left Hippocampus'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Hippocampus'] <- 'Right Hippocampus'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Cerebellum.Cortex'] <- 'Right Cerebellum Cortex'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Cerebellum.Cortex'] <- 'Left Cerebellum Cortex'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Amygdala'] <- 'Left Amygdala'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Amygdala'] <- 'Right Amygdala'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Inf.Lat.Vent'] <- 'Left Inferior Lateral Ventricle'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Inf.Lat.Vent'] <- 'Right Inferior Lateral Ventricle'
sexsubms$Region_clean[sexsubms$Region_clean == 'Left.Accumbens.area'] <- 'Left Accumbens'
sexsubms$Region_clean[sexsubms$Region_clean == 'Right.Accumbens.area'] <- 'Right Accumbens'

sexsubms_flipped <- data.frame(Region_clean = sexsubms$Region_clean, Estimate = -sexsubms$Estimate,
                               SE = sexsubms$SE, CI_lb = -sexsubms$CI_ub, CI_ub = -sexsubms$CI_lb,
                               PI_lb = -sexsubms$PI_ub, PI_ub = -sexsubms$PI_lb, FDR = sexsubms$FDR,
                               sex = sexsubms$sex)


saveRDS(sexsubms_flipped, file = 'sexsubms.rds')

meta_sub_f
meta_sub_m

subsexraw <- rbind(meta_sub_f, meta_sub_m)

subsexraw <- subsexraw[c("Region","Hedges_g","SE_Hedges_g","CI_lower","CI_upper","sex" ,"study")]
subsexraw$Region_clean <- subsexraw$Region


subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Lateral.Ventricle'] <- 'Right Lateral Ventricle'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Lateral.Ventricle'] <- 'Left Lateral Ventricle'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Pallidum'] <- 'Left Pallidum'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Pallidum'] <- 'Right Pallidum'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Cerebellum.White.Matter'] <- 'Left Cerebellum White Matter'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Cerebellum.White.Matter'] <- 'Right Cerebellum White Matter'
subsexraw$Region_clean[subsexraw$Region_clean == 'X3rd.Ventricle'] <- '3rd Ventricle'
subsexraw$Region_clean[subsexraw$Region_clean == 'CC_Anterior'] <- 'CC Anterior'
subsexraw$Region_clean[subsexraw$Region_clean == 'X4th.Ventricle'] <- '4th Ventricle'
subsexraw$Region_clean[subsexraw$Region_clean == 'CC_Mid_Anterior'] <- 'CC Mid Anterior'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Caudate'] <- 'Left Caudate'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Caudate'] <- 'Right Caudate'
subsexraw$Region_clean[subsexraw$Region_clean == 'CC_Posterior'] <- 'CC Posterior'
subsexraw$Region_clean[subsexraw$Region_clean == 'CC_Mid_Posterior'] <- 'CC Mid Posterior'
subsexraw$Region_clean[subsexraw$Region_clean == 'CC_Central'] <- 'CC Central'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.VentralDC'] <- 'Left Ventral Diencephalon'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.VentralDC'] <- 'Right Ventral Diencephalon'
subsexraw$Region_clean[subsexraw$Region_clean == 'Brain.Stem'] <- 'Brain Stem'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Putamen'] <- 'Left Putamen'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Putamen'] <- 'Right Putamen'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Thalamus'] <- 'Right Thalamus'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Thalamus'] <- 'Left Thalamus'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Hippocampus'] <- 'Left Hippocampus'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Hippocampus'] <- 'Right Hippocampus'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Cerebellum.Cortex'] <- 'Right Cerebellum Cortex'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Cerebellum.Cortex'] <- 'Left Cerebellum Cortex'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Amygdala'] <- 'Left Amygdala'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Amygdala'] <- 'Right Amygdala'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Inf.Lat.Vent'] <- 'Left Inferior Lateral Ventricle'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Inf.Lat.Vent'] <- 'Right Inferior Lateral Ventricle'
subsexraw$Region_clean[subsexraw$Region_clean == 'Left.Accumbens.area'] <- 'Left Accumbens'
subsexraw$Region_clean[subsexraw$Region_clean == 'Right.Accumbens.area'] <- 'Right Accumbens'

subsexraw$study[subsexraw$study == 'OA'] <- 'Osteoarthritis: Tétreault, 2016'
subsexraw$study[subsexraw$study == 'FM1'] <- 'Fibromyalgia: Pando-Naude, 2019'
subsexraw$study[subsexraw$study == 'FM2'] <- 'Fibromyalgia: Balducci, 2022'
subsexraw$study[subsexraw$study == 'CLBP1'] <- 'Chronic Low Back Pain: Makary, 2020'
subsexraw$study[subsexraw$study == 'CLBP_S1'] <- 'Chronic Low Back Pain: Mano, 2018 (UK Data)'
subsexraw$study[subsexraw$study == 'CLBP_S2'] <- 'Chronic Low Back Pain: Mano, 2018 (Japan Data)'
subsexraw$study[subsexraw$study == 'PTN'] <- 'Primary Trigeminal Neuralgia: Filimonova, 2025'
subsexraw$study[subsexraw$study == 'migraine'] <- 'Migraine: Seminowicz, 2020'

subsexraw_flipped <- data.frame(Region_clean = subsexraw$Region_clean, Hedges_g = -subsexraw$Hedges_g,
                                SE_Hedges_g = subsexraw$SE_Hedges_g, CI_lower = -subsexraw$CI_upper,
                                CI_upper = -subsexraw$CI_lower, sex = subsexraw$sex, study = subsexraw$study)

saveRDS(subsexraw_flipped, file = 'subsexraw.rds')


oasub_summary_2
fm1sub_summary_2
fm2sub_summary_2
clbpsub_summary_2
clbpsubs1_summary_2
clbpsubs2_summary_2
msub_summary_2
ptnsub_summary_2


oasub_summary_2$study <- 'OA'
fm1sub_summary_2$study <- 'FM1'
fm2sub_summary_2$study <- 'FM2'
clbpsub_summary_2$study <- 'CLBP1'
clbpsubs1_summary_2$study <- 'CLBP_S1'
clbpsubs2_summary_2$study <- 'CLBP_S2'
msub_summary_2$study <- 'migraine'
ptnsub_summary_2$study <- 'PTN'

studylevel_sub <- rbind(oasub_summary_2,fm1sub_summary_2,fm2sub_summary_2,
                        clbpsub_summary_2,clbpsubs1_summary_2,clbpsubs2_summary_2,
                        msub_summary_2,ptnsub_summary_2)

studylevel_sub$Region_clean <- studylevel_sub$Region

studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Lateral.Ventricle'] <- 'Right Lateral Ventricle'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Lateral.Ventricle'] <- 'Left Lateral Ventricle'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Pallidum'] <- 'Left Pallidum'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Pallidum'] <- 'Right Pallidum'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Cerebellum.White.Matter'] <- 'Left Cerebellum White Matter'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Cerebellum.White.Matter'] <- 'Right Cerebellum White Matter'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'X3rd.Ventricle'] <- '3rd Ventricle'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'CC_Anterior'] <- 'CC Anterior'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'X4th.Ventricle'] <- '4th Ventricle'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'CC_Mid_Anterior'] <- 'CC Mid Anterior'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Caudate'] <- 'Left Caudate'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Caudate'] <- 'Right Caudate'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'CC_Posterior'] <- 'CC Posterior'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'CC_Mid_Posterior'] <- 'CC Mid Posterior'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'CC_Central'] <- 'CC Central'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.VentralDC'] <- 'Left Ventral Diencephalon'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.VentralDC'] <- 'Right Ventral Diencephalon'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Brain.Stem'] <- 'Brain Stem'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Putamen'] <- 'Left Putamen'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Putamen'] <- 'Right Putamen'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Thalamus'] <- 'Right Thalamus'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Thalamus'] <- 'Left Thalamus'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Hippocampus'] <- 'Left Hippocampus'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Hippocampus'] <- 'Right Hippocampus'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Cerebellum.Cortex'] <- 'Right Cerebellum Cortex'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Cerebellum.Cortex'] <- 'Left Cerebellum Cortex'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Amygdala'] <- 'Left Amygdala'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Amygdala'] <- 'Right Amygdala'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Accumbens.area'] <- 'Left Accumbens'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Accumbens.area'] <- 'Right Accumbens'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Right.Inf.Lat.Vent'] <- 'Right Inferior Lateral Ventricle'
studylevel_sub$Region_clean[studylevel_sub$Region_clean == 'Left.Inf.Lat.Vent'] <- 'Left Inferior Lateral Ventricle'


colnames(studylevel_sub)

study_sub_flip <- data.frame(Region = studylevel_sub$Region, p_value = studylevel_sub$p_value,
                             Hedges_g = -studylevel_sub$Hedges_g, SE_Hedges_g = studylevel_sub$SE_Hedges_g,
                             CI_lower = -studylevel_sub$CI_upper, CI_upper = -studylevel_sub$CI_lower, 
                             significant = studylevel_sub$significant, FDR = studylevel_sub$FDR,
                             study = studylevel_sub$study, Region_clean = studylevel_sub$Region_clean)

saveRDS(study_sub_flip, file = 'study_level_sub.rds')


ggplot(oasub_summary_2, aes(x = Hedges_g, y = Region)) + 
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), linewidth = 2, color = 'gray') + 
  geom_point(aes(x = Hedges_g), size = 4, color = 'black') +
  theme_bw()

lim <- max(abs(oasub_summary_2$CI_lower), abs(oasub_summary_2$CI_upper), na.rm = TRUE)

ggplot(oasub_summary_2, aes(x = Hedges_g, y = Region, color = Hedges_g)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0) +
  geom_point(size = 2.8) +
  scale_color_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  coord_cartesian(xlim = c(-lim, lim)) +
  labs(x = "Hedges' g (95% CI)", y = NULL, color = "g") +
  theme_minimal(base_size = 11)

test_df <- oasub_summary_2
test_df



# atlas keys we must match
atlas_keys <- aseg$data %>% distinct(hemi, region)

# canonical midline regions in aseg
cc_regions <- c("CC anterior","CC central","CC mid anterior",
                "CC mid posterior","CC posterior")
other_midline <- c("3rd ventricle","4th ventricle","brain stem",
                   "cerebellum cortex","cerebellum white matter")
midline_rois <- c(cc_regions, other_midline)

# --- CLEAN & NORMALIZE -------------------------------------------------
clean_regions <- test_df %>%
  mutate(
    hemi = case_when(
      str_detect(Region, "^Left[._ ]")  ~ "left",
      str_detect(Region, "^Right[._ ]") ~ "right",
      TRUE ~ NA_character_
    ),
    region_base = Region %>%
      str_remove("^Left[._ ]|^Right[._ ]") %>%
      str_replace_all("[._-]", " ") %>%
      str_squish() %>%
      str_to_lower()
  ) %>%
  # map to aseg spellings
  mutate(
    region_base = str_replace(region_base, "^third ventricle$", "3rd ventricle"),
    region_base = str_replace(region_base, "^fourth ventricle$", "4th ventricle"),
    region_base = str_replace(region_base, "^x?3rd ventricle$", "3rd ventricle"),
    region_base = str_replace(region_base, "^x?4th ventricle$", "4th ventricle"),
    region_base = str_replace(region_base, "^brainstem$", "brain stem"),
    region_base = str_replace(region_base, "^thalamus$", "thalamus proper"),
    region_base = str_replace(region_base, "^ventral ?dc$", "ventral DC"),
    region_base = str_replace(region_base, "^(nucleus )?accumbens( area)?$", "accumbens area"),
    region_base = str_replace(region_base, "^cerebel+um cortex$|^cerebel+ar cortex$", "cerebellum cortex"),
    region_base = str_replace(region_base, "^cerebel+um white matter$|^cerebel+ar white matter$", "cerebellum white matter"),
    region_base = str_replace(region_base, "^cc ?ant(erior)?$", "CC anterior"),
    region_base = str_replace(region_base, "^cc ?cent(ral)?$", "CC central"),
    region_base = str_replace(region_base, "^cc ?mid ?ant(erior)?$", "CC mid anterior"),
    region_base = str_replace(region_base, "^cc ?mid ?post(erior)?$", "CC mid posterior"),
    region_base = str_replace(region_base, "^cc ?post(erior)?$", "CC posterior"),
    
    # final region string
    region = region_base %>%
      # ensure "CC " stays caps and the rest is exactly as needed
      (\(x) ifelse(str_starts(x, "cc "), str_replace(x, "^cc ", "CC "), x))() %>%
      str_squish()
  ) %>%
  # set hemi="midline" for all midline ROIs (CC + others)
  mutate(
    hemi = if_else(region %in% midline_rois, "midline", hemi),
    hemi = str_squish(hemi)
  ) %>%
  select(region, hemi, Hedges_g)

# --- DIAGNOSE: what still fails to match? ------------------------------
still_unmatched <- clean_regions %>%
  anti_join(atlas_keys, by = c("hemi","region"))

if (nrow(still_unmatched)) {
  message("Rows not matching atlas (hemi, region):")
  print(still_unmatched)
}

# --- PLOT --------------------------------------------------------------
L <- max(abs(clean_regions$Hedges_g), na.rm = TRUE)

ggplot() +
  geom_brain(atlas = aseg, data = clean_regions, aes(fill = Hedges_g)) +
  scale_fill_distiller(
    palette = "RdBu",
    direction = -1,               # negative = blue, positive = red
    limits = c(-L, L),
    na.value = "grey90",
    name = "Hedges g"
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8)
  ) +
  guides(fill = guide_colorbar(barwidth = 10, barheight = 0.5))



oasub_m_summary_2$study <- 'OA'
oasub_f_summary_2$study <- 'OA'
clbpsub_m_summary_2$study <- 'CLBP1'
clbpsub_f_summary_2$study <- 'CLBP1'
clbpsubs1_m_summary_2$study <- 'CLBP_S1'
clbpsubs1_f_summary_2$study <- 'CLBP_S1'
clbpsubs2_m_summary_2$study <- 'CLBP_S2'
clbpsubs2_f_summary_2$study <- 'CLBP_S2'
msub_m_summary_2$study <- 'migraine'
msub_f_summary_2$study <- 'migraine'
ptnsub_m_summary_2$study <- 'PTN'
ptnsub_f_summary_2$study <- 'PTN'


oasub_m_summary_2$sex <- 'male'
oasub_f_summary_2$sex <- 'female'
clbpsub_m_summary_2$sex <- 'male'
clbpsub_f_summary_2$sex <- 'female'
clbpsubs1_m_summary_2$sex <- 'male'
clbpsubs1_f_summary_2$sex <- 'female'
clbpsubs2_m_summary_2$sex <- 'male'
clbpsubs2_f_summary_2$sex <- 'female'
msub_m_summary_2$sex <- 'male'
msub_f_summary_2$sex <- 'female'
ptnsub_m_summary_2$sex <- 'male'
ptnsub_f_summary_2$sex <- 'female'

study_level_sub_sex <- rbind(oasub_m_summary_2, oasub_f_summary_2,
                             clbpsub_m_summary_2, clbpsub_f_summary_2,
                             clbpsubs1_m_summary_2, clbpsubs1_f_summary_2,
                             clbpsubs2_m_summary_2, clbpsubs2_f_summary_2,
                             msub_m_summary_2, msub_f_summary_2,
                             ptnsub_m_summary_2, ptnsub_f_summary_2)


sub_study_level_flipped <- data.frame(Region = study_level_sub_sex$Region, Hedges_g = -study_level_sub_sex$Hedges_g, 
                                      SE_Hedges_g = study_level_sub_sex$SE_Hedges_g, CI_lower = -study_level_sub_sex$CI_upper, 
                                     CI_upper = -study_level_sub_sex$CI_lower, Mean_Group1 = study_level_sub_sex$Mean_Group1,
                                     SD_Group1 = study_level_sub_sex$SD_Group1, N_Group1 = study_level_sub_sex$N_Group1,
                                     Mean_Group2 = study_level_sub_sex$Mean_Group2, SD_Group2 = study_level_sub_sex$SD_Group2, 
                                     N_Group2 = study_level_sub_sex$N_Group2, t_statistic = -study_level_sub_sex$t_statistic,
                                     p_value = study_level_sub_sex$p_value, FDR = study_level_sub_sex$FDR,
                                     study = study_level_sub_sex$study, sex = study_level_sub_sex$sex, significant = study_level_sub_sex$significant)



saveRDS(sub_study_level_flipped, file = 'study_level_sub_sex.rds')

normalize_subc <- function(region_chr) {
  x <- as.character(region_chr)
  
  # hemi from "Left.*" / "Right.*"
  hemi <- dplyr::case_when(
    stringr::str_detect(x, "^Left[._ ]")  ~ "left",
    stringr::str_detect(x, "^Right[._ ]") ~ "right",
    TRUE ~ NA_character_
  )
  
  # strip hemi prefix, tidy separators/spaces
  base <- x |>
    stringr::str_remove("^Left[._ ]|^Right[._ ]") |>
    stringr::str_replace_all("[._-]", " ") |>
    stringr::str_squish() |>
    stringr::str_to_lower()
  
  # normalize spellings to match ggseg::aseg
  base <- base |>
    stringr::str_replace("^third ventricle$", "3rd ventricle") |>
    stringr::str_replace("^fourth ventricle$", "4th ventricle") |>
    stringr::str_replace("^x?3rd ventricle$", "3rd ventricle") |>
    stringr::str_replace("^x?4th ventricle$", "4th ventricle") |>
    stringr::str_replace("^brainstem$", "brain stem") |>
    stringr::str_replace("^thalamus$", "thalamus proper") |>
    stringr::str_replace("^ventral ?dc$", "ventral DC") |>
    stringr::str_replace("^(nucleus )?accumbens( area)?$", "accumbens area") |>
    stringr::str_replace("^cerebel+um cortex$|^cerebel+ar cortex$", "cerebellum cortex") |>
    stringr::str_replace("^cerebel+um white matter$|^cerebel+ar white matter$", "cerebellum white matter") |>
    stringr::str_replace("^cc ?ant(erior)?$", "CC anterior") |>
    stringr::str_replace("^cc ?cent(ral)?$", "CC central") |>
    stringr::str_replace("^cc ?mid ?ant(erior)?$", "CC mid anterior") |>
    stringr::str_replace("^cc ?mid ?post(erior)?$", "CC mid posterior") |>
    stringr::str_replace("^cc ?post(erior)?$", "CC posterior")
  
  # keep CC capitalization
  base <- ifelse(stringr::str_starts(base, "cc "), stringr::str_replace(base, "^cc ", "CC "), base)
  
  # set midline hemi for CC & ventricles/brainstem/cerebellum
  midline_rois <- c(
    "CC anterior","CC central","CC mid anterior","CC mid posterior","CC posterior",
    "3rd ventricle","4th ventricle","brain stem","cerebellum cortex","cerebellum white matter"
  )
  hemi <- ifelse(base %in% midline_rois, "midline", hemi)
  
  data.frame(
    hemi_n   = hemi,
    region_n = base,
    stringsAsFactors = FALSE
  )
}



sub_study_level_flipped #This is study_level_sub_sex
study_sub_flip #This study_level_sub

sub_clean <- normalize_subc(study_sub_flip$Region)
study_level_sub_n <- dplyr::bind_cols(study_sub_flip, sub_clean) 

sub_sex_clean <- normalize_subc(sub_study_level_flipped$Region)

study_level_sub_sex_n <- dplyr::bind_cols(sub_study_level_flipped, sub_sex_clean) %>%
  dplyr::mutate(sex = tolower(trimws(as.character(sex))))

#need study_level_sub_n and study_level_sub_sex_n

study_level_sub_n
study_level_sub_sex_n

saveRDS(study_level_sub_n, file = 'study_level_sub_n.rds', compress = "xz")
saveRDS(study_level_sub_sex_n, file = 'study_level_sub_sex_n.rds', compress = 'xz')
view(rawdata)


#Get rid of raw ct and ICV because I don't use it, leftover code from the app

raw_ct <- readRDS("data/raw_ct.rds")

raw_icv <- readRDS("data/raw_icv.rds")

#Generate statistics for rawdata instead of jitter plotting the entire thing

rawdata2

.box_summ <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(
    tibble(n = 0, mean = NA_real_, sd = NA_real_, se = NA_real_,
           q1 = NA_real_, median = NA_real_, q3 = NA_real_,
           iqr = NA_real_, min = NA_real_, max = NA_real_,
           ymin = NA_real_, ymax = NA_real_)
  )
  q1  <- as.numeric(quantile(x, 0.25, names = FALSE, type = 7))
  med <- as.numeric(quantile(x, 0.50, names = FALSE, type = 7))
  q3  <- as.numeric(quantile(x, 0.75, names = FALSE, type = 7))
  iqr <- q3 - q1
  mn  <- min(x); mx <- max(x)
  # 1.5*IQR whiskers, clipped to data range
  ymin <- max(mn, q1 - 1.5 * iqr)
  ymax <- min(mx, q3 + 1.5 * iqr)
  
  n  <- length(x)
  m  <- mean(x)
  sd <- stats::sd(x)
  se <- sd / sqrt(n)
  
  tibble(
    n = n, mean = m, sd = sd, se = se,
    q1 = q1, median = med, q3 = q3,
    iqr = iqr, min = mn, max = mx,
    ymin = ymin, ymax = ymax
  )
}

# rawdata2 columns used: study, measurement, region, hemi, sex, cohort, value
make_raw_summaries <- function(rawdata2) {
  base <- rawdata2 %>%
    mutate(
      study       = as.character(study),
      measurement = as.character(measurement),
      region      = as.character(region),
      hemi        = tolower(as.character(hemi)),
      sex         = tolower(as.character(sex)),
      cohort      = tolower(as.character(cohort))
    )
  
  # per-sex summaries
  by_sex <- base %>%
    group_by(study, measurement, region, hemi, sex, cohort) %>%
    summarise(.box_summ(value), .groups = "drop")
  
  # collapsed across sex (sex = "all")
  all_sex <- base %>%
    group_by(study, measurement, region, hemi, cohort) %>%
    summarise(.box_summ(value), .groups = "drop") %>%
    mutate(sex = "all")
  
  bind_rows(by_sex, all_sex)
}

raw_data_summary <- make_raw_summaries(rawdata2)

saveRDS(raw_data_summary, file = 'rawdatasummary.rds', compress = 'xz')






