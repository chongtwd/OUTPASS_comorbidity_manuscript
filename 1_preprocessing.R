library(haven)
library(tidyverse)
library(lubridate)
library(readxl)

# Set wd to where data is located
setwd("Z://OUTPASS/Projects/David_Chong/data_clean")

# Load helper functions
source("../OUTPASS_comorbidity_manuscript_submission/script/helpers.R")

# Preprocess baseline dataset
# 
# Based on the data schema and eyeballing these are the features we are
# interested in.
#
# 1. study_id - shared key between datasets to link each patients enrollment
# 2. diagnosis - whether they are diagnosed with psoriatic arthritis or not
# 3. year_diag - year of diagnosis if applicable
# 4. current_dmard - whether they are on a dmard before recruitment
# 5. systolic - systolic blood pressure at baseline
# 6. diastolic - diastolic blood pressure at baseline
# 7. weight - weight at baseline (kg)
# 8. height- height at baseline (cm)
# 9. smoking_status - smoking status at baseline
# 10. crp_baseline - crp at baseline
# 11. total_dapsa_baseline - dapsa score at baseline
# 12-14 beerpints, wineglasses, spirits - to convert into alcohol intake

# There seems to be a negative dapsa for some reason, likely typo error so 
# take absolute value for this
baseline <- read_dta_with_factors("tbl_baseline.dta")
baseline <- baseline %>% select(study_id, diagnosis, year_diag, current_dmard,
                                systolic, diastolic, weight, height,
                                smoking_status, crp_baseline,
                                total_dapsa_baseline, beerpints, wineglasses,
                                spirits) %>% 
  mutate(alcohol_units_per_week_baseline=beerpints * 2.3 + 
           wineglasses * 2.1 + spirits * 1.4,
         total_dapsa_baseline=abs(total_dapsa_baseline)) %>%
  select(-c(beerpints, wineglasses, spirits))

# Preprocess patients dataset
# 
# Based on the data schema and eyeballing these are the features we are
# interested in.
#
# 1. study_id - shared key between datasets to link each patients enrollment
# 2. gender - gender of the patient
# 3. bio_date - date when biologic treatment was started for this enrollment
# 4. year_of_birth - year they were born
# 5. biologic - biologic therapy they were started on?
# 6. centre_id - the place where they were recruited and treated?

drug_book <- read_excel("../tbl_LookupDrugs.xlsx") %>% 
  select(drug_id, drug_name) %>% rename(biologic=drug_id)
patients <- read_dta_with_factors("tbl_patient.dta")
patients <- patients %>%
  select(study_id, gender, bio_date, year_of_birth, biologic, centre_id) %>%
  mutate(age_at_treatment=year(bio_date) - year_of_birth) %>%
  left_join(drug_book, by="biologic") %>% 
  mutate(drug_name=gsub("Benepali", "Etanercept", drug_name)) %>% 
  mutate(drug_name=gsub("Enbrel", "Etanercept", drug_name)) %>% 
  mutate(drug_name=gsub("Amgevita", "Adalimumab", drug_name)) %>% 
  mutate(drug_name=gsub("Humira", "Adalimumab", drug_name)) %>% 
  mutate(drug_name=gsub("Hyrimoz", "Adalmimumab", drug_name)) %>% 
  mutate(drug_name=gsub("Imraldi", "Adalimumab", drug_name)) %>% 
  mutate(drug_name=gsub("Cimzia", "Certolizumab", drug_name)) %>%
  mutate(drug_name=gsub("Certilizumab", "Certolizumab", drug_name)) %>%
  mutate(drug_name=gsub("Adalmimumab", "Adalimumab", drug_name)) %>%
  mutate(drug_name=gsub("Cosentyx (SECKUNIMAB)", "Secukinumab", drug_name, fixed=T)) %>%
  mutate(drug_name=gsub("Missing", NA, drug_name)) %>%
  mutate(drug_name=gsub("Other biologic drug", "other", drug_name))

# fill in some of the missing biologics based on information from other sources
patients <- patients %>% mutate(drug_name=ifelse(study_id==2074, "Adalimumab", drug_name)) %>%
  mutate(drug_name=ifelse(study_id==33021, "Secukinumab", drug_name)) %>% 
  mutate(biologic=factor(drug_name)) %>% 
  select(-c(drug_name))

# Preprocess demographics dataset
# 
# Based on the data schema and eyeballing these are the features we are
# interested in.
#
# 1. study_id - shared key between datasets to link each patients enrollment
# 2. marital - marital status at baseline
# 3. race - ethnicity enumeration

demographics <- read_dta_with_factors("demographics.dta") %>% 
  select(study_id, marital, race)

# Preprocess CASPAR criteria

caspar <- read_dta_with_factors("CASPAR.dta") %>% select(-c("diagnosis", "caspar")) %>%
  mutate(casp_inf_art_dis=ifelse(casp_inf_art_dis==2, NA, casp_inf_art_dis)) %>%
  mutate(axial_disease=ifelse(axial_disease==9, NA, axial_disease)) %>%
  mutate(casp_pos=(caspar_sub >= 3) & (casp_inf_art_dis==1)) %>% select(-c("caspar_sub"))

# Preprocess comorbidities dataset
# 
# Generally only interested if has comorbidity or not. Ignoring year of
# diagnosis for the moment

# There are only 1s in the data, so presumably if there is a NA then 
# there is no such diagnosis
comorbidities.na <- read_dta_with_factors("pt_comorbidity.dta") %>%
  select(!(ends_with("srtyr") | ends_with("startyr")))

comorbidities <- comorbidities.na %>% replace(is.na(.), 0)

# Preprocess drug_course dataset
# 
# Based on the data schema and eyeballing these are the features we are
# interested in.
#
# 1. study_id - shared key between datasets to link each patients enrollment
# 2. biologic - enumeration for biologic started on enrollment
# 3. dose - strength of the biologic
# 4. frequency - freqeuncy of biologic treatment
# 5. MTX - methotrexate use at baseline
# 6. AZA - azathioprine use at baseline
# 7. cyclosporine - cyclosporine use at baseline
# 8. leflunomide - leflunomide use at baseline
# 9. SSZ - sulfasalazine use at baseline
# 10. HCQ - hydroxychloroquine use at baseline
# 11. myocrisin - myocrisin use at baseline

# Duplicate row from study_id 7034 - removed
treatments <- read_dta_with_factors("pt_drugcourse.dta") %>% 
  select(study_id, dose, frequency, MTX, AZA, cyclosporine,
         leflunomide, SSZ, HCQ, myocrisin) %>% distinct

# Preprocess response dataset
# 
# Based on the data schema and eyeballing these are the features we are
# interested in.
#
# 1. study_id - shared key between datasets to link each patients enrollment
# 2. biologic - enumeration for biologic started on treatment
# 3. dose - dose of biologic treatment
# 4. freqeuncy - frequency of biologic treatment
# 5. das_score0 - das score at baseline / 0 months
# 6. das_score3 - das score at 3 months after treatment
# 7. das_score6 - das score at 6 months after treatment
# 8. das_score12 - das score at 12 months after treatment
# 9. psarc_tend0,3,6,12 - tender joints at 0,3,6,12 months after treatment
# 10. psarc_swol0,3,6,12 - swollen joints at 0,3,6,12 months after treatment
# 11. psarc_phys_global0,3,6,12 - physician global assessment at 0,3,6,12 months
# 12. psarc_pat_global0,3,6,12 - patient global assessment at 0,3,6,12 months
# 13. psarc_3/6/12month - binary value for whether psarc score improved
# 14. Also compute eular response at 3,6,12 month

response <- read_dta_with_factors("pt_psarc_das_wide.dta")
response <- response %>% 
  select(study_id, das_score0,
         das_score3, das_score6, das_score12, psarc_tend0,
         psarc_swol0, psarc_phys_global0, psarc_pat_global0, psarc_tend3,
         psarc_swol3, psarc_phys_global3, psarc_pat_global3, psarc_tend6,
         psarc_swol6, psarc_phys_global6, psarc_pat_global6, psarc_tend12,
         psarc_swol12, psarc_phys_global12, psarc_pat_global12,
         psarc_3month, psarc_6month, psarc_12month) %>%
  mutate(eular_3month=eular_response(das_score0, das_score3),
         eular_6month=eular_response(das_score0, das_score6),
         eular_12month=eular_response(das_score0, das_score12)) %>%
  mutate(response_3month=composite_response(eular_3month, psarc_3month),
         response_6month=composite_response(eular_6month, psarc_6month),
         response_12month=composite_response(eular_12month, psarc_12month))

das.subs <- read_dta_with_factors("change_das_wide_subcomponents.dta") %>% 
  select(study_id, time_point, das_tend, das_swol, das_crp, das_pat_global) %>% 
  pivot_wider(values_from=c(das_tend, das_swol, das_crp, das_pat_global), 
              names_from=time_point, names_sep="") %>%
  rename_with(function(x) {gsub("das", "dassub", x)})

# Combine datasets
combined <- patients %>% left_join(baseline, by="study_id") %>% 
  left_join(demographics, by="study_id") %>% 
  left_join(caspar, by="study_id") %>%
  left_join(treatments, by=c("study_id")) %>% 
  left_join(response, by=c("study_id")) %>%
  left_join(das.subs, by=c("study_id"))
# Replace NA place holders with actual NA values
# For total_dapsa_baseline - 999 seems to be NA place holder
# For gender "" seems to be place holder for NA
# For systolic and diastolic 999 or more seems to be place holder for NA
# For crp_baseline >999 values seen and likely NA
# alcohol units had insanely high values for 1 patient likely becauase of some 9999 somewhere
# current_dmard 9 is a placeholder for NA
# For race 99 is a NA value
combined <- combined %>% mutate(total_dapsa_baseline=ifelse(total_dapsa_baseline >= 999, NA, total_dapsa_baseline),
                                current_dmard=ifelse(current_dmard==9, NA, current_dmard),
                                systolic=ifelse(systolic >= 999, NA, systolic),
                                diastolic=ifelse(diastolic >= 999, NA, diastolic),
                                alcohol_units_per_week_baseline=ifelse(alcohol_units_per_week_baseline >= 99, NA, alcohol_units_per_week_baseline),
                                crp_baseline=ifelse(crp_baseline >= 999, NA, crp_baseline),
                                gender=factor(gender, levels=c("F","M")),
                                race=factor(race, levels=levels(race)[levels(race) != 99]),
                                marital=factor(marital, levels=levels(marital)[levels(marital) != 9]))

# Some decisions on missingness and inclusion criteria
# 1. Excluding those with only psoriasis but no arthritis
# 2. Treating all NA values in comorbidities as no comorbidity even in
#    unit missingness

#combined <- combined %>% mutate(across(starts_with("comorb"), ~factor(ifelse(is.na(.), 0, .))))
combined <- combined %>% filter((diagnosis != "psoriasis") | (is.na(diagnosis)))

# Exclude patients who withdrew from study
withdrawn <- c(1020, 1026, 2009, 2013, 2016, 2059, 2062, 2065, 3010, 4002, 4029,
               4035, 4044, 4049, 4059, 4070, 6011, 6035, 6043, 7015, 7038, 9002,
               10001, 10020, 10031, 10032, 11036, 13001, 13002, 13003, 13005, 13006,
               13010, 15001, 15002, 2006, 21003, 22011, 26003, 28007, 30001, 30004,
               1070, 2070, 2072, 7047, 13011, 20006, 20063)

# Exclude patients who do not have at least one response recording in each outcome

combined <- combined %>% rowwise() %>% summarise(das=sum(is.na(c_across(starts_with("das_score")))),
                                                 tend=sum(is.na(c_across(starts_with("psarc_tend")))),
                                                 swol=sum(is.na(c_across(starts_with("psarc_swol")))),
                                                 pat=sum(is.na(c_across(starts_with("psarc_pat")))),
                                                 phys=sum(is.na(c_across(starts_with("psarc_phys")))),
                                                 study_id=study_id) %>% ungroup %>% 
  filter((das < 4) & (tend < 4) & (swol < 4) & (pat < 4) & (phys < 4) & !(study_id %in% withdrawn)) %>% 
  left_join(combined, by="study_id") %>% select(-c(das, tend, swol, pat, phys)) %>%
  filter(biologic != "MTX")

combined <- combined %>% mutate(bmi=weight/height/height * 10000)

# Add in comorbidity data
combined.na <- combined %>% left_join(comorbidities.na, by="study_id")
combined <- combined %>% left_join(comorbidities, by="study_id")

# remove re-enrolled individuals
dups <- c(2020, 2035, 4018, 4017, 7005, 7058, 7054, 11013, 11029, 11016, 11032, 33015)

write_dta(combined, "OUTPASS_baseline_comorb_treat_response_cleaned.dta")
write_dta(combined[!(combined$study_id %in% dups), ], "OUTPASS_baseline_comorb_treat_response_cleaned_no_reenrollment.dta")
