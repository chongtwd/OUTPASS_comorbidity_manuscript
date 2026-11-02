######################################
# To be run after 1_preprocessing.R #
######################################
library(haven)
library(tidyverse)
library(corrplot)

# Set wd
setwd("Z:/OUTPASS/Projects/David_Chong/OUTPASS_comorbidity_manuscript_submission")

# load helper functions
source("script/helpers.R")

describe.data <- function(source_file, tag) {
  # Load data
  df <- read_dta_with_factors(source_file)
  
  # First look into proportion of missing values per feature
  abs_na <- df %>% summarise(across(everything(), ~sum(is.na(.)))) %>% t
  prop_na <- df %>% summarise(across(everything(), ~sum(is.na(.)) / count(df))) %>% t
  na_table <- cbind(abs_na, prop_na, rep(count(df), nrow(abs_na)))
  colnames(na_table) <- c("number_of_missing_values", 
                          "proportion_of_missing_values",
                          "number_of_patients_enrolled")
  write.csv(na_table, paste0("outputs/2_dataset_missingness_table", tag, ".csv"))
  
  # Then look at proportion of patients with full psarc or das response
  get_series_missingness <- function(df, stem) {
    # Function to compute number of study_ids with incomplete
    # response series and proportion of the series that is missing
    series <- df %>% select(starts_with(stem))
    out <- series %>% rowwise() %>% summarise(sum(is.na(c_across()))) %>%
      table %>% tibble %>% rename(!!stem:=".")
    return(out)
  }
  response_vars <- c("das_score", "dassub_tend", "dassub_swol", "dassub_crp",
                     "dassub_pat_global", "psarc_tend", "psarc_swol", "psarc_phys", 
                     "psarc_pat")
  response_series <- sapply(response_vars, 
                            function(x) {
                              get_series_missingness(df, x)
                            }) %>% bind_rows %>% t
  response_series <- cbind(seq(0,4), response_series)
  colnames(response_series) <- c("number_of_missing_values", response_vars)
  write.csv(response_series, paste0("outputs/2_response_series_missingness", tag, ".csv"))
  
  # Count categorical variables except for comorbidities
  categorical_vars <- c("gender", "race", "diagnosis", "smoking_status",
                        "MTX", "AZA", "cyclosporine", "leflunomide",
                        "SSZ", "HCQ", "myocrisin", "marital", "centre_id",
                        "casp_current", "casp_previous", "casp_family",
                        "casp_nail", "casp_rf_neg", "casp_dactylitis",
                        "casp_bone", "casp_inf_art_dis", "axial_disease",
                        "psarc_3month", "psarc_6month", "psarc_12month",
                        "eular_3month", "eular_6month", "eular_12month")
  categorical_table <- lapply(categorical_vars, 
                              function(x) {count_categorical(df, x)}) %>% 
    bind_rows
  write.csv(categorical_table, paste0("outputs/2_baseline_categorical_summary", tag, ".csv"))
  
  # Summarise continuous variables
  continuous_vars <- c("age_at_treatment", "height", "weight", "bmi", "systolic",
                       "diastolic", "crp_baseline", "total_dapsa_baseline",
                       "alcohol_units_per_week_baseline")
  
  lapply(continuous_vars, function(x) {summarise_continuous_normal(df, x)}) %>% 
    bind_rows %>% write.csv(paste0("outputs/2_baseline_continuous_summary", tag, ".csv"))
  
  # Comorbidity counts
  comorb_abs <- df %>% select(starts_with("comorb")) %>% 
    summarise(across(everything(), ~sum(as.numeric(.), na.rm=T))) %>% t
  comorb_prop_all <- comorb_abs / nrow(df)
  comorb_na <- df %>% select(starts_with("comorb")) %>% 
    mutate(across(everything(), ~as.numeric(.))) %>% rowwise() %>% 
    summarise(sum(is.na(c_across())))
  comorb_prop_nonna <- comorb_abs / (nrow(df) - sum(comorb_na))
  comorb_stats <- cbind(comorb_abs, comorb_prop_nonna, 
                        rep(nrow(df) - sum(comorb_na), nrow(comorb_abs)),
                        comorb_prop_all, rep(nrow(df), nrow(comorb_abs)))
  colnames(comorb_stats) <- c("abs_occurences", "prop_occurences_nonna",
                              "nonna_count", "prop_occurences_all", "all_count")
  write.csv(comorb_stats, paste0("outputs/2_comorb_counts", tag, ".csv"))
  
  # Generate comorbidity correlation heatmap
  png(paste0("outputs/2_comorb_correlation_heatmap", tag, ".png"), res=300, pointsize=4)
  df %>% select(starts_with("comorb")) %>% drop_na %>% 
    mutate(across(everything(), ~as.numeric(.)-1)) %>% cor %>% 
    corrplot(method="color")
  dev.off()
  
  # For different biologic treatments
  df %>% group_by(biologic, dose, frequency) %>% count %>% write.csv(paste0("outputs/2_treatment_permutations", tag, ".csv"))
  
  # Look at response correlation
  png(paste0("outputs/2_response_correlation_", tag, ".png"), res=300, pointsize=4)
  responses_mat <- df %>% select(starts_with("das") | starts_with("psarc_tend") |
                                   starts_with("psarc_swol") | starts_with("psarc_pat") |
                                   starts_with("psarc_phys")) %>% 
    rowwise() %>% mutate(complete=sum(is.na(c_across())) == 0) %>% 
    filter(complete) %>% select(-complete)
  responses_mat %>% cor %>% corrplot(method="color")
  dev.off()
  
  responses_mat <- responses_mat %>%
    select(c(paste0("das_score", c("0", "3", "6", "12")),
             paste0("psarc_tend", c("0", "3", "6", "12")),
             paste0("psarc_swol", c("0", "3", "6", "12")),
             paste0("psarc_pat_global", c("0", "3", "6", "12")),
             paste0("psarc_phys_global", c("0", "3", "6", "12"))))
  
  responses_mat <- array(as.matrix(responses_mat), dim=c(118, 4, 5))
  
  axes <- c("das_score", "psarc_tend", "psarc_swol", "psarc_pat_global", 
            "psarc_phys_global")
  
  response_cor <- apply(responses_mat, 1, cor) %>% as_tibble %>% 
    rowwise() %>% summarise(mean=mean(c_across(), na.rm=T)) %>% 
    mutate(sd=apply(responses_mat, 1, cor) %>% as_tibble %>% 
             rowwise() %>% summarise(sd=sd(c_across(), na.rm=T)),
           row=rep(axes, 5), col=rep(axes, 5) %>% array(dim=c(5,5)) %>% t %>% as.vector)
  
  p <- response_cor %>% ggplot(aes(x=row, y=col, fill=sd$sd)) + geom_tile() + 
    geom_text(aes(label=trunc(mean * 100) / 100), color="white") +
    labs(x="", y="", title="Mean correlation of response series", size=1) + 
    theme(axis.text.x = element_text(angle = 45, hjust=1), title=element_text(size=8, face="bold"))
  
  ggsave(paste0("outputs/2_response_intrapatient_correlation", tag, ".png"), plot=p, units="in", width=7, height=7, dpi=300)
  
  # Look at binary response concordance
  df %>% select(starts_with("eular") | (starts_with("psarc") & ends_with("month"))) %>%
    select(contains("3month")) %>% rowwise() %>% 
    mutate(complete=sum(is.na(c_across())) == 0) %>% filter(complete) %>% 
    select(-complete) %>% table %>% write.csv(paste0("outputs/2_binary_response_3month", tag, ".csv"))
  
  df %>% select(starts_with("eular") | (starts_with("psarc") & ends_with("month"))) %>%
    select(contains("6month")) %>% rowwise() %>% 
    mutate(complete=sum(is.na(c_across())) == 0) %>% filter(complete) %>% 
    select(-complete) %>% table %>% write.csv(paste0("outputs/2_binary_response_6month", tag, ".csv"))
  
  df %>% select(starts_with("eular") | (starts_with("psarc") & ends_with("month"))) %>%
    select(contains("12month")) %>% rowwise() %>% 
    mutate(complete=sum(is.na(c_across())) == 0) %>% filter(complete) %>% 
    select(-complete) %>% table %>% write.csv(paste0("outputs/2_binary_response_12month", tag, ".csv"))
  
}

describe.data("../data_clean/OUTPASS_baseline_comorb_treat_response_cleaned.dta", "")
#describe.data("../data_clean/OUTPASS_baseline_comorb_treat_response_cleaned_no_reenrollment.dta", "_no_reenrollment")
