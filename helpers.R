library(haven)
library(data.table)
library(cluster)
library(fpc)

read_dta_with_factors <- function(x) {
  #' Convenience function to help load labeled inputs as factors
  #'
  #' @params x - path to the dta file to be read
  read_dta(x) %>% 
    mutate_if(function(x){"haven_labelled" %in% class(x)}, as_factor)
}

eular_response <- function(before, after) {
  #' Computes eular response from DAS28 score according to eular criteria
  #' 
  #' @param before - variable containing the baseline DAS28 for comparison
  #' @param after - variable containing the current DAS28 for comparison
  delta <- before - after
  out <- rep("no response", length(after))
  out[(delta > 0.6) & (delta <= 1.2) & (after <=5.1)] <- "moderate response"
  out[delta > 1.2] <- "moderate response"
  out[(delta > 1.2) & (after <= 3.2)] <- "good response"
  out[is.na(delta)] <- NA
  factor(out, levels=c("no response", "moderate response", "good response"))
}

composite_response <- function(eular, psarc) {
  #' Computes a composite response score from eular and psarc
  #' If either one is not a NA value, then it will be used
  #' Moderate response and above used for eular
  #' 
  #' @param - variable containing the eular response
  #' @param - variable containing the psarc response
  eular_response <- (eular == "moderate response") | (eular == "good response")
  psarc_response <- psarc == "improve"
  eular_response | psarc_response
}

count_categorical <- function(df, feature, levels_as_character=T) {
  #' Counts categorical variables as factors and returns value counts
  #' 
  #' @param df - tibble to count over
  #' @param feature - the categorical feature name to count over
  #' @param levels_as_character - whether to return the value counts
  #'                              as character or factor
  out <- df %>% group_by(!!sym(feature)) %>% count
  out <- out %>% mutate(feature=feature, .before=!!sym(feature))
  out <- out %>% mutate(complete.prop=n/nrow(df))
  out <- out %>% rename(levels=!!sym(feature))
  if(levels_as_character) out %>% mutate(levels=as.character(levels))
  else out
}

summarise_continuous_normal <- function(df, feature) {
  #' Summarises continuous variables using mean and standard deviation
  #' 
  #' @param df - tibble to compute summary statistics on
  #' @param feature - continuous feature to compute summary statistics on
  df %>% summarise(feature=feature, 
                   mean=mean(!!sym(feature), na.rm=T), 
                   std=sd(!!sym(feature), na.rm=T),
                   median=median(!!sym(feature), na.rm=T),
                   percentile.25=quantile(!!sym(feature), probs=c(0.25), na.rm=T),
                   percentile.75=quantile(!!sym(feature), probs=c(0.75), na.rm=T),
                   n=nrow(df) - sum(is.na(!!sym(feature))),
                   complete.prop=sum(!is.na(!!sym(feature)))/n)
}

get_long_responses <- function(df, series) {
  #' Function to convert the response time series into long format
  #' Converts das_score and psarc
  #' 
  #' @param df - dataframe containing the outpass data
  #' @param series - variables to count as timeseries
  
  long_series <- lapply(series, function(s) {
    df %>% select(c(study_id, starts_with(s))) %>% 
      pivot_longer(starts_with(s)) %>%
      rename(month=name, !!sym(s):=value) %>% 
      mutate(month=gsub(s, "", month) %>% factor(c("0", "3", "6", "12")))
  }) %>% reduce(inner_join, by=c("study_id", "month"))
  long_series
}