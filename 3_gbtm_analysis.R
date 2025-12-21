library(haven)
library(tidyverse)
library(ggplot2)
library(purrr)
library(nnet)
library(gridExtra)
library(qvalue)
library(mice)

# Set wd
setwd("Z:/OUTPASS/Projects/David_Chong/OUTPASS_comorbidity_manuscript_submission")

# load helper functions
source("script/helpers.R")

lr <- function(df) {
  response <- df %>% select(c(starts_with("comorb"), "group")) %>% 
    filter(!is.na(group))
  columns <- colnames(response)
  no_variance <- response %>% summarise(across(everything(), ~sum(as.numeric(.)-1))) == 0
  columns <- c(columns[!no_variance], "group")
  response <- response %>% select(columns)
  multinom(as.formula("group ~ ."), data=response)
}

save_lr <- function(result, tag) {
  aic <- c()
  coeff <- summary(result)$coefficients 
  if (is.null(nrow(coeff))) {
    coeff <- coeff %>% as.data.frame %>% t
    errs <- summary(result)$standard.errors %>% as.data.frame %>% t
    z_scores <- coeff / errs
    p_values <- 2 * (1-pnorm(abs(z_scores)))
  }
  else {
    coeff <- summary(result)$coefficients
    errs <- summary(result)$standard.errors
    z_scores <- coeff / errs
    p_values <- 2 * (1-pnorm(abs(z_scores)))
  }
  k <- nrow(coeff)
  w <- ncol(coeff)
  g <- c(unlist(lapply(seq(1, k), function(x) {rep(x+1, w)})))
  out <- list("group"=g)
  out[["Coefficient"]] <- rep(colnames(coeff), k)
  out[["Estimate"]] <- c(unlist(lapply(seq(1, k), function(x) {coeff[x,] %>% as.vector})))
  out[["Std.Err"]] <- c(unlist(lapply(seq(1, k), function(x) {errs[x,] %>% as.vector})))
  out[["Z"]] <- c(unlist(lapply(seq(1, k), function(x) {z_scores[x,] %>% as.vector})))
  out[["P"]] <- c(unlist(lapply(seq(1, k), function(x) {p_values[x,] %>% as.vector})))
  out <- out %>% as.data.frame %>% mutate("Odds"=exp(Estimate))
  write.csv(out, paste0("outputs/3_multitraj_", tag, "_lr.csv"))
  aic <- c(aic, (result %>% summary)$AIC)
  write.csv(data.frame(list("model"=tag, "aic"=aic)),
            paste0("outputs/3_", tag, "_lr_model_aics.csv"))
}

# Extract groups from gbtm
plot.traj.groups <- function(tag, ts.vars, ts.names) {
  fns <- list.files(path="../outputs/gbtm")
  fns <- paste0("../outputs/gbtm/", fns[grep(tag, fns)])
  dfs <- lapply(fns, function(x) {
    read_dta_with_factors(x) %>% rename(group=!!sym("_traj_Group"))
  })
  fns <- sapply(fns, function(x){gsub(".dta", "", gsub("../outputs/gbtm/", "", x))})
  
  for(i in seq(1,length(fns))) {
    fn <- fns[i]
    df <- dfs[[i]]
    model <- lr(df)
    save_lr(model, fn)
    groups <- df %>% select(study_id, group)
    long_df <- get_long_responses(df, ts.vars) %>% inner_join(groups, by="study_id")
    
    group_plots <- list()
    for (i in seq(length(ts.vars))) {
      ts <- ts.vars[i]
      ts.name <- ts.names[i]
      p <- long_df %>% group_by(month, group) %>% 
        summarise(mean=mean(!!sym(ts), na.rm=T),
                  n=sum(!is.na(!!sym(ts))),
                  sd=sd(!!sym(ts)/sqrt(n), na.rm=T),
                  stderr=sd,
                  y_min=mean-stderr*1.96,
                  y_max=mean+stderr*1.96) %>%
        ggplot(aes(x=month, y=mean, group=as.factor(group))) + 
        geom_ribbon(aes(ymin=y_min, ymax=y_max, 
                        fill=as.factor(group),
                        alpha=0.1)) +
        geom_line(linewidth=0.25) + labs(x="month", y=ts) + 
        geom_text(aes(label=paste0("n=", n), x=month, y=mean), size=3) +
        guides(alpha="none", fill=guide_legend(title="Group")) + 
        theme(legend.key.size=unit(0.1, "cm"), text=element_text(size=8), legend.margin=margin(t=-25)) +
        labs(y=ts.names[i])
      group_plots <- append(group_plots, list(p))
    }
    combined <- grid.arrange(grobs=group_plots, ncol=2)
    ggsave(paste0("outputs/3_", tag, "_", fn, "_gbtm_groups.png"), units="in", width=7, height=7, plot=combined)
  }
}

psarc.ts <- c("psarc_tend", "psarc_swol", "psarc_pat_global",
              "psarc_phys_global")
psarc.names <- c("Tender Joint Count", "Swollen Joint Count", "Patient Global Assessment", "Physician Global Assessment")
das.ts <- c("dassub_tend", "dassub_swol", "dassub_crp", "dassub_pat_global")
das.names <- c("Tender Joint Count", "Swollen Joint Count", "CRP", "Patient Global Assessment")

plot.traj.groups("psarc_best", psarc.ts, psarc.names)
plot.traj.groups("das_best", das.ts, das.names)

# Narrow down on poly 1 group 2 as the most parsimonius model that isn't
# single group

# Generate count of comorbidities variable

best.lr <- function(tag, m, seed) {
  # Read in data
  df <- read_dta_with_factors(paste0("../outputs/gbtm/", tag, ".dta")) %>% 
    rename(group=!!sym("_traj_Group")) %>% rowwise() %>%
    mutate(comorb_count=sum(as.numeric(c_across(starts_with("comorb")))-1)) %>%
    ungroup %>% mutate(group=as.numeric(group)-1) %>%
    mutate(diagnosis=factor(ifelse(diagnosis == "0", NA, levels(diagnosis)[diagnosis])))
  
  # Summarise counts and percentage in each group
  df %>% group_by(group) %>% summarise(n=n(), male=sum(gender=="M", na.rm=T), 
                                       male.perc=male/n, female=sum(gender=="F", na.rm=T), 
                                       female.perc=female/n, 
                                       current.smoker=sum(smoking_status=="current smoker", na.rm=T), 
                                       current.smoker.perc = current.smoker/n, 
                                       ex.smoker=sum(smoking_status=="ex-smoker", na.rm=T), 
                                       ex.smoker.perc = ex.smoker/n, 
                                       never.smoked=sum(smoking_status=="never smoked", na.rm=T), 
                                       never.smoked.perc=never.smoked/n, 
                                       current.dmard=sum(current_dmard==1, na.rm=T), 
                                       current.dmard.perc=current.dmard/n, 
                                       no.dmard=sum(current_dmard==0, na.rm=T), 
                                       no.dmard.perc=no.dmard/n, 
                                       age.mean=mean(age_at_treatment, na.rm=T), 
                                       age.std=sd(age_at_treatment, na.rm=T), 
                                       age.n=sum(!is.na(age_at_treatment)), 
                                       age.perc=age.n/n, 
                                       alcohol.mean=mean(alcohol_units_per_week_baseline, na.rm=T), 
                                       alcohol.std=sd(alcohol_units_per_week_baseline, na.rm=T), 
                                       alcohol.n=sum(!is.na(alcohol_units_per_week_baseline)), 
                                       alcohol.perc=alcohol.n/n, 
                                       dapsa.mean=mean(total_dapsa_baseline, na.rm=T), 
                                       dapsa.std=sd(total_dapsa_baseline, na.rm=T), 
                                       dapsa.n=sum(!is.na(total_dapsa_baseline)), 
                                       dapsa.perc=dapsa.n/n, 
                                       crp.mean=mean(crp_baseline, na.rm=T), 
                                       crp.std=sd(crp_baseline, na.rm=T), 
                                       crp.n=sum(!is.na(crp_baseline)), 
                                       crp.perc=crp.n/n, 
                                       bmi.mean=mean(weight / height / height * 10000, na.rm=T), 
                                       bmi.std=sd(weight / height / height * 10000, na.rm=T), 
                                       bmi.n=sum(!is.na(weight) & !is.na(height)), 
                                       bmi.perc=bmi.n/n, 
                                       adalimumab=sum(biologic == "Adalimumab", na.rm=T), 
                                       adalimumab.perc=adalimumab/n, 
                                       etanercept=sum(biologic == "Etanercept", na.rm=T), 
                                       etanercept.perc=etanercept/n, 
                                       infliximab=sum(biologic == "Infliximab", na.rm=T), 
                                       infliximab.perc=infliximab/n, 
                                       upadacitinib=sum(biologic == "Upadacitinib", na.rm=T), 
                                       upadacitinib.perc=upadacitinib/n,
                                       golimumab=sum(biologic == "Golimumab", na.rm=T), 
                                       golimumab.perc=golimumab/n, 
                                       certolizumab=sum(biologic == "Certolizumab", na.rm=T), 
                                       certolizumab.perc=certolizumab/n, 
                                       ustekinumab=sum(biologic == "Ustekinumab", na.rm=T), 
                                       ustekinumab.perc=ustekinumab/n, 
                                       secukinumab=sum(biologic == "Secukinumab", na.rm=T), 
                                       secukinumab.perc=secukinumab/n, 
                                       tofacitinib=sum(biologic == "Tofacitinib", na.rm=T), 
                                       tofacitinib.perc=tofacitinib/n, 
                                       apremilast=sum(biologic == "Apremilast", na.rm=T), 
                                       apremilast.perc=apremilast/n, 
                                       ixekizumab=sum(biologic == "Ixekizumab", na.rm=T), 
                                       ixekizumab.perc=ixekizumab/n, 
                                       biologic.other=sum(biologic=="other", na.rm=T),
                                       biologic.other.perc=biologic.other/n,
                                       mtx=sum(MTX, na.rm=T), 
                                       mtx.perc=mtx/n, aza=sum(AZA, na.rm=T), 
                                       aza.perc=aza/n, 
                                       leflunomide=sum(leflunomide, na.rm=T), 
                                       leflunomide.perc=leflunomide/n, 
                                       hcq=sum(HCQ, na.rm=T), 
                                       hcq.perc=hcq/n, 
                                       ssz=sum(SSZ, na.rm=T), 
                                       ssz.perc=ssz/n, 
                                       cyc=sum(cyclosporine, na.rm=T), 
                                       cyc.perc=cyc/n,
                                       myo=sum(myocrisin, na.rm=T),
                                       myo.perc=myo/n,
                                       hypertension=sum(comorb_bp==1, na.rm=T), 
                                       hypertension.perc=hypertension/n, 
                                       angina=sum(comorb_angina==1, na.rm=T), 
                                       angina.perc=angina/n,
                                       myocardial.infarction=sum(comorb_mi==1, na.rm=T), 
                                       myocardial.infarction.perc=myocardial.infarction/n, 
                                       heart.failure=sum(comorb_hf==1, na.rm=T), 
                                       heart.failure.perc=heart.failure/n, 
                                       stroke=sum(comorb_stroke==1, na.rm=T), 
                                       stroke.perc=stroke/n, 
                                       epilepsy=sum(comorb_epil==1, na.rm=T), 
                                       epilepsy.perc=epilepsy/n, 
                                       asthma=sum(comorb_asthma==1, na.rm=T), 
                                       asthma.perc=asthma/n, 
                                       copd=sum(comorb_copd==1, na.rm=T), 
                                       copd.perc=copd/n, 
                                       pud=sum(comorb_pud==1, na.rm=T), 
                                       pud.perc=pud/n, 
                                       liver=sum(comorb_liver==1, na.rm=T), 
                                       liver.perc=liver/n, 
                                       renal=sum(comorb_renal==1, na.rm=T), 
                                       renal.perc=renal/n, 
                                       tb=sum(comorb_tb==1, na.rm=T), 
                                       tb.perc=tb/n, dm=sum(comorb_dm==1, na.rm=T), 
                                       dm.perc=dm/n, tsh=sum(comorb_tsh==1, na.rm=T), 
                                       tsh.perc=tsh/n, dep=sum(comorb_dep==1, na.rm=T), 
                                       dep.perc=dep/n, 
                                       cancer=sum(comorb_cancer==1, na.rm=T), 
                                       cancer.perc=cancer/n, 
                                       pneumonia=sum(comorb_pneum==1, na.rm=T), 
                                       pneumonia.perc=pneumonia/n, 
                                       comorb.count.mean=mean(comorb_count, na.rm=T), 
                                       comorb.count.std=sd(comorb_count, na.rm=T), 
                                       comorb.count.n=sum(!is.na(comorb_count)), 
                                       comorb.count.perc=comorb.count.n/n) %>% t %>%
    write.csv(paste0("outputs/3_", tag, "_variable_comparison.csv"))
  
  # Perform imputation and logistic regressions
  categorical <- df %>% select(starts_with("comorb")) %>% 
    select(-c(comorb_ms, comorb_count)) %>% colnames
  categorical <- c(categorical, "gender", "diagnosis", "biologic", "smoking_status", "AZA",
                   "cyclosporine", "HCQ", "leflunomide", "MTX", "SSZ",
                   "myocrisin")
  continuous <- c("age_at_treatment", "bmi", "crp_baseline", "total_dapsa_baseline",
                  "alcohol_units_per_week_baseline")
  response <- df %>% select(starts_with("psarc"), starts_with("das"), starts_with("response")) %>% colnames
  
  indep_vars <- paste(c(categorical, continuous), collapse=" + ")
  pred_df <- df %>% mutate(bmi=weight/height/height*10000) %>% 
    select(all_of(c(categorical, continuous, "group", response)))
  imputed_dfs <- mice(pred_df, m=m, seed=seed)
  
  # Do individual LRs first
  individual.lrs <- lapply(c(categorical, continuous), function(x) {
    models <- with(imputed_dfs,
                   glm(as.formula(paste0("group ~ ", x)), family=binomial))
    results <- summary(pool(models)) %>% select(term, p.value, estimate, std.error)
    results[seq(2, nrow(results)), ]
  }) %>% bind_rows %>% mutate(odds=exp(estimate), 
                              lower.conf.95=exp(estimate - 1.96 * std.error), 
                              eupper.conf.95=exp(estimate + 1.96 * std.error))
  
  mt_correction <- qvalue(individual.lrs$p.value, fdr.level=0.05)
  mt_correction <- cbind(mt_correction$pvalues, mt_correction$qvalues)
  colnames(mt_correction) <- c("p", "q")
  mt_correction <- data.frame(mt_correction) %>% mutate(fdr.0.05=(q < 0.05) & (p < 0.05))
  individual.lrs <- bind_cols(individual.lrs, mt_correction)
  write.csv(individual.lrs, paste0("outputs/3_", tag, "_individual_mt_corrected.csv"))
  
  # Do combined LR
  models <- with(imputed_dfs,
                 glm(as.formula(paste0("group ~ ", indep_vars)), family=binomial))
  results <- summary(pool(models)) %>% select(term, p.value, estimate, std.error)
  results <- results %>% mutate(odds=exp(estimate), sig=p.value < 0.05,
                                lower.conf.95=exp(estimate - 1.96 * std.error), 
                                upper.conf.95=exp(estimate + 1.96 * std.error))
  write.csv(results, paste0("outputs/3_", tag, "_lr_all_vars.csv"))
}

plot.response.prop <- function(df.tag) {
  df <- read_dta_with_factors(paste0("../outputs/gbtm/", df.tag, ".dta")) %>% 
    rename(group=!!sym("_traj_Group")) %>% rowwise() %>%
    mutate(comorb_count=sum(as.numeric(c_across(starts_with("comorb")))-1)) %>%
    ungroup %>% mutate(group=as.numeric(group)-1) %>%
    mutate(diagnosis=factor(ifelse(diagnosis == "0", NA, levels(diagnosis)[diagnosis])))
  
  psarc.responses <- df %>% select(study_id, paste0("psarc_", paste0(c(3, 6, 12), "month"))) %>% 
    pivot_longer(starts_with("psarc")) %>% rename(month=name, psarc.response=value) %>% 
    mutate(month=gsub("month", "", gsub("psarc_", "", month)) %>% factor(c("0", "3", "6", "12")))
  
  eular.responses <- df %>% select(study_id, paste0("eular_", paste0(c(3, 6, 12), "month"))) %>% 
    pivot_longer(starts_with("eular")) %>% rename(month=name, eular.response=value) %>% 
    mutate(month=gsub("month", "", gsub("eular_", "", month)) %>% factor(c("0", "3", "6", "12")))
  
  groups <- df %>% select(study_id, group) %>% mutate(group=group+1)
  
  combined <- psarc.responses %>% left_join(eular.responses, by=c("study_id", "month")) %>%
    left_join(groups, by="study_id")
  
  # Plot overall response
  group_plots <- list()
  
  p <- combined %>% group_by(month, group) %>% 
    summarise(n=sum(!is.na(psarc.response)), response.prop=sum(psarc.response=="improve", na.rm=T)/ifelse(sum(!is.na(psarc.response)) == 0, 1, sum(!is.na(psarc.response)))) %>%
    ggplot(aes(x=month, y=response.prop, group=as.factor(group), color=as.factor(group))) + geom_line(linewidth=0.25) + 
    geom_text(aes(label=paste0("n=", n), x=month, y=response.prop), size=3) +
    labs(x="month", y="Proportion of PsARC response") + guides(alpha="none", color=guide_legend(title="Group")) + 
    theme(legend.key.size=unit(0.1, "cm"), text=element_text(size=8), legend.margin=margin(t=-25))
  group_plots <- append(group_plots, list(p))
  
  p <- combined %>% group_by(month, group) %>% 
    summarise(n=sum(!is.na(eular.response)), response.prop=sum(eular.response!="no response", na.rm=T)/ifelse(sum(!is.na(eular.response)) == 0, 1, sum(!is.na(eular.response)))) %>%
    ggplot(aes(x=month, y=response.prop, group=as.factor(group), color=as.factor(group))) + geom_line(linewidth=0.25) + 
    geom_text(aes(label=paste0("n=", n), x=month, y=response.prop), size=3) +
    labs(x="month", y="Proportion of EULAR response") + guides(alpha="none", color=guide_legend(title="Group")) + 
    theme(legend.key.size=unit(0.1, "cm"), text=element_text(size=8), legend.margin=margin(t=-25))
  group_plots <- append(group_plots, list(p))
  
  out.plot <- grid.arrange(grobs=group_plots, ncol=1)
  ggsave(paste0("outputs/3_", df.tag, "_proportion_response.png"), units="in", width=7, height=7, plot=out.plot)
}
psarc.tag <- "psarc_best_poly_1_group_2"
das.tag <- "das_best_poly_1_group_2"

psarc.response.cols <- sapply(c("psarc_tend", "psarc_swol", "psarc_phys_global", "psarc_pat_global"), function(x) {paste0(x, c(0, 3, 6, 12))})
das.response.cols <- sapply(c("dassub_tend", "dassub_swol", "dassub_crp", "dassub_pat_global"), function(x) {paste0(x, c(0, 3, 6, 12))})

m <- 50
seed <- 23402

best.lr(psarc.tag, m, seed)
best.lr(das.tag, m, seed)

plot.response.prop(psarc.tag)
plot.response.prop(das.tag)