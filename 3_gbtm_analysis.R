library(haven)
library(tidyverse)
library(ggplot2)
library(purrr)
library(nnet)
library(gridExtra)
library(qvalue)
library(mice)
library(RColorBrewer)
library(pracma)
library(lemon)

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
plot.traj.groups <- function(tag, tag2, ts.vars, ts.names, ts.lims, group.prefix, plot.lim=3, plot.raw=T, plot.mean=T, plot.traj=T, plot.leg=T) {
  quality <- read_dta_with_factors(paste0("../outputs/gbtm/", tag, "_gbtmsearch", tag2, ".dta"))
  grp.props <- list()
  for(d in seq(1, 3)) {
    for(k in seq(1, 10)) {
      stem <- paste0(tag, "_k", k, "_d", d)
      fn <- paste0("../outputs/gbtm/", stem, "_grps", tag2, ".dta")
      df <- read_dta_with_factors(fn) %>% rename(group=!!sym("_traj_Group"))
      poly <- read_dta_with_factors(paste0("../outputs/gbtm/", stem, "_model_coefs", tag2, ".dta"))
      poly <- lapply(linspace(0, 12, 50), function(x) {
        poly %>% 
          transmute(group=group, var=gsub("*", "", var, fixed=T), month=x, across(starts_with("x"), ~ . * (x ** as.numeric(gsub("x", "", cur_column()))))) %>% 
          rowwise() %>% mutate(traj=sum(c_across(starts_with("x")))) %>% ungroup}) %>% 
        bind_rows
      groups <- df %>% select(study_id, group)
      long_df <- get_long_responses(df, ts.vars) %>% inner_join(groups, by="study_id") %>% mutate(month=as.numeric(as.character(month)))
      grp.props <- append(grp.props, list(df %>% select(group) %>% table))
      means <- lapply(ts.vars, function(ts) {long_df %>% group_by(month, group) %>% 
          summarise(var=ts, mean=mean(!!sym(ts), na.rm=T),
                    n=sum(!is.na(!!sym(ts))),
                    sd=sd(!!sym(ts)/sqrt(n), na.rm=T),
                    stderr=sd,
                    y_min=mean-stderr*1.96,
                    y_max=mean+stderr*1.96)}) %>% bind_rows
      if (k <= plot.lim) {
        group_plots <- list()
        for (g in seq(k)) {
          row.plots <- lapply(seq(length(ts.vars)), function(i) {
            ts <- ts.vars[i]
            ts.name <- ts.names[i]
            poly_df <- poly %>% filter(var==ts, group==g)
            means_df <- means %>% filter(var==ts, group==g)
            legend.vals <- c()
            p <- ggplot(data=means_df, aes(x=month, group=group))
            if (plot.mean) {
              p <- p + geom_ribbon(aes(y=mean, ymin=y_min, ymax=y_max), fill="red", alpha=0.1) +
                geom_line(aes(y=mean, color="Mean"), linewidth=0.5 ) + 
                geom_text(aes(y=mean, label=paste0("n=", n)), size=3)
              legend.vals <- c(legend.vals, "Mean" = "red")
            }
            if(plot.raw) {
              p <- p + geom_line(data=long_df %>% filter(group==g), aes(x=month, y=!!sym(ts), group=as.factor(study_id), color="Individual"), alpha=0.05)
              legend.vals <- c(legend.vals, "Individual" = "black")
            }
            if(plot.traj) {
              p <- p + geom_smooth(formula= y ~ poly(x, d), data=long_df %>% filter(group==g), aes(x=month, y=!!sym(ts), color="Trajectory"), method="lm")
              legend.vals <- c(legend.vals, "Trajectory" = "blue")
            }
            p <- p + scale_x_continuous(name="month", breaks=c(0,3,6,9,12), limits=c(0, 13)) +
              scale_color_manual(name="", values=legend.vals) +
              theme(legend.position="hidden", plot.title=element_text(size=10)) + ylim(ts.lims[[ts]]) + xlab("")
            if(g == 1) p <- p + ggtitle(ts.name)
            else if(g == k) p <- p + xlab("month")
            if(i == 1) {
              prop <- df %>% group_by(group) %>% summarise(prop=round(n()/nrow(df), 2) * 100) %>% filter(group == g) %>% select(prop) %>% pull
              p <- p + ylab(paste0(group.prefix, g, " (", prop, "%)"))
            }
            else p <- p + ylab("")
          })
          group_plots <- append(group_plots, row.plots)
        }
        if (plot.leg) {
          leg <- g_legend(group_plots[[1]] + theme(legend.position="bottom"))
          combined <- grid.arrange(grobs=group_plots, bottom=leg, ncol=length(ts.vars))
        }
        else {
          combined <- grid.arrange(grobs=group_plots, ncol=length(ts.vars))
        }
        ggsave(paste0("outputs/3_", stem, "_gbtm_groups", tag2, ".png"), units="in", width=10, height=7, plot=combined, dpi=1200)
      }
    }
  }
  linear.bic <- quality %>% filter(degree == 1) %>% select(BIC) %>% pull
  linear.props <- sapply(grp.props[1:10], function(x) {c(x, rep(NA, 10-length(x)))})
  linear.props <- linear.props / max(linear.props, na.rm=T)
  colnames(linear.props) <- seq(10)
  png(paste0("outputs/3_", tag, "_linear_propbic", tag2, ".png"), res=1200, unit="in", width=7, height=7)
  barplot(linear.props, beside = FALSE, col=brewer.pal(10, "Blues"), ylab = "Proportion in trajectory", ylim=c(0,1), xlab = "Number of multitrajectory groups", las=1, main="Linear Trajectories")
  par(new=TRUE)
  plot(linear.bic, col="black", axes=FALSE, pch=16, ylab="", xlab = "")
  lines(linear.bic, col="black", lwd=2)
  axis(4, at = seq(min(linear.bic)-200, max(linear.bic)+200, 200), cex.axis=0.9)
  mtext("BIC", side = 4, line=4)
  par(mar=c(5,5,3,7))
  dev.off()
  
  quad.bic <- quality %>% filter(degree == 2) %>% select(BIC) %>% pull
  quad.props <- sapply(grp.props[11:20], function(x) {c(x, rep(NA, 10-length(x)))})
  quad.props <- quad.props / max(quad.props, na.rm=T)
  colnames(quad.props) <- seq(10)
  png(paste0("outputs/3_", tag, "_quad_propbic", tag2, ".png"), res=1200, unit="in", width=7, height=7)
  barplot(quad.props, beside = FALSE, col=brewer.pal(10, "Blues"), ylab = "Proportion in trajectory", ylim=c(0,1), xlab = "Number of multitrajectory groups", las=1, main="Quadratic Trajectories")
  par(new=TRUE)
  plot(quad.bic, col="black", axes=FALSE, pch=16, ylab="", xlab = "")
  lines(quad.bic, col="black", lwd=2)
  axis(4, at = seq(min(quad.bic)-200, max(quad.bic)+200, 200), cex.axis=0.9)
  mtext("BIC", side = 4, line=4)
  par(mar=c(5,5,3,7))
  dev.off()
  
  cubic.bic <- quality %>% filter(degree == 3) %>% select(BIC) %>% pull
  cubic.props <- sapply(grp.props[21:30], function(x) {c(x, rep(NA, 10-length(x)))})
  cubic.props <- cubic.props / max(cubic.props, na.rm=T)
  colnames(cubic.props) <- seq(10)
  png(paste0("outputs/3_", tag, "_cubic_propbic", tag2, ".png"), res=1200, unit="in", width=7, height=7)
  barplot(cubic.props, beside = FALSE, col=brewer.pal(10, "Blues"), ylab = "Proportion in trajectory", ylim=c(0,1), xlab = "Number of multitrajectory groups", las=1, main="Cubic Trajectories")
  par(new=TRUE)
  plot(cubic.bic, col="black", axes=FALSE, pch=16, ylab="", xlab = "")
  lines(cubic.bic, col="black", lwd=2)
  axis(4, at = seq(min(cubic.bic)-200, max(cubic.bic)+200, 200), cex.axis=0.9)
  mtext("BIC", side = 4, line=4)
  par(mar=c(5,5,3,7))
  dev.off()
}

psarc.ts <- c("psarc_tend", "psarc_swol", "psarc_pat_global",
              "psarc_phys_global")
psarc.names <- c("Tender Joint Count", "Swollen Joint Count", "Patient Global Assessment", "Physician Global Assessment")
psarc.lims <- list("psarc_tend"=c(-5, 40), "psarc_swol"=c(-5,40), "psarc_pat_global"=c(-1,6), "psarc_phys_global"=c(-1,6))
das.ts <- c("dassub_tend", "dassub_swol", "dassub_crp", "dassub_pat_global")
das.names <- c("Tender Joint Count", "Swollen Joint Count", "CRP", "Patient Global Assessment")
das.lims <- list("dassub_tend"=c(-5, 20), "dassub_swol"=c(-5,20), "dassub_crp"=c(-10, 90), "dassub_pat_global"=c(0,100))

plot.traj.groups("psarc", "", psarc.ts, psarc.names, psarc.lims, "P", 6, plot.mean=F, plot.raw=F, plot.leg=F)
plot.traj.groups("das", "", das.ts, das.names, das.lims, "D", 4, plot.mean=F, plot.raw=F, plot.leg=F)
#plot.traj.groups("psarc", "_no_reenrollment", psarc.ts, psarc.names, psarc.lims, "P", 6, plot.mean=F, plot.raw=F, plot.leg=F)
#plot.traj.groups("das", "_no_reenrollment", das.ts, das.names, das.lims, "D", 4, plot.mean=F, plot.raw=F, plot.leg=F)

# Narrow down on poly 1 group 2 as the most parsimonius model that isn't
# single group

# Generate count of comorbidities variable

compute.lr <- function(imputed_dfs, indep.vars, var.extract, n_groups) {
  models <- with(imputed_dfs, multinom(as.formula(paste0("group ~ ", paste(indep.vars, collapse="+")))))
  results <- summary(pool(models)) %>% select(term, p.value, estimate, std.error)
  comb.grps <- sapply(seq(2, n_groups), function(x){rep(x, nrow(results) / (n_groups-1))}) %>% as.vector
  results <- results %>% mutate(odds=exp(estimate), sig=p.value < 0.05,
                                                     lower.conf.95=exp(estimate - 1.96 * std.error),
                                                     upper.conf.95=exp(estimate + 1.96 * std.error))
  lapply(paste0(var.extract, "*"), 
         function(x) {results %>% filter(term %like% x)}) %>% bind_rows
}

compute.lrs <- function(tag, m, seed, relabeler=function(x) {x}, mixed.effects=F) { 
  
  # Read in data
  df <- read_dta_with_factors(paste0("../outputs/gbtm/", tag, ".dta"))
  # Identify re-enrolled individuals
  #dups <- c("2020"=2010, "2031"=2035, "4004"=4018, "4009"=4017, "7001"=7005, "7045"=7058, "7052"=7054, "11002"=11013, "11008"=11029, "11010"=11016, "11020"=11032, "33007"=33015)
  #df <- df %>% mutate(prev_id=dups[as.character(study_id)])
  #dups <- df %>% filter(!is.na(prev_id))
  #df <- df %>% filter(is.na(prev_id)) %>% mutate(patient_id=seq(nrow(.))) %>% select(-c(prev_id))
  #dups <- df %>% select(study_id, patient_id) %>% inner_join(dups, by=c("study_id"="prev_id")) %>% select(-study_id) %>% rename(study_id=study_id.y)
  #df <- rbind(df, dups)
  
  biologic.levels <- df %>% select(biologic) %>% pull %>% levels
  df <- df %>% 
    rename(group=!!sym("_traj_Group")) %>% rowwise() %>%
    mutate(comorb_count=sum(as.numeric(c_across(starts_with("comorb")))-1)) %>%
    ungroup %>% mutate(group=as.numeric(group)-1) %>%
    mutate(diagnosis=factor(ifelse(diagnosis == "0", NA, levels(diagnosis)[diagnosis]))) %>%
    mutate(bmi=weight/height/height*10000,
           biologic=ifelse(biologic=="Apremilast", factor("other", levels=biologic.levels),
                    ifelse(biologic=="Infliximab", factor("other", levels=biologic.levels),
                    ifelse(biologic=="Ixekizumab", factor("other", levels=biologic.levels),
                    ifelse(biologic=="Tofacitinib", factor("other", levels=biologic.levels),
                    ifelse(biologic=="Upadacitinib", factor("other", levels=biologic.levels), 
                    ifelse(biologic=="Certolizumab", factor("other", levels=biologic.levels),
                    biologic))))))) %>%
    mutate(biologic=factor(biologic.levels[biologic], levels=biologic.levels)) %>%
    mutate(comorb_other=ifelse((comorb_liver==1) | (comorb_angina==1) | (comorb_tsh==1) | (comorb_cancer==1) | (comorb_copd==1) | (comorb_tb==1) | (comorb_renal==1) | (comorb_pud==1) | (comorb_mi==1) | (comorb_epil==1) | (comorb_stroke==1) | (comorb_pneum==1) | (comorb_hf==1), 1, 0))
  
  df <- relabeler(df) %>% arrange(group) %>% mutate(group=as.factor(group))
  n_groups <- df %>% select(group) %>% unique %>% nrow
  if (mixed.effects) {
    df <- df %>% group_by(year_of_birth, year_diag, centre_id, gender, height) %>% mutate(patient_id=paste(year_of_birth, year_diag, centre_id, gender, height, sep="_")) %>% ungroup
  }
  
  # Specify variable tiers
  demographics <- c("gender", "age_at_treatment")
  social <- c("bmi", "smoking_status", "alcohol_units_per_week_baseline")
  comorbidities <- c("comorb_bp", "comorb_dep", "comorb_dm", "comorb_asthma", "comorb_other")
  treatments <- c("MTX", "leflunomide", "SSZ", "HCQ", "biologic")
  baseline.activity <- c("total_dapsa_baseline", "crp_baseline")
  phenotype <- c("casp_current",
                 "casp_previous", "casp_family", "casp_nail", "casp_dactylitis",
                 "casp_bone", "casp_inf_art_dis", "axial_disease")
  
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
                                       golimumab=sum(biologic == "Golimumab", na.rm=T), 
                                       golimumab.perc=golimumab/n, 
                                       ustekinumab=sum(biologic == "Ustekinumab", na.rm=T), 
                                       ustekinumab.perc=ustekinumab/n,
                                       secukinumab=sum(biologic == "Secukinumab", na.rm=T), 
                                       secukinumab.perc=secukinumab/n,
                                       etanercept=sum(biologic == "Etanercept", na.rm=T), 
                                       etanercept.perc=etanercept/n,
                                       biologic.other=sum(biologic=="other", na.rm=T),
                                       biologic.other.perc=biologic.other/n,
                                       mtx=sum(MTX, na.rm=T), 
                                       mtx.perc=mtx/n, aza=sum(AZA, na.rm=T), 
                                       leflunomide=sum(leflunomide, na.rm=T), 
                                       leflunomide.perc=leflunomide/n, 
                                       hcq=sum(HCQ, na.rm=T), 
                                       hcq.perc=hcq/n, 
                                       ssz=sum(SSZ, na.rm=T), 
                                       ssz.perc=ssz/n,
                                       hypertension=sum(comorb_bp==1, na.rm=T), 
                                       hypertension.perc=hypertension/n,
                                       asthma=sum(comorb_asthma==1, na.rm=T), 
                                       asthma.perc=asthma/n,
                                       angina=sum(comorb_angina==1, na.rm=T),
                                       dm=sum(comorb_dm==1, na.rm=T),
                                       dm.perc=dm/n,
                                       dep=sum(comorb_dep==1, na.rm=T),
                                       dep.perc=dep/n,
                                       comorb.other=sum(comorb_other==1, na.rm=T),
                                       comorb.other.perc=comorb.other/n,
                                       casp.current=sum(casp_current, na.rm=T),
                                       casp.current.std=sd(casp_current, na.rm=T),
                                       casp.current.n=sum(!is.na(casp_current)),
                                       casp.count.perc=casp.current.n/n,
                                       casp.previous=sum(casp_previous, na.rm=T),
                                       casp.previous.std=sd(casp_previous, na.rm=T),
                                       casp.previous.n=sum(!is.na(casp_previous)),
                                       casp.previous.perc=casp.previous.n/n,
                                       casp.family=sum(casp_family, na.rm=T),
                                       casp.family.std=sd(casp_family, na.rm=T),
                                       casp.family.n=sum(!is.na(casp_family)),
                                       casp.family.perc=casp.family.n/n,
                                       casp.nail=sum(casp_nail, na.rm=T),
                                       casp.nail.std=sd(casp_nail, na.rm=T),
                                       casp.nail.n=sum(!is.na(casp_nail)),
                                       casp.nail.perc=casp.nail.n/n,
                                       casp.rfneg=sum(casp_rf_neg, na.rm=T),
                                       casp.rfneg.std=sd(casp_rf_neg, na.rm=T),
                                       casp.rfneg.n=sum(!is.na(casp_rf_neg)),
                                       casp.rfneg.perc=casp.rfneg.n/n,
                                       casp.dactylitis=sum(casp_dactylitis, na.rm=T),
                                       casp.dactylitis.std=sd(casp_dactylitis, na.rm=T),
                                       casp.dactylitis.n=sum(!is.na(casp_dactylitis)),
                                       casp.dactyliits.perc=casp.dactylitis.n/n,
                                       casp.bone=sum(casp_bone, na.rm=T),
                                       casp.bone.std=sd(casp_bone, na.rm=T),
                                       casp.bone.n=sum(!is.na(casp_bone)),
                                       casp.bone.perc=casp.bone.n/n,
                                       casp.infart=sum(casp_inf_art_dis, na.rm=T),
                                       casp.infart.std=sd(casp_inf_art_dis, na.rm=T),
                                       casp.infart.n=sum(!is.na(casp_inf_art_dis)),
                                       casp.infart.perc=casp.infart.n/n,
                                       axial=sum(axial_disease, na.rm=T),
                                       axial.std=sd(axial_disease, na.rm=T),
                                       axial.n=sum(!is.na(axial_disease)),
                                       axial.perc=axial.n/n) %>% t %>%
    write.csv(paste0("outputs/3_", tag, "_variable_comparison.csv"))
  
  # Perform imputation and logistic regressions
  response <- df %>% select(starts_with("psarc"), starts_with("das"), starts_with("response")) %>% colnames
  imputed_dfs <- mice(df %>% select(-c("bio_date", "study_id", "dose", "frequency", "year_of_birth",
                                       "t_0", "t_3", "t_6", "t_12", starts_with("_traj_ProbG"))), m=m, seed=seed)
  
  # Do individual LRs first
  
  individual.lrs <- lapply(c(demographics, social, comorbidities, treatments, baseline.activity, phenotype), function(x) {
    models <- with(imputed_dfs,
                   multinom(as.formula(paste0("group ~ ", x))))
    results <- summary(pool(models)) %>% select(term, p.value, estimate, std.error)
    ind.grps <- sapply(seq(2, n_groups), function(x){rep(x, nrow(results) / (n_groups-1))}) %>% as.vector
    results[seq(nrow(results)), ] %>% cbind(ind.grps)
  }) %>% bind_rows %>% mutate(odds=exp(estimate),
                              lower.conf.95=exp(estimate - 1.96 * std.error), 
                              upper.conf.95=exp(estimate + 1.96 * std.error))
  
  mt_correction <- qvalue(individual.lrs$p.value, fdr.level=0.1, pi0=1)
  mt_correction <- cbind(mt_correction$pvalues, mt_correction$qvalues)
  colnames(mt_correction) <- c("p", "q")
  mt_correction <- data.frame(mt_correction) %>% mutate(fdr.0.05=(q < 0.1) & (p < 0.05))
  individual.lrs <- bind_cols(individual.lrs, mt_correction)
  write.csv(individual.lrs, paste0("outputs/3_", tag, "_individual_mt_corrected.csv"))
  
  # Do confounding corrected LRs
  age.result <- compute.lr(imputed_dfs, c("age_at_treatment"), c("age_at_treatment"), n_groups)
  gender.result <- compute.lr(imputed_dfs, c("gender"), c("gender"), n_groups)
  bmi.result <- compute.lr(imputed_dfs, c(demographics, "bmi"), c("bmi"), n_groups)
  alcohol.result <- compute.lr(imputed_dfs, c(demographics, "alcohol_units_per_week_baseline"), c("alcohol_units_per_week_baseline"), n_groups)
  smoking.result <- compute.lr(imputed_dfs, c(demographics, "smoking_status"), c("smoking_status"), n_groups)
  casp.current.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                   "comorb_asthma", "comorb_dm", "comorb_bp", "casp_family", "casp_current"),
                                    c("casp_current"), n_groups)
  casp.previous.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                   "comorb_asthma", "comorb_dm", "comorb_bp", "casp_family", "casp_previous"),
                                    c("casp_previous"), n_groups)
  casp.family.result <- compute.lr(imputed_dfs, c("casp_family"), c("casp_family"), n_groups)
  casp.nail.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                   "comorb_asthma", "comorb_dm", "comorb_bp", "casp_family", "casp_nail"),
                                    c("casp_nail"), n_groups)
  casp.dactylitis.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                "comorb_dm", "comorb_bp", "casp_family", "crp_baseline", "casp_dactylitis"),
                                 c("casp_dactylitis"), n_groups)
  casp.bone.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                      "comorb_dm", "comorb_bp", "casp_family", "crp_baseline", "casp_bone"),
                                       c("casp_bone"), n_groups)
  casp.infart.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                      "comorb_dm", "comorb_bp", "casp_family", "crp_baseline", "casp_inf_art_dis"),
                                       c("casp_inf_art_dis"), n_groups)
  casp.axial.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                                      "comorb_dm", "comorb_bp", "casp_family", "crp_baseline", "axial_disease"),
                                       c("axial_disease"), n_groups)
  casp.rf.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "smoking_status", "alcohol_units_per_week_baseline",
                                              "comorb_dm", "comorb_bp", "casp_family", "crp_baseline", "casp_rf_neg"),
                               c("casp_rf_neg"), n_groups)
  casp.pos.result <- compute.lr(imputed_dfs, c("casp_current", "casp_previous", "casp_family", "casp_nail", "casp_bone",
                                               "casp_dactylitis", "casp_inf_art_dis", "axial_disease", "casp_pos"),
                                       c("casp_pos"), n_groups)
  asthma.result <- compute.lr(imputed_dfs, c(demographics, "casp_current", "casp_previous", "casp_family", 
                                             "smoking_status","bmi", "comorb_asthma"), c("comorb_asthma"), n_groups)
  dep.result <- compute.lr(imputed_dfs, c(demographics, "alcohol_units_per_week_baseline", "comorb_dm", "comorb_asthma", "comorb_bp", "casp_current",  "comorb_dep", "comorb_other"), c("comorb_dep"), n_groups)
  dm.result <- compute.lr(imputed_dfs, c(demographics, "bmi", "comorb_dm"), c("comorb_dm"), n_groups)
  bp.result <- compute.lr(imputed_dfs, c(demographics, "smoking_status", "bmi", "comorb_other", "comorb_bp"),
                         c("comorb_bp"), n_groups)
  cmother.result <- compute.lr(imputed_dfs, c(demographics, "smoking_status", "bmi", "alcohol_units_per_week_baseline", "comorb_bp", "comorb_dm", "comorb_other"),
                               c("comorb_other"), n_groups)
  biologic.result <- compute.lr(imputed_dfs, c(demographics, "comorb_other", "biologic"),
                                c("biologic"), n_groups)
  
  dapsa.result <- compute.lr(imputed_dfs, c(demographics, comorbidities, "crp_baseline", "total_dapsa_baseline"),
                             c("total_dapsa_baseline"), n_groups)
  crp.result <- compute.lr(imputed_dfs, c(demographics, "smoking_status", "bmi", "crp_baseline"),
                           "crp_baseline", n_groups)
  mtx.result <- compute.lr(imputed_dfs, c(demographics, "comorb_other", "MTX"),
                           c("MTX"), n_groups)
  lef.result <- compute.lr(imputed_dfs, c(demographics, "comorb_other", "leflunomide"),
                           c("leflunomide"), n_groups)
  ssz.result <- compute.lr(imputed_dfs, c(demographics, "comorb_other", "SSZ"),
                           c("SSZ"), n_groups)
  hcq.result <- compute.lr(imputed_dfs, c(demographics, "comorb_other", "HCQ"),
                           c("HCQ"), n_groups)

  results <- bind_rows(age.result, gender.result, smoking.result, alcohol.result, bmi.result, 
                       asthma.result, dep.result, dm.result, bp.result, cmother.result, biologic.result, 
                       dapsa.result, crp.result, mtx.result, lef.result, ssz.result, hcq.result,
                       casp.current.result, casp.previous.result, casp.family.result, casp.nail.result,
                       casp.dactylitis.result, casp.rf.result, casp.bone.result, casp.axial.result, casp.pos.result,
                       casp.infart.result)
  # Do combined LR
  #models <- with(imputed_dfs,
  #               multinom(as.formula(paste0("group ~ ", indep_vars))))
  #results <- summary(pool(models)) %>% select(term, p.value, estimate, std.error)
  #comb.grps <- sapply(seq(2, n_groups), function(x) {rep(x, nrow(results) / (n_groups - 1))}) %>% as.vector
  #results <- results %>% cbind(comb.grps) %>% mutate(odds=exp(estimate), sig=p.value < 0.05,
  #                                                   lower.conf.95=exp(estimate - 1.96 * std.error),
  #                                                   upper.conf.95=exp(estimate + 1.96 * std.error))
  write.csv(results, paste0("outputs/3_", tag, "_lr_all_vars.csv"))
}

plot.response.prop <- function(df.tag, relabeler=function(x){x}) {
  df <- read_dta_with_factors(paste0("../outputs/gbtm/", df.tag, ".dta")) %>% 
    rename(group=!!sym("_traj_Group")) %>% rowwise() %>%
    mutate(comorb_count=sum(as.numeric(c_across(starts_with("comorb")))-1)) %>%
    ungroup %>% mutate(group=as.numeric(group)-1) %>%
    mutate(diagnosis=factor(ifelse(diagnosis == "0", NA, levels(diagnosis)[diagnosis])))
  df <- relabeler(df) %>% arrange(group)
  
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
    geom_text(aes(label=paste0("n=", n), x=month, y=response.prop), size=3) + ylim(0, 1) +
    labs(x="month", y="Proportion of PsARC response") + guides(alpha="none", color=guide_legend(title="Group")) + 
    theme(legend.key.size=unit(0.1, "cm"), text=element_text(size=8), legend.margin=margin(t=-25))
  group_plots <- append(group_plots, list(p))
  
  p <- combined %>% group_by(month, group) %>% 
    summarise(n=sum(!is.na(eular.response)), response.prop=sum(eular.response!="no response", na.rm=T)/ifelse(sum(!is.na(eular.response)) == 0, 1, sum(!is.na(eular.response)))) %>%
    ggplot(aes(x=month, y=response.prop, group=as.factor(group), color=as.factor(group))) + geom_line(linewidth=0.25) + 
    geom_text(aes(label=paste0("n=", n), x=month, y=response.prop), size=3) + ylim(0, 1) +
    labs(x="month", y="Proportion of EULAR response") + guides(alpha="none", color=guide_legend(title="Group")) + 
    theme(legend.key.size=unit(0.1, "cm"), text=element_text(size=8), legend.margin=margin(t=-25))
  group_plots <- append(group_plots, list(p))
  
  out.plot <- grid.arrange(grobs=group_plots, ncol=1)
  ggsave(paste0("outputs/3_", df.tag, "_proportion_response.png"), units="in", width=7, height=7, plot=out.plot, dpi=1200)
}

#psarc.response.cols <- sapply(c("psarc_tend", "psarc_swol", "psarc_phys_global", "psarc_pat_global"), function(x) {paste0(x, c(0, 3, 6, 12))})
#das.response.cols <- sapply(c("dassub_tend", "dassub_swol", "dassub_crp", "dassub_pat_global"), function(x) {paste0(x, c(0, 3, 6, 12))})

m <- 50
seed <- 23402

tags <- c("das_k3_d2_grps", "psarc_k5_d3_grps")

compute.lrs("psarc_k5_d3_grps", m, seed, function(x) {x %>% mutate(group=ifelse(group==1, 0, ifelse(group==0, 1, group)))}, mixed.effects=T)
compute.lrs("das_k3_d2_grps", m, seed)
#compute.lrs("psarc_k5_d3_grps_no_reenrollment", m, seed, function(x) {x %>% mutate(group=ifelse(group==2, 0, ifelse(group==0, 2, group)))}, mixed.effects=T)
#compute.lrs("das_k3_d2_grps_no_reenrollment", m, seed)
#compute.lrs("psarc_k6_d3_grps_no_reenrollment", m, seed, function(x) {x %>% mutate(group=ifelse(group==2, 0, ifelse(group==0, 2, group)))}, mixed.effects=T)

plot.response.prop("das_k3_d2_grps")
plot.response.prop("psarc_k5_d3_grps")
#plot.response.prop("das_k3_d2_grps_no_reenrollment")
#plot.response.prop("psarc_k5_d3_grps_no_reenrollment")
