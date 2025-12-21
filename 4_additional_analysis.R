library(haven)
library(tidyverse)
library(ggplot2)

# Set wd
setwd("Z:/OUTPASS/Projects/David_Chong/OUTPASS_comorbidity_manuscript_submission")

# load helper functions
source("script/helpers.R")

psarc.tag <- "psarc_best_poly_1_group_2"
das.tag <- "das_best_poly_1_group_2"

psarc <- read_dta_with_factors(paste0("../outputs/gbtm/", psarc.tag, ".dta"))
das <- read_dta_with_factors(paste0("../outputs/gbtm/", das.tag, ".dta"))

df <- psarc %>% rename(psarc.group=`_traj_Group`) %>% 
  inner_join(das, by="study_id") %>% rename(das.group=`_traj_Group`) %>% 
  select(study_id, psarc.group, das.group, ends_with(".x")) %>% 
  rename_with(.fn=function(x) {gsub(".x", "", x, fixed=TRUE)})

# Look at correlations between crp, dapsa, and outcomes for suppresor effects
df %>% select(crp_baseline, total_dapsa_baseline, psarc.group, das.group) %>% 
  drop_na %>% cor %>% write.csv("outputs/4_suppresor.csv")

# Look at differences in prescription of biologics in cancer patients vs non
cancer.counts <- df %>% select(comorb_cancer, biologic) %>% table
cancer.counts %>% write.csv("outputs/4_cancer_vs_noncancer_biologics.csv")
cancer.p <- chisq.test(cancer.counts[1, seq(2, ncol(cancer.counts))], cancer.counts[2, seq(2, ncol(cancer.counts))])$p.val
cancer.p %>% write.csv("outputs/4_cancer_vs_noncancer_pval.csv")

cancer.attrition <- df %>% select(comorb_cancer, starts_with("psarc_"), starts_with("dassub_")) %>% 
  group_by(comorb_cancer) %>% summarise(across(everything(), ~sum(!is.na(.))/n())) %>% 
  pivot_longer(cols=c(starts_with("psarc"), starts_with("dassub")), names_to="group", values_to="prop") %>% 
  mutate(month=gsub("[a-z_]", "", group) %>% as.numeric, group=gsub("[0-9]", "", group))

title.conversion <- list("dassub_crp"="DAS28 CRP subcomponent",
                         "dassub_pat_global"="DAS28 Patient Global Assessment subcomponent",
                         "dassub_swol"="DAS28 swollen joint count subcomponent",
                         "dassub_tend"="DAS28 tender joint count subcomponent",
                         "psarc_pat_global"="PsARC Patient Global Assessment subcomponent",
                         "psarc_phys_global"="PsARC Physician Global Assessment subcomponent",
                         "psarc_swol"="PsARC swollen joint count subcomponent",
                         "psarc_tend"="PsARC tender joint count subcomponent")

for(comp in unique(cancer.attrition$group)) {
  cancer.attrition %>% filter(group == comp) %>% 
    ggplot(aes(x=month, y=prop, group=comorb_cancer, color=comorb_cancer)) +
    geom_line() + ylab("Proportion of individuals with available data") +
    ggtitle(paste0("Attrition over time for ", title.conversion[comp])) + 
    guides(color=guide_legend(title="Has Cancer"))
  ggsave(paste0("outputs/4_cancer_attrition_", comp, ".png"), units="in", width=7, height=7)
}

# Look at differences in MTX prescription in liver vs non
liver.p <- (df %>% select(comorb_liver, MTX) %>% table %>% fisher.test)$p

# Look at difference in CRP trend in das grouping vs psarc grouping
crp.df <- df %>% select(starts_with("dassub_crp"), das.group, psarc.group) %>% 
  pivot_longer(cols=starts_with("dassub_crp"), names_to="month", values_to="crp") %>% 
  mutate(month=gsub("dassub_crp", "", month) %>% as.numeric, das.group=as.factor(das.group),
         psarc.group=as.factor(psarc.group))

crp.df %>% group_by(psarc.group, month) %>% 
  summarise(mean=mean(crp, na.rm=T), sd=1.96*sd(crp, na.rm=T), n=sum(!is.na(crp))) %>% 
  ggplot(aes(x=month, y=mean, group=psarc.group)) + 
  geom_ribbon(aes(x=month, ymin=mean - sd/sqrt(n), ymax=mean + sd/sqrt(n), fill=psarc.group, alpha=0.2)) +
  geom_line() +
  geom_text(aes(x=month, y=mean, label=paste0("n=", n))) +
  guides(alpha="none", fill=guide_legend(title="Group")) +
  ggtitle("CRP trend based on PsARC outcome GBTM trajectories") +
  xlab("month") + ylab("CRP")

ggsave("outputs/4_crp_trend_psarc.png", units="in", width=7, height=7)

