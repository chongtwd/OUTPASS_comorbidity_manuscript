library(haven)
library(tidyverse)
library(ggplot2)
library(gridExtra)

# Set wd
setwd("Z:/OUTPASS/Projects/David_Chong/OUTPASS_comorbidity_manuscript_submission")

# load helper functions
source("script/helpers.R")

psarc.tag <- "psarc_k5_d3_grps"
das.tag <- "das_k3_d2_grps"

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
  mutate(month=gsub("[a-z_]", "", group) %>% as.numeric, group=gsub("[0-9]", "", group)) %>% filter(group != "psarc_month")

cancer.attrition.das <- cancer.attrition %>% filter(grepl("dassub", group))
cancer.attrition.psarc <- cancer.attrition %>% filter(grepl("psarc_", group))

title.conversion <- list("dassub_crp"="DAS28 CRP",
                         "dassub_pat_global"="DAS28 Patient Global Assessment",
                         "dassub_swol"="DAS28 swollen joint count",
                         "dassub_tend"="DAS28 tender joint count",
                         "psarc_pat_global"="PsARC Patient Global Assessment",
                         "psarc_phys_global"="PsARC Physician Global Assessment",
                         "psarc_swol"="PsARC swollen joint count",
                         "psarc_tend"="PsARC tender joint count")

plots <-list()
for(comp in unique(cancer.attrition.das$group)) {
  p <- cancer.attrition %>% filter(group == comp) %>% 
    ggplot(aes(x=month, y=prop, group=comorb_cancer, color=comorb_cancer)) +
    geom_line() + ylab("Proportion of individuals with available data") + ylim(0, 1) +
    ggtitle(paste0(title.conversion[comp])) + 
    guides(color=guide_legend(title="Cancer at baseline")) + theme(title=element_text(size=8)) +
    scale_x_continuous(name="month", breaks=c(0,3,6,9,12), limits=c(0, 13))
  plots <- append(plots, list(p))
}
combined <- grid.arrange(grobs=plots, ncol=2)
ggsave(paste0("outputs/4_cancer_attrition_das28.png"), units="in", width=7, height=7, plot=combined, dpi=1200)

plots <-list()
for(comp in unique(cancer.attrition.psarc$group)) {
  p <- cancer.attrition %>% filter(group == comp) %>% 
    ggplot(aes(x=month, y=prop, group=comorb_cancer, color=comorb_cancer)) +
      geom_line() + ylab("Proportion of individuals with available data") + ylim(0, 1) + 
      ggtitle(paste0(title.conversion[comp])) + 
      guides(color=guide_legend(title="Cancer at baseline")) + theme(title=element_text(size=8)) +
    scale_x_continuous(name="month", breaks=c(0,3,6,9,12), limits=c(0, 13))
    plots <- append(plots, list(p))
}
combined <- grid.arrange(grobs=plots, ncol=2)
ggsave(paste0("outputs/4_cancer_attrition_psarc.png"), units="in", width=7, height=7, plot=combined, dpi=1200)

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
  xlab("month") + ylab("CRP") + ylim(0, 100) + scale_x_continuous(name="month", breaks=c(0,3,6,9,12), limits=c(0, 13))

ggsave("outputs/4_crp_trend_psarc.png", units="in", width=7, height=7, dpi=1200)

crp.df %>% group_by(das.group, month) %>% 
  summarise(mean=mean(crp, na.rm=T), sd=1.96*sd(crp, na.rm=T), n=sum(!is.na(crp))) %>% 
  ggplot(aes(x=month, y=mean, group=das.group)) + 
  geom_ribbon(aes(x=month, ymin=mean - sd/sqrt(n), ymax=mean + sd/sqrt(n), fill=das.group, alpha=0.2)) +
  geom_line() +
  geom_text(aes(x=month, y=mean, label=paste0("n=", n))) +
  guides(alpha="none", fill=guide_legend(title="Group")) +
  ggtitle("CRP trend based on DAS28 outcome GBTM trajectories") +
  xlab("month") + ylab("CRP") + ylim(0, 100) + scale_x_continuous(name="month", breaks=c(0,3,6,9,12), limits=c(0, 13))

ggsave("outputs/4_crp_trend_das.png", units="in", width=7, height=7, dpi=1200)


df <- read_dta_with_factors("../data_clean/OUTPASS_baseline_comorb_treat_response_cleaned.dta")
biologic_prop <- df %>% select(biologic, bio_date) %>% mutate(bio_date=year(bio_date)) %>% group_by(bio_date) %>% count(biologic) %>% mutate(prop=n/sum(n))
biologic_prop %>% ggplot(aes(x=bio_date, y=prop, fill=biologic)) + geom_bar(position="fill", stat="identity") + labs(x="Year biologic started", y="Proportion of biologic started", title="Biologic started across the years") + scale_x_continuous(breaks=seq(2013,2024)) + theme(axis.text.x=element_text(angle=90))
ggsave("outputs/4_biologic_started_yearly.png", units="in", width=7, height=7, dpi=1200)
