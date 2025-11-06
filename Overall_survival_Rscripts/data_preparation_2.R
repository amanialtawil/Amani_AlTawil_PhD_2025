# Author: Amani Tawil
# Date: December 2023
# Trial: Takeda Trial_AP26113-13-301
# Objective: Data preparation # Table 2 in Manuscript # supplementary baseline table
# Data sets: Load final_ipcw
# Data structure of final_ipcw: person-time format: monthly level
#
#
#
# Set Working directory---------------------------

setwd("V:\\R_files_Amani\\treatment_switching")
getwd()
#
#
#
#---------------------------

# Load datasets---------------------------

options("install.lock"=FALSE)
load("final_ipcw.Rda")

table(final_ipcw$id)
original_ids<- unique(final_ipcw$id)
final_ipcw$id<- match(final_ipcw$id, original_ids)


# Censoring administratively at 48 weeks
# Done while preparing data 

table(final_ipcw$t0)
table(final_ipcw$deathtd)

# Prevent scientific notation

options(scipen=999)
#
#
#
#---------------------------

# Install required Packages (for all analyses) ---------------------------

if(!require("DescTools"))install.packages("DescTools")
library(DescTools)
if(!require("dplyr"))install.packages("dplyr")
library(dplyr)
if(!require("survival"))install.packages("survival")
library(survival)
if(!require("survminer"))install.packages("survminer")
library(survminer)
if(!require("ggplot2"))install.packages("ggplot2")
library(ggplot2)
if(!require("boot"))install.packages("boot")
library(boot)
if(!require("Hmisc"))install.packages("Hmisc")
library(Hmisc)
if(!require("lmtest"))install.packages("lmtest")
library(lmtest)
if(!require("sandwich"))install.packages("sandwich")
library(sandwich)
if(!require("miceadds"))install.packages("miceadds")
library(miceadds)
if(!require("MASS"))install.packages("MASS")
library(MASS)
if(!require("table1"))install.packages("table1")
library(table1)
#if(!require("tableone"))install.packages("tableone")
#library(tableone)
if(!require("openxlsx"))install.packages("openxlsx")
library(openxlsx)
if(!require("gee"))install.packages("gee")
library(gee)
if(!require("geepack"))install.packages("geepack")
library(geepack)
if(!require("stats"))install.packages("stats")
library(stats)
if(!require("data.table"))install.packages("data.table")
library(data.table)
if(!require("forestplot"))install.packages("forestplot")
library(forestplot)
#if(!require("gfoRmula"))install.packages("gfoRmula") # Iam using the github version # VIVLI needs to load it
#library(gfoRmula)
#
#
#
#---------------------------

# Data Preparation 1 ---------------------------

colnames(final_ipcw)
table(final_ipcw$trttd, useNA = "always")
final_ipcw$trttd<- NULL # needed in case you do not rerun data set preparation

# The previously coded trttd from ecog data set does not match 100% with switching indicator calculated from xotime

final_ipcw<- final_ipcw%>%
  mutate(trttd = xotd)%>%
  mutate(trttd = ifelse(plannedtrt==1,1,trttd))%>% # main problem 
  mutate(trttd = ifelse(is.na(trttd),1,trttd))

df_ipcw <- final_ipcw %>%
  dplyr::select("id","t0","plannedtrt","deathind","deathtime","deathtd","trttd",
                "xotd","ttxo","progtd","now.progtd", "recent.progtd", "progtime",
                "icprogprogtd","tlsize", "ecogvalue","AGE", "AGEGR1N","AGEGR2N","AGEGR3N","SEX","RACEGR1",
                "ECOG", "SMKHIS","DIAGSTE","DIAGRFST","DIAGINIT","HISCLSE","STRATRAN","ICNSMTFL",
                "PCHEMFL","MICNSFL","PRACTDS","PRRADYN","PRRBRYN","LIASE","ALKFDA","lofutd","censoringtd","censoringtd_new",
                "REGION1N")%>%
  dplyr::rename("time"="t0","ecogtd"="ecogvalue","tltd"="tlsize",
                "icprogtd"="icprogprogtd","xotime"="ttxo")%>%
  dplyr:: mutate(time2=time^2, # Create quadratic term for time
                 progtime= progtime/30.4375,  # change progtime from days to months
                 progtime2=progtime^2, # Create quadratic term for progtime
                 deathtime= deathtime/30.4375, # change death time from days to months
                 xotime= xotime/30.4375,   # change switching time from days to months
                 tltd2= tltd^2, # # Create quadratic term for tumor lesion size
                 tltd_wins = Winsorize(tltd, probs = c(0.01,0.99)), # winsorize tltd
                 tltd_wins2= tltd_wins^2,# Create quadratic term for tumor lesion size
                 DIAGRFST2=DIAGRFST^2)%>%  # Create quadratic term for time since initial diagnosis 
  dplyr::filter(time!=-1) # remove pre-baseline data

# Create tumor lesion size measured at screening

df_ipcw <- df_ipcw %>%
  dplyr::group_by(id)%>%
  dplyr::mutate(tl_b_wins= first(tltd_wins))%>%
  dplyr::mutate(tl_b= first(tltd))%>%
  ungroup()%>%
  dplyr::mutate(tl_b_wins2= tl_b_wins^2)%>%
  dplyr::mutate(tl_b2= tl_b^2)

# Change id to numeric

df_ipcw$id <- as.numeric(as.character(df_ipcw$id))

# Change variables to factor
# Collapse some categories to decrease sparse data
# ECOG: 0 1 2 # sparse data in 2
# SMKHIS: Never, former, Current # sparse data in current
# DIAGINIT: IA, IB, IIA, IIIA, IIIB, IV # sparse data in all except IV
# HISCLSE: ADENOCARCINOMA, ADENOSQUAMOUS CARCINOMA, SQUAMOUS, LARGE CEL, OTHER
# ecogtd: 0,1,2,3,4,5
# re-code: AGEGR1N,AGEGR2N,AGEGR3N,REGION1N

df_ipcw <- df_ipcw%>%
  mutate_at(vars(plannedtrt,deathtd,deathind,trttd,xotd,progtd,now.progtd,recent.progtd,
                 icprogtd,ecogtd,AGEGR1N,AGEGR2N,AGEGR3N,ECOG,REGION1N,lofutd,censoringtd,censoringtd_new),as.factor)%>%
  
  mutate(ECOGGR1=factor(ifelse(ECOG==1|ECOG==2,1,0))) %>% #ECOGGR1: 0 vs 1 or 2 (Ref: TAKEDA SAP)  
  mutate(ECOGGR2=factor(ifelse(ECOG==0|ECOG==1,0,1))) %>% #ECOGGR1: 0 or 1 vs 2 (Ref: literature)
  
  mutate(SMKHISGR1= factor(ifelse(SMKHIS=="Current"|SMKHIS=="Former",1,0)))%>% # SMKHISGR1: Never vs current or former
  
  mutate(DIAGINITGR1= factor(ifelse(DIAGINIT=="IA"|DIAGINIT=="IB"|DIAGINIT=="IIA"|DIAGINIT=="IIIA",2,
                                    ifelse(DIAGINIT=="IIIB",1,0))))%>% # DIAGINITGR1: IA,IB,IIA,IIIA vs IIIB vs IV
  mutate(DIAGINITGR2= factor(ifelse(DIAGINIT=="IA"|DIAGINIT=="IB",3,
                                    ifelse(DIAGINIT=="IIA",2,
                                           ifelse(DIAGINIT=="IIIA"|DIAGINIT=="IIIB",1,0)))))%>%  # DIAGINITGR1: I vs II vs III vs IV
  mutate(DIAGINITGR3= factor(ifelse(DIAGINIT=="IA"|DIAGINIT=="IB"|DIAGINIT=="IIA",3,
                                    ifelse(DIAGINIT=="IIIA",2,
                                           ifelse(DIAGINIT=="IIIB",1,0)))))%>%  # DIAGINITGR3: IA,IB,IIA vs IIIA vs IIIB vs IV
  
  mutate(HISCLSEGR1= factor(ifelse(HISCLSE=="ADENOSQUAMOUS CARCINOMA"|HISCLSE=="SQUAMOUS"|HISCLSE=="OTHER",1,0)))%>% # Squamous vs non-squamous
  mutate(HISCLSEGR2= factor(ifelse(HISCLSE=="ADENOSQUAMOUS CARCINOMA"|HISCLSE=="SQUAMOUS",1,
                                   ifelse(HISCLSE=="LARGE CELL"|HISCLSE=="ADENOCARCINOMA",0,2))))%>% # # Squamous vs non-squamous vs others
  
  mutate(ecogtdGR1=factor(ifelse(ecogtd==1|ecogtd==2|ecogtd==3|ecogtd==4|ecogtd==5,1,0)))%>% # 0 vs 1+                             
  mutate(ecogtdGR2=factor(ifelse(ecogtd==1|ecogtd==2,1,
                                 ifelse(ecogtd==3|ecogtd==4|ecogtd==5,2,0))))%>%  # 0 vs 1 or 2 vs 3+   
  mutate(ecogtdGR3=factor(ifelse(ecogtd==2|ecogtd==3|ecogtd==4|ecogtd==5,1,0)))%>% # 0 or 1 vs 2+
  mutate(ecogtdGR4=factor(ifelse(ecogtd==3|ecogtd==4|ecogtd==5,2,
                                 ifelse(ecogtd==0|ecogtd==1,0,1))))%>% # 0 or 1 vs 2 vs 3*
  
  mutate(tltdGR1= factor(ifelse(tltd<=10,0,
                                ifelse(tltd<=20,1,
                                       ifelse(tltd<=30,2,
                                              ifelse(tltd<=40,3,4))))))%>%
  mutate(tltd_winsGR1= factor(ifelse(tltd_wins<=10,0,
                                     ifelse(tltd_wins<=20,1,
                                            ifelse(tltd_wins<=30,2,
                                                   ifelse(tltd_wins<=40,3,4))))))%>%
  
  mutate(tl_bGR1= factor(ifelse(tl_b<=10,0,
                                ifelse(tl_b<=20,1,
                                       ifelse(tl_b<=30,2,
                                              ifelse(tl_b<=40,3,4))))))%>%
  mutate(tl_b_winsGR1= factor(ifelse(tl_b_wins<=10,0,
                                     ifelse(tl_b_wins<=20,1,
                                            ifelse(tl_b_wins<=30,2,
                                                   ifelse(tl_b_wins<=40,3,4))))))%>%
  mutate(AGEGR1N=factor(as.numeric(AGEGR1N)-1))%>%
  mutate(AGEGR2N=factor(as.numeric(AGEGR2N)-1))%>%
  mutate(AGEGR3N=factor(as.numeric(AGEGR3N)-1))%>%
  mutate(REGION1N=factor(as.numeric(REGION1N)-1))%>%
  mutate(DIAGRFSTGR1= factor(ifelse(DIAGRFST<5,0,1)))

df_ipcw$LIASE<- factor(df_ipcw$LIASE, levels = c("BOTH LUNGS","RIGHT LUNG","LEFT LUNG","LUNGS NOT INVOLVED"),
                       labels=c("0","1","2","3")) # coding

df_ipcw$STRATRAN<- factor(df_ipcw$STRATRAN, levels = c("No iCNS Metastases at Baseline/ No Prior Chemotherapy",
                                                       "iCNS Metastases at Baseline/ No Prior Chemotherapy",
                                                       "No iCNS Metastases at Baseline/ Prior Chemotherapy",
                                                       "iCNS Metastases at Baseline/ Prior Chemotherapy"),
                          labels=c("0","1","2","3")) # coding

df_ipcw$SMKHIS<- factor(df_ipcw$SMKHIS, levels = c("Never","Former","Current"),
                        labels=c("0","1","2")) # coding


# Change Character to factor

df_ipcw <- df_ipcw%>%
  mutate_if(is.character, as.factor)
sapply(df_ipcw, class)
#
#
#
#------------------------

# Supplementary table: Distribution of baseline patient characteristics among control and exp group---------------------------
# library(table1) # available in R V4.2.3  # Not V4.3.1 and V4.3.2

# Remove pre-baseline data

table1_baseline<- df_ipcw %>%
  dplyr::filter(time==0)


# Labels and units of variables

label(table1_baseline$AGE)<- "Age"
units(table1_baseline$AGE)<- "Years"

label(table1_baseline$AGEGR1N)<- "Age"
units(table1_baseline$AGEGR1N)<- "No. (%)"

label(table1_baseline$AGEGR2N)<- "Age"
units(table1_baseline$AGEGR2N)<- "No. (%)"

label(table1_baseline$AGEGR3N)<- "Age"
units(table1_baseline$AGEGR3N)<- "No. (%)"

label(table1_baseline$SEX)<- "Sex"
units(table1_baseline$SEX)<- "No. (%)"

label(table1_baseline$RACEGR1)<- "Race"
units(table1_baseline$RACEGR1)<- "No. (%)"

label(table1_baseline$REGION1N)<- "Geographical region"
units(table1_baseline$REGION1N)<- "No. (%)"

label(table1_baseline$ECOG)<- "ECOG performance score"
units(table1_baseline$ECOG)<- "No. (%)"

label(table1_baseline$ECOGGR1)<- "ECOG performance score"
units(table1_baseline$ECOGGR1)<- "No. (%)"

label(table1_baseline$ECOGGR2)<- "ECOG performance score"
units(table1_baseline$ECOGGR2)<- "No. (%)"

label(table1_baseline$SMKHIS)<- "History of tobacco use"
units(table1_baseline$SMKHIS)<- "No. (%)"

label(table1_baseline$SMKHISGR1)<- "History of tobacco use"
units(table1_baseline$SMKHISGR1)<- "No. (%)"

label(table1_baseline$DIAGSTE)<- "Stage of disease at trial entry"
units(table1_baseline$DIAGSTE)<- "No. (%)"

label(table1_baseline$DIAGINIT)<- "Initial cancer diagnosis stage"
units(table1_baseline$DIAGINIT)<- "No. (%)"

label(table1_baseline$DIAGINITGR1)<- "Initial cancer diagnosis stage"
units(table1_baseline$DIAGINITGR1)<- "No. (%)"

label(table1_baseline$DIAGINITGR2)<- "Initial cancer diagnosis stage"
units(table1_baseline$DIAGINITGR2)<- "No. (%)"

label(table1_baseline$DIAGINITGR3)<- "Initial cancer diagnosis stage"
units(table1_baseline$DIAGINITGR3)<- "No. (%)"

label(table1_baseline$DIAGRFST)<- "Time since initial diagnosis"
units(table1_baseline$DIAGRFST)<- "Months"

label(table1_baseline$HISCLSE)<- "Histologic Type"
units(table1_baseline$HISCLSE)<- "No. (%)"

label(table1_baseline$HISCLSEGR1)<- "Histologic Type"
units(table1_baseline$HISCLSEGR1)<- "No. (%)"

label(table1_baseline$HISCLSEGR2)<- "Histologic Type"
units(table1_baseline$HISCLSEGR2)<- "No. (%)"

label(table1_baseline$MICNSFL)<- "Measurable intracranial CNS disease"
units(table1_baseline$MICNSFL)<- "No. (%)"

label(table1_baseline$PRACTDS)<- "Previous intake of anti-cancer therapy"
units(table1_baseline$PRACTDS)<- "No. (%)"

label(table1_baseline$PRRADYN)<- "Previous radiation therapy"
units(table1_baseline$PRRADYN)<- "No. (%)"

label(table1_baseline$PRRBRYN)<- "Previous radiation therapy to the brain"
units(table1_baseline$PRRBRYN)<- "No. (%)"

label(table1_baseline$LIASE)<- "Lung involvement at study entry"
units(table1_baseline$LIASE)<- "No. (%)"

label(table1_baseline$ICNSMTFL)<- "Brain metastasis"
units(table1_baseline$ICNSMTFL)<- "No. (%)"

label(table1_baseline$PCHEMFL)<- "Previous chemotherapy"
units(table1_baseline$PCHEMFL)<- "No. (%)"

label(table1_baseline$tl_b)<- "Tumour lesion size"
units(table1_baseline$tl_b)<- "cm"

label(table1_baseline$tl_b_wins)<- "Tumour lesion size"
units(table1_baseline$tl_b_wins)<- "cm"

# Function for the P-value
pvalue<- function(x,...){
  y<- unlist(x)
  g<- factor(rep(1:length(x), times=sapply(x,length)))
  if(is.numeric(y)){
    p<- wilcox.test(y~g)$p.value
  }
  else{
    p<- chisq.test(table(y,g))$p.value
  }
  c("",sub("<","&lt;",format.pval(p,digits = 3, eps=0.001)))
}

baseline_table <- table1(~ AGE + AGEGR1N + AGEGR2N + AGEGR3N + SEX + RACEGR1+ REGION1N + ECOG + ECOGGR1+ ECOGGR2 +
                           SMKHIS + SMKHISGR1 + DIAGSTE + DIAGRFST + DIAGINIT +
                           DIAGINITGR1+ DIAGINITGR2 +DIAGINITGR3 + HISCLSE + HISCLSEGR1+ HISCLSEGR2 + MICNSFL+ PRACTDS + 
                           PRRADYN + PRRBRYN + LIASE + ICNSMTFL + 
                           PCHEMFL+ tl_b + tl_b_wins | plannedtrt, data=table1_baseline,
                         render.continuous=c(.="Mean (SD)",
                                             .="Median [Min,Max]"),
                         topclass="Rtable1-zebra",
                         overall=F,
                         extra.col = list('P-value'=pvalue))
baseline_table
write.xlsx(baseline_table, file="baseline_randomized_table.xlsx",rowNames=F, overwrite = T)
#
#
#
#------------------------

# Table 2: Distribution of baseline patient characteristics among switchers and non-switchers in the control group---------------------

# Create baseline data set for Table 2

table1_baseline<- df_ipcw %>%
  dplyr::filter(time==0)

# Take only control

baseline_control<- subset(table1_baseline, table1_baseline$plannedtrt==0)# n=138
baseline_control$xoind<- ifelse(is.na(baseline_control$xotime),0,1)
table(baseline_control$xoind)

# Labels and units of variables

label(baseline_control$AGE)<- "Age"
units(baseline_control$AGE)<- "Years"

label(baseline_control$AGEGR1N)<- "Age"
units(baseline_control$AGEGR1N)<- "No. (%)"

label(baseline_control$AGEGR2N)<- "Age"
units(baseline_control$AGEGR2N)<- "No. (%)"

label(baseline_control$AGEGR3N)<- "Age"
units(baseline_control$AGEGR3N)<- "No. (%)"

label(baseline_control$SEX)<- "Sex"
units(baseline_control$SEX)<- "No. (%)"

label(baseline_control$RACEGR1)<- "Race"
units(baseline_control$RACEGR1)<- "No. (%)"

label(baseline_control$REGION1N)<- "Geographical region"
units(baseline_control$REGION1N)<- "No. (%)"

label(baseline_control$ECOG)<- "ECOG performance score"
units(baseline_control$ECOG)<- "No. (%)"

label(baseline_control$ECOGGR1)<- "ECOG performance score"
units(baseline_control$ECOGGR1)<- "No. (%)"

label(baseline_control$ECOGGR2)<- "ECOG performance score"
units(baseline_control$ECOGGR2)<- "No. (%)"

label(baseline_control$SMKHIS)<- "History of tobacco use"
units(baseline_control$SMKHIS)<- "No. (%)"

label(baseline_control$SMKHISGR1)<- "History of tobacco use"
units(baseline_control$SMKHISGR1)<- "No. (%)"

label(baseline_control$DIAGSTE)<- "Stage of disease at trial entry"
units(baseline_control$DIAGSTE)<- "No. (%)"

label(baseline_control$DIAGINIT)<- "Initial cancer diagnosis stage"
units(baseline_control$DIAGINIT)<- "No. (%)"

label(baseline_control$DIAGINITGR1)<- "Initial cancer diagnosis stage"
units(baseline_control$DIAGINITGR1)<- "No. (%)"

label(baseline_control$DIAGINITGR2)<- "Initial cancer diagnosis stage"
units(baseline_control$DIAGINITGR2)<- "No. (%)"

label(baseline_control$DIAGINITGR3)<- "Initial cancer diagnosis stage"
units(baseline_control$DIAGINITGR3)<- "No. (%)"

label(baseline_control$DIAGRFST)<- "Time since initial diagnosis"
units(baseline_control$DIAGRFST)<- "Months"

label(baseline_control$HISCLSE)<- "Histologic Type"
units(baseline_control$HISCLSE)<- "No. (%)"

label(baseline_control$HISCLSEGR1)<- "Histologic Type"
units(baseline_control$HISCLSEGR1)<- "No. (%)"

label(baseline_control$HISCLSEGR2)<- "Histologic Type"
units(baseline_control$HISCLSEGR2)<- "No. (%)"

label(baseline_control$MICNSFL)<- "Measurable intracranial CNS disease"
units(baseline_control$MICNSFL)<- "No. (%)"

label(baseline_control$PRACTDS)<- "Previous intake of anti-cancer therapy"
units(baseline_control$PRACTDS)<- "No. (%)"

label(baseline_control$PRRADYN)<- "Previous radiation therapy"
units(baseline_control$PRRADYN)<- "No. (%)"

label(baseline_control$PRRBRYN)<- "Previous radiation therapy to the brain"
units(baseline_control$PRRBRYN)<- "No. (%)"

label(baseline_control$LIASE)<- "Lung involvement at study entry"
units(baseline_control$LIASE)<- "No. (%)"

label(baseline_control$ICNSMTFL)<- "Brain metastasis"
units(baseline_control$ICNSMTFL)<- "No. (%)"

label(baseline_control$PCHEMFL)<- "Previous chemotherapy"
units(baseline_control$PCHEMFL)<- "No. (%)"

label(baseline_control$tl_b)<- "Tumour lesion size"
units(baseline_control$tl_b)<- "cm"

label(baseline_control$tl_b_wins)<- "Tumour lesion size"
units(baseline_control$tl_b_wins)<- "cm"

# P-value

pvalue<- function(x,...){
  y<- unlist(x)
  g<- factor(rep(1:length(x), times=sapply(x,length)))
  if(is.numeric(y)){
    p<- wilcox.test(y~g)$p.value
  }
  else{
    p<- chisq.test(table(y,g))$p.value
  }
  c("",sub("<","&lt;",format.pval(p,digits = 3, eps=0.001)))
}


baseline_control_table <- table1(~ AGE + AGEGR1N + AGEGR2N + AGEGR3N + SEX + RACEGR1+ ECOG + ECOGGR1 + ECOGGR2 +
                                   SMKHIS + SMKHISGR1 + DIAGSTE + DIAGRFST + DIAGINIT +
                                   DIAGINITGR1+ DIAGINITGR2 + DIAGINITGR3 + HISCLSE + HISCLSEGR1+ HISCLSEGR2+ MICNSFL+ PRACTDS + 
                                   PRRADYN + PRRBRYN + LIASE + ICNSMTFL + 
                                   PCHEMFL + tl_b + tl_b_wins | xoind, data=baseline_control,
                                 render.continuous=c(.="Mean (SD)",
                                                     .="Median [Min,Max]"),
                                 topclass="Rtable1-zebra",
                                 overall=F,
                                 extra.col = list('P-value'=pvalue))
baseline_control_table
write.xlsx(baseline_control_table, file="baseline_control_table.xlsx",rowNames=F, overwrite = T)
#
#
#
#------------------------

# Data Preparation 2 (should be after baseline tables) ---------------------------
# Change variables to numeric

var_ny <- c("PRACTDS","PRRADYN","PRRBRYN","MICNSFL","ALKFDA","ICNSMTFL","PCHEMFL")
df_ipcw[var_ny]<- lapply(df_ipcw[var_ny],function(x){
  as.numeric(factor(x, levels = c("N","Y")))-1})

df_ipcw$RACEGR1<- as.numeric(factor(df_ipcw$RACEGR1, levels = c("Non-Asian","Asian")))-1
df_ipcw$SEX<- as.numeric(factor(df_ipcw$SEX, levels = c("M","F")))-1
df_ipcw$DIAGSTE<- as.numeric(factor(df_ipcw$DIAGSTE, levels = c("IV","IIIB")))-1

binary_vars<- sapply(df_ipcw, function(x) is.factor(x)&&length(levels(x))==2)
df_ipcw[binary_vars]<- lapply(df_ipcw[binary_vars],function(x) as.numeric(as.character(x)))
#
#
#
#------------------------

# Exploring df_ipcw dataset ------------------------

# Total Person months
nrow(df_ipcw)# 8807 with administrative censoring at 48 months

# Sample Size
n<- length(unique(df_ipcw$id))
n # 275

# Number of observations at each follow up month
table(df_ipcw$time)

# Number of censoring vs deaths
table(df_ipcw$censoringtd_new)# Correct 275-183= 92 Deaths
#
#
#
#------------------------

# Data Preparation part 3 ------------------------

# Create maxtime: max amount of time for each person for Survival analysis
df_ipcw<- df_ipcw %>%
  dplyr::group_by(id)%>%
  dplyr:: mutate(maxtime= max(time))

# Create baseline data set
baseline<- df_ipcw %>%
  dplyr::filter(time==0)
#
#
#
#------------------------

# Explore  baseline dataset------------------------

with(baseline, table(plannedtrt))

# Number and proportion of deaths per trt arm
with(baseline, table(deathind))
with(baseline, table(plannedtrt, deathind))
with(baseline, round(100*prop.table(table(plannedtrt, deathind),1),1))
#
#
#
#------------------------

# Save data for ITT, remove switchers and trt as TVC analyses ------------------------
## Set IDs from 1 to 275 

save(df_ipcw, file = "df_ipcw.rda")
save(baseline, file = "baseline.rda")
#
#
#
#---------------------------

# Data Preparation 4 for Censor at switching, IPCW analysis and parametric g-formula---------------------------

# Create new variables
# Create censoring variable when people switch

df_ipcw_pp<- df_ipcw %>%
  dplyr:: group_by(id)%>%
  dplyr::mutate(
    cens_visit=ifelse(is.na((which(xotd %in% 1)[1])),max(time),(which(xotd %in% 1)[1]-2)),
    cens_new= ifelse(cens_visit==time,1,ifelse(cens_visit<time,NA,0)),
    maxvisit_cens= ifelse(cens_visit==-1,0,cens_visit),
    deathoverall_new= ifelse(is.na(cens_new),NA,
                             ifelse(is.na((which(deathtd %in% 1)[1])),0,
                                    ifelse((which(deathtd %in%1)[1]-1)<= maxvisit_cens,1,0)))
  )%>%
  dplyr::ungroup()

# Create baseline data set
baseline2<- df_ipcw_pp %>%
  dplyr::filter(time==0)
colnames(baseline2)

# Create AGE2
df_ipcw_pp$AGE2<- df_ipcw_pp$AGE^2
table(df_ipcw_pp$xotd)

# Save data for Censor at switching, IPCW and parametric g-formula analysis  ------------------------
save(df_ipcw_pp, file = "df_ipcw_pp.rda")
save(baseline2, file = "baseline2.rda")
#
#
#
#------------------------

# Summary for df_ipcw & baseline data set------------------------

# df_ipcw_pp
summary(df_ipcw_pp)

summary_df<- as.data.frame(summary(df_ipcw_pp))
write.xlsx(summary_df, file="summary_df.xlsx")#,rowNames=F,overwrite = T)

summary_df0<- as.data.frame(summary(df_ipcw_pp[df_ipcw_pp$plannedtrt==0,]))
write.xlsx(summary_df0, file="summary_df0.xlsx")#,rowNames=F,overwrite = T)

summary_df1<- as.data.frame(summary(df_ipcw_pp[df_ipcw_pp$plannedtrt==1,]))
write.xlsx(summary_df1, file="summary_df1.xlsx")#,rowNames=F,overwrite = T)


# Baseline2

summary(df_ipcw_pp[df_ipcw_pp$time==0,])

summary_df_baseline<- as.data.frame(summary(df_ipcw_pp[df_ipcw_pp$time==0,]))
write.xlsx(summary_df_baseline, file="summary_df_baseline.xlsx")#,rowNames=F,overwrite = T)

summary_df_baseline0<- as.data.frame(summary(df_ipcw_pp[df_ipcw_pp$time==0 & df_ipcw_pp$plannedtrt==0,]))
write.xlsx(summary_df_baseline0, file="summary_df_baseline0.xlsx")#,rowNames=F,overwrite = T)

summary_df_baseline1<- as.data.frame(summary(df_ipcw_pp[df_ipcw_pp$time==0 & df_ipcw_pp$plannedtrt==1,]))
write.xlsx(summary_df_baseline1, file="summary_df_baseline1.xlsx")#,rowNames=F,overwrite = T)
#
#
#
#
#