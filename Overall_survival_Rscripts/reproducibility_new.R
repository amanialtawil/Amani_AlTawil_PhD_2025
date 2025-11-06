# Author: Amani Tawil
# Date: December 2023
# Trial: Takeda Trial_AP26113-13-301
# Methods: IPCW to adjust for LOFU & switching 
# References: Robins 2000 - Cole and Hernan 2008 - Sullivan 2020 - Murray 2021 
# Data sets: df_ipcw_pp (person-time format) & baseline2 (wide)
#
#
#
# Set Working directory---------------------------

setwd("V:\\R_files_Amani\\R_files_Amani_AP26113-13-301")
getwd()
#
#
#
#---------------------------
#
# Load datasets---------------------------

options("install.lock"=FALSE)
load("df_ipcw_pp.Rda")
load("baseline2.Rda")

# Prevent scientific notation

options(scipen=999)

# Set k (for time) to 48, 42 and 36 months

k<- 48
k1<- 42
k2<- 36
#
#
#
#---------------------------
#
# Install required Packages---------------------------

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
if(!require("rms"))install.packages("rms")
library(rms)
#if(!require("gfoRmula"))install.packages("gfoRmula") # Iam using the github version # VIVLI needs to load it
#library(gfoRmula)
#
#
#
#---------------------------
#
#
# Analysis---------------
df_xotd<- df_ipcw_pp[complete.cases(df_ipcw_pp$xotd),]
takeda_control<- df_xotd[df_xotd$plannedtrt==0,]
takeda_exp<- df_xotd[df_xotd$plannedtrt==1,]


class(takeda_control$ECOG)
takeda_control$ECOG<- as.numeric(takeda_control$ECOG)-1
takeda_control$ecogtd<- as.numeric(takeda_control$ecogtd)-1

#
# Specification: Takeda

nmodel_xotd_0<- glm(xotd ~ time + time2 + I(time^3) + AGE + DIAGINITGR3 + ECOG + 
                      MICNSFL + RACEGR1 + SEX + SMKHIS + STRATRAN + HISCLSE,
                    data=takeda_control, family =binomial())
summary(nmodel_xotd_0)

#
#
# Predict Takeda
takeda_control$pnumerator2_0<- predict(nmodel_xotd_0, newdata=takeda_control, type='response')
takeda_exp$pnumerator2_0<- 0
#
#
### Specification: Takeda
dmodel_xotd_0<- glm(
  xotd ~ time + time2 + I(time^3) + AGE + DIAGINITGR3 + ECOG + 
    MICNSFL + RACEGR1 + SEX + SMKHIS + STRATRAN + HISCLSE + icprogtd + ecogtd + tltd,   
  data=takeda_control,
  family =binomial())
summary(dmodel_xotd_0)
#
#
# Predict Takeda
takeda_control$pdenominator2_0<- predict(dmodel_xotd_0, newdata=takeda_control, type='response')
takeda_exp$pdenominator2_0<- 0
#
#
takeda_control<- takeda_control[order(takeda_control$id,takeda_control$time),]
takeda_exp<- takeda_exp[order(takeda_exp$id,takeda_exp$time),]
#
# Takeda control
summary(takeda_control$xotd)
class(takeda_control$xotd)
#takeda_control$xotd<- as.numeric(takeda_control$xotd)-1

takeda_control<- takeda_control%>%
  dplyr::mutate(num2= xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0),        
                den2= xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0),
                num2= ifelse(time==0,1,num2),
                den2= ifelse(time==0,1,den2)) %>%
  dplyr:: group_by(id) %>%
  dplyr:: mutate(
    n2= cumprod(num2),
    d2= cumprod(den2)
  )%>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    stabwt2= n2/d2,
    wt2=1/d2
  )
x<- summary(takeda_control$wt2)
y<- summary(takeda_control$stabwt2)
round(sd(y),2)
#
# Takeda exp
summary(takeda_exp$xotd)
class(takeda_exp$xotd)


takeda_exp<- takeda_exp%>%
  dplyr::mutate(num2= xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0),        
                den2= xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0),
                num2= ifelse(time==0,1,num2),
                den2= ifelse(time==0,1,den2)) %>%
  dplyr:: group_by(id) %>%
  dplyr:: mutate(
    n2= cumprod(num2),
    d2= cumprod(den2)
  )%>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    stabwt2= n2/d2,
    wt2=1/d2
  )
x<- summary(takeda_exp$wt2)
y<- summary(takeda_exp$stabwt2)
round(sd(y),2)
#
#
takeda_df<- rbind(takeda_control,takeda_exp)
table(takeda_df$xotd, useNA = "always")
#
#
# Weight truncation for stabilized weights:
percentile_98 <- quantile(takeda_df$stabwt2, 0.98, na.rm = T)
takeda_df$tstabwt2<- takeda_df$stabwt2
takeda_df$tstabwt2[takeda_df$stabwt2>percentile_98]<- percentile_98
summary(takeda_df$tstabwt2);quantile(takeda_df$tstabwt2, p=c(0.01,0.1,0.25,0.5,0.75,0.9,0.95,0.99,0.995))



#
#
data= takeda_df[takeda_df$xotd==0,]
table(data$xotd, useNA = "always")
#
#
z<- round(summary(data$wt2),2);quantile(data$wt2, p=c(0.01,0.1,0.25,0.5,0.75,0.9,0.95,0.99,0.995,1))
z
round(sd(z),2)
#
y<- round(summary(data$stabwt2),2);quantile(data$stabwt2, p=c(0.01,0.1,0.25,0.5,0.75,0.9,0.95,0.99,0.995))
y
round(sd(y),2)
#
x<- round(summary(data$tstabwt2),2);quantile(data$tstabwt2, p=c(0.01,0.1,0.25,0.5,0.75,0.9,0.95,0.99,0.995))
x
round(sd(x),2)
#
#
# Takeda: CoxPH Weighted Outcome Model--------------
# Weighted conditional HR for switching using Cox: tin & tout
data.xo = takeda_df[takeda_df$xotd==0,]

# wtmodel_xotd.takeda <- coxph(Surv(time, time+1, deathtd) ~ plannedtrt + cluster(id) + strata(PCHEMFL) + strata(ICNSMTFL), data = data.xo, weights= stabwt2, ties = ("breslow")) # 
# summary(wtmodel_xotd.takeda)

wtmodel_xotd.takeda <- coxph(Surv(time, time+1, deathtd) ~ plannedtrt + cluster(id) + strata(PCHEMFL) + strata(ICNSMTFL) +
                             AGE + DIAGINITGR3 + ECOG + 
                               MICNSFL + RACEGR1 + SEX + SMKHIS + HISCLSE, data = data.xo, weights= stabwt2, ties = ("breslow")) # 
summary(wtmodel_xotd.takeda)

HR<- exp(coef(wtmodel_xotd.takeda))
SE_robust <- sqrt(wtmodel_xotd.takeda[["var"]])
CI<- exp(confint(wtmodel_xotd.takeda))
lowerCI<- CI[,1]
upperCI<- CI[,2]
output<- data.frame(HR=HR, CI=CI)
output<- round(output,2)
output
write.csv(output,file="V:/R_files_Amani/R_files_Amani_AP26113-13-301/Amani_export_results_new/to VIVLI/Tables in Manuscript/IPCW/IPCW_Takeda_reproducibility.csv",row.names = T)