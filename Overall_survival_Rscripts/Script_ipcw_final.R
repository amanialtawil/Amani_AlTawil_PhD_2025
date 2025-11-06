# Author: Amani Tawil
# Date: December 2023
# Trial: Takeda Trial_AP26113-13-301
# Methods: IPCW to adjust for LTFU & switching 
# References: Robins 2000 - Cole and Hernan 2008 - Sullivan 2020 - Murray 2021 
# Data sets: df_ipcw_pp (person-time format)
#-------------------------------------------------------------------------------
# Set Working directory---------------------------------------------------------

setwd("V:\\R_files_Amani\\treatment_switching")
getwd()
dir()
#
#
#-------------------------------------------------------------------------------
# Load datasets-----------------------------------------------------------------

options("install.lock"=FALSE)
load("df_ipcw_pp.Rda")
#
#
#
# Prevent scientific notation

options(scipen=999)
#
#
#
# Set k (for time) to 48 months

k<- 48
#
#
#
#-------------------------------------------------------------------------------
# Install required Packages-----------------------------------------------------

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
#
#
#
#-------------------------------------------------------------------------------
# Section V:  IPCW -------------------------------------------------------------
#
#
#-------------------------------------------------------------------------------
# Helper function which generates bootstrap data--------------------------------

create_bootstrap_data <- function(data){
  # Selecting which IDs are included in the bootstrap sample
  n_ids <- length(unique(data$id))
  ids_dt <- as.data.table(sample(1:n_ids, n_ids, replace = TRUE))
  ids_dt[, 'bid' := 1:n_ids]
  colnames(ids_dt) <- c("id", "bid")
  
  # Merging the new ID data set to the original data set
  resample_data <- as.data.table(data)
  setkey(resample_data, "id")
  resample_data <- resample_data[J(ids_dt), allow.cartesian = TRUE]
  resample_data[, 'id' := resample_data$bid]
  resample_data[, 'bid' := NULL]
  
  return(as.data.frame(resample_data))
}
#
#
#
#-------------------------------------------------------------------------------
# Analysis 1: Lost to follow-up-------------------------------------------------------------

load("df_ipcw_pp.Rda")
#
#
#
# Selection of covariates that predict death in Control-------------------------
# Done in the switching section 

# Conclusion (predictors of death)
### SMKHISGR1 + STRATRAN + ecogtdGR2 (with 3 approaches)
### AGE + MICNSFL + tltd_wins + progtime (with 2 approaches)
### trttd (with 1 approach and 2 from glm)
### LIASE + DIAGINITGR3 (with 2 approaches).. not step function explore without
#
#
#
# Selection of covariates that predict death in Experimental  ------------------
# Selection of covariates that predict death in uncensored progressors
# We restricted our analysis to progressors because of the primary endpoint PFS
# composite of death, progression..

df_censoring<- df_ipcw_pp

data_lofu=df_censoring[df_censoring$censoringtd_new==0 & df_censoring$progtd==1,]
table(data_lofu$censoringtd_new,data_lofu$deathtd,useNA = "always")
table(data_lofu$progtd,data_lofu$deathtd)
#
#
#
#
# Model selection for exp arm using glm

xom_0 <- glm(
  deathtd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL +  DIAGINITGR3
  + PRRADYN + STRATRAN + ECOGGR1 + tl_b_wins
  + ecogtdGR2 + tltd_wins + icprogtd + progtime
  + time2 # AIC/BIC
  + AGE2 # AIC/BIC
  #+ tl_b_wins2
  #+ tltd_wins2
  + progtime2,
  #+ I(time^3), #+  I(AGE^3) +  I(tl_b_wins^3) + I(tltd_wins^3) + I(progtime^3),
  data=data_lofu[data_lofu$plannedtrt==1,],
  family = binomial())
summary(xom_0)
#library(MASS)
AIC(xom_0)
BIC(xom_0)
#  with time etc.
# 299.9017 with time 2 etc.***
#  with time 3 etc.
stepAIC(xom_0, direction = "both") 
# with time2 etc. 
#time + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3 + PRRADYN + STRATRAN + ECOGGR1 + 
#ecogtdGR2 + tltd_wins + icprogtd + progtime + time2 + AGE2 + progtime2


xom_0 <- miceadds::glm.cluster(
  deathtd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3 # DIAGSTE irrelevant 
  + PRRADYN + STRATRAN + ECOGGR1 + tl_b_wins # + PRACTDS removed from all analysis captured in strata?
  + ecogtdGR2 + tltd_wins + icprogtd + progtime
  + time2 + AGE2 + progtime2,
  #+ tl_b_wins2 + tltd_wins2
  #+ I(time^3) +  I(AGE^3) +  I(tl_b_wins^3) + I(tltd_wins^3) + I(progtime^3),
  data=data_lofu[data_lofu$plannedtrt==1,],
  family=binomial(link= "logit"),
  cluster="id")
summary(xom_0)
# P value<=0.2
###time + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3 + 
### STRATRAN + ECOGGR1 + ecogtdGR2 + tltd_wins + icprogtd + progtime + time2 + AGE2 + tl_b_wins2 +progtime2
est<- coef(xom_0)
exp(est)
# OR<0.75, OR>1.33
### SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3 + 
###PRRADYN + STRATRAN + ECOGGR1 + ecogtdGR2 + icprogtd + progtime
#
#
#
# Result: time + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR2 + icprogtd +progtime(with 3 approaches)
# time2 + PRRADYN + AGE2 + progtime2 + tltd_wins (with 2 approaches) + AGE + 

#
# Model selection for exp arm using Cox
library(MASS)
class(data_lofu$deathtd)
lofum_0<- coxph(
  Surv(time, time+1, deathtd) ~ 
    AGE + SEX + RACEGR1 + SMKHISGR1  + LIASE + MICNSFL +  DIAGINITGR3 + # DIAGSTE irrelevant
    PRRADYN + STRATRAN + ECOGGR1 + tl_b_wins + # PRACTDS removed
    ecogtdGR2 + tltd_wins + icprogtd + progtime + cluster(id),
  data=data_lofu[data_lofu$plannedtrt==1,], ties = "breslow")
stepAIC(lofum_0, direction = "both")
# StepAIC: AGE + RACEGR1 + LIASE + MICNSFL + DIAGINITGR3 + PRRADYN + STRATRAN + ECOGGR1 + tltd_wins + icprogtd
summary(lofum_0)
# P value<=0.2
### AGE + RACEGR1  + LIASE + MICNSFL + DIAGINITGR3 + PRRADYN + STRATRAN + ECOGGR1 + ecogtdGR2 + tltd_wins + icprogtd + progtime
# OR<0.75, OR>1.33
### SEX + RACEGR1 + SMKHISGR1 + LIASE +  MICNSFL + DIAGINITGR3 + PRRADYN + STRATRAN + ECOGGR1 + ecogtdGR2 + icprogtd
#
#
# result:
### AGE + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2 + tltd_wins + icprogtd + progtime + RACEGR1 + SMKHISGR1 + MICNSFL + DIAGINITGR3 +PRRADYN

#
# Conclusion:
### AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2 + tltd_wins + icprogtd + progtime + RACEGR1 + SMKHISGR1 + MICNSFL + DIAGINITGR3 +
### PRRADYN + time + time2 + AGE2 + progtime2
#
#
#
#
# Selection of covariates that predict censoring (from those that predict survival) in control ---------------

df_censoring<- df_ipcw_pp

# Data:
data0 = df_censoring[df_censoring$plannedtrt==0,]
class(data0$censoringtd_new)
data0$censoringtd_new<- as.numeric(data0$censoringtd_new)-1
table(data0$censoringtd_new)
table(data0$trttd)
#
#
### pooled logistic regression
model.lofu1<- glm(
  censoringtd_new ~ time 
  + SMKHISGR1 + STRATRAN + ecogtdGR2 + AGE + MICNSFL + tltd_wins + progtd + trttd 
  + LIASE + DIAGINITGR3
  + time2
  + AGE2,
  #+ tltd_wins2,
  data = data0,
  family=binomial(link= "logit"))
#library(MASS)
AIC(model.lofu1)
BIC(model.lofu1)
#  with time etc.
#  569.747 with time 2 etc.***
#  with time 3 etc.
summary(model.lofu1)
stepAIC(model.lofu1, direction = "both") 
# with time2 etc. 
# time + AGE + tltd_wins + progtd + time2 + AGE2
#
model.lofu1.cluster<- miceadds::glm.cluster(
  censoringtd_new ~ time 
  + SMKHISGR1 + STRATRAN + ecogtdGR2 + AGE + MICNSFL + tltd_wins + progtd + trttd 
  + LIASE + DIAGINITGR3
  + time2 + AGE2,
  #+ tltd_wins2
  data = data0,
  family=binomial(link= "logit"),
  cluster="id")
summary(model.lofu1.cluster)
# P value<=0.2
### time + STRATRAN + AGE + tltd_wins +  DIAGINITGR3 + AGE2 +  time2

est<- coef(model.lofu1.cluster)
exp(est)
# OR<0.75, OR>1.33
### STRATRAN + ecogtdGR2 + AGE +  progtd + LIASE + DIAGINITGR3       
#
#
# Result:
### time + AGE + tltd_wins + progtd + time2 + AGE2 + STRATRAN + DIAGINITGR3 
### + LIASE + ecogtdGR2 ???



# Conclusion: 
### time + AGE + tltd_wins + progtd + time2 + AGE2 + STRATRAN + DIAGINITGR3
### + LIASE + ecogtdGR2 ???



# Selection of covariates that predict censoring in exp ------------------------

df_censoring<- df_ipcw_pp

# Data:
data1 = df_censoring[df_censoring$plannedtrt==1,]
class(data1$censoringtd_new)
data1$censoringtd_new<- as.numeric(data1$censoringtd_new)-1
table(data1$censoringtd_new)
table(data1$trttd)
#
#

### pooled logistic regression
model.lofu1<- glm(
  censoringtd_new ~ time 
  + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2 + tltd_wins + icprogtd 
  + progtd + RACEGR1 + SMKHISGR1 + MICNSFL + DIAGINITGR3 + PRRADYN
  + time2,
  #+ AGE2,
  #+ tltd_wins2,
  data = data1,
  family=binomial(link= "logit"))
#library(MASS)
AIC(model.lofu1)
BIC(model.lofu1)
# with time etc.
# with time 2 etc.***
# with time 3 etc.
summary(model.lofu1)
stepAIC(model.lofu1, direction = "both") 
# with time2:
# time + ECOGGR1 + ecogtdGR2 + icprogtd + progtd + SMKHISGR1 + time2 
#
model.lofu1.cluster<- miceadds::glm.cluster(
  censoringtd_new ~ time 
  + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2 + tltd_wins + icprogtd 
  + progtd + RACEGR1 + SMKHISGR1 + MICNSFL + DIAGINITGR3 + PRRADYN
  + time2,
  #+ AGE2,
  #+ tltd_wins2,
  data = data1,
  family=binomial(link= "logit"),
  cluster="id")
summary(model.lofu1.cluster)
# P value<=0.2
### time + LIASE + ECOGGR1 + ecogtdGR2 + icprogtd + progtd + SMKHISGR1 + time2
### DIAGINITGR3 + tltd_wins ??
est<- coef(model.lofu1.cluster)
exp(est)
# OR<0.75, OR>1.33
### time + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2 + icprogtd 
### + progtd + RACEGR1  + SMKHISGR1 + DIAGINITGR3
#
#
## Result:
### time + ECOGGR1 + ecogtdGR2 + icprogtd + progtd + SMKHISGR1 + time2 
### SEX + LIASE + DIAGINITGR3 + RACEGR1??



# Conclusion: 
### time + SEX + ECOGGR1 + ecogtdGR2 + icprogtd + progtd + SMKHISGR1 + time2
### LIASE + DIAGINITGR3 + RACEGR1??
#
#
# Table for adjusted OR of lofu/censoring in Control arm (pooled logistic regression)--FULL MODEL------
# Full Model
# Data:

df_censoring<- df_ipcw_pp

data0 = df_censoring[df_censoring$plannedtrt==0,]
class(data0$censoringtd_new)
#
#
cs.logit<- glm(
  censoringtd_new ~ AGE + AGE2 + DIAGINITGR3 + MICNSFL + LIASE + STRATRAN 
  + SMKHISGR1 + time + time2 + ecogtdGR2 + tltd_wins 
  + progtd
  + trttd,
  data = data0, family=binomial(link = 'logit'))
AIC(cs.logit)
BIC(cs.logit)
summary(cs.logit)
stepAIC(cs.logit, direction = "both")
# AGE + AGE2 + time + time2 + tltd_wins + progtd
# Estimate
estimate<- coef(cs.logit)
round(estimate,3)
# SE Estimate
se_estimate<- summary(cs.logit)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(cs.logit, vcov=vcovHC(cs.logit, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
# OR
OR<- exp(coef(cs.logit))
round(OR,3)
# CI using SE
lower<- exp(estimate - 1.96*se_estimate)
round(lower,2)
upper<- exp(estimate + 1.96*se_estimate)
round(upper,2)
# CI using robust SE
lower_robust<- exp(estimate - 1.96*robust_se_estimate)
round(lower_robust,3)
upper_robust<- exp(estimate + 1.96*robust_se_estimate)
round(upper_robust,3)
# Wald test
wald_robust<- estimate/robust_se_estimate
round(wald_robust,3)
# P-value
p_robust<- 2*(1-pnorm(abs(wald_robust))) 
p_robust
#
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust,p_robust)
round(table,3)
write.csv(table,file="lofu_contol_full.csv")
#
#
#
# Table for adjusted OR of lofu/censoring in Control arm (pooled logistic regression)--Restricted MODEL------
# Restricted Model
# Data:

df_censoring<- df_ipcw_pp

data0 = df_censoring[df_censoring$plannedtrt==0,]
class(data0$censoringtd_new)
data0$censoringtd_new<- as.numeric(data0$censoringtd_new)-1
#
#
cs.logit<- glm(
  censoringtd_new ~ AGE + AGE2 + DIAGINITGR3 + STRATRAN + time + time2 
  + tltd_wins + progtd,
  data = data0, family=binomial(link = 'logit'))
AIC(cs.logit)
BIC(cs.logit)
summary(cs.logit)
stepAIC(cs.logit, direction = "both")
# AGE + AGE2 + time + time2 + tltd_wins + progtd
# Estimate
estimate<- coef(cs.logit)
round(estimate,3)
# SE Estimate
se_estimate<- summary(cs.logit)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(cs.logit, vcov=vcovHC(cs.logit, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(cs.logit))
round(OR,3)
# CI using SE
lower<- exp(estimate - 1.96*se_estimate)
round(lower,3)
upper<- exp(estimate + 1.96*se_estimate)
round(upper,3)
# CI using robust SE
lower_robust<- exp(estimate - 1.96*robust_se_estimate)
round(lower_robust,3)
upper_robust<- exp(estimate + 1.96*robust_se_estimate)
round(upper_robust,3)
# Wald test
wald_robust<- estimate/robust_se_estimate
round(wald_robust,3)
# P-value
p_robust<- 2*(1-pnorm(abs(wald_robust))) 
p_robust
#
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust,p_robust)
round(table,3)
write.csv(table,file="lofu_contol_restricted.csv")
#
#
#
# Table for adjusted OR of lofu/censoring in Exp arm (pooled logistic regression)--FULL MODEL------
#  Full Model

df_censoring<- df_ipcw_pp

# Data:
data1 = df_censoring[df_censoring$plannedtrt==1,]
class(data1$censoringtd_new)
data1$censoringtd_new<- as.numeric(data1$censoringtd_new)-1
#
#
cs.logit<- glm(
  censoringtd_new ~ AGE + AGE2 + SEX + RACEGR1 + DIAGINITGR3 + MICNSFL + LIASE 
  + ECOGGR1 + STRATRAN + SMKHISGR1 + PRRADYN + time + time2 + ecogtdGR2 
  + tltd_wins + icprogtd + progtd,
  data = data1, family=binomial(link = 'logit'))
AIC(cs.logit)
BIC(cs.logit)
summary(cs.logit)
stepAIC(cs.logit, direction = "both")
# AGE + AGE2 + SEX + ECOGGR1 + SMKHISGR1 + time + time2 + ecogtdGR2 + icprogtd + progtd
# Estimate
estimate<- coef(cs.logit)
round(estimate,3)
# SE Estimate
se_estimate<- summary(cs.logit)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(cs.logit, vcov=vcovHC(cs.logit, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(cs.logit))
round(OR,3)
# CI using SE
lower<- exp(estimate - 1.96*se_estimate)
round(lower,3)
upper<- exp(estimate + 1.96*se_estimate)
round(upper,3)
# CI using robust SE
lower_robust<- exp(estimate - 1.96*robust_se_estimate)
round(lower_robust,3)
upper_robust<- exp(estimate + 1.96*robust_se_estimate)
round(upper_robust,3)
# Wald test
wald_robust<- estimate/robust_se_estimate
round(wald_robust,3)
# P-value
p_robust<- 2*(1-pnorm(abs(wald_robust))) 
p_robust
#
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust,p_robust)
round(table,3)
write.csv(table,file="lofu_exp_full.csv")
#
#
#
# Table for adjusted OR of lofu/censoring in Exp arm (pooled logistic regression)--Restricted MODEL------
#  Full Model
# Data:

df_censoring<- df_ipcw_pp

data1 = df_censoring[df_censoring$plannedtrt==1,]
class(data1$censoringtd_new)
data1$censoringtd_new<- as.numeric(data1$censoringtd_new)-1
#
#
cs.logit<- glm(
  censoringtd_new ~ AGE + AGE2 + SEX + DIAGINITGR3 + ECOGGR1 + SMKHISGR1 
  +time + time2 + ecogtdGR2 + icprogtd + progtd,
  data = data1, family=binomial(link = 'logit'))
AIC(cs.logit)
BIC(cs.logit)
summary(cs.logit)
stepAIC(cs.logit, direction = "both")
# AGE + AGE2 + SEX + ECOGGR1 + SMKHISGR1 + time + time2 + ecogtdGR2 + icprogtd + progtd
# Estimate
estimate<- coef(cs.logit)
round(estimate,3)
# SE Estimate
se_estimate<- summary(cs.logit)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(cs.logit, vcov=vcovHC(cs.logit, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(cs.logit))
round(OR,3)
# CI using SE
lower<- exp(estimate - 1.96*se_estimate)
round(lower,3)
upper<- exp(estimate + 1.96*se_estimate)
round(upper,3)
# CI using robust SE
lower_robust<- exp(estimate - 1.96*robust_se_estimate)
round(lower_robust,3)
upper_robust<- exp(estimate + 1.96*robust_se_estimate)
round(upper_robust,3)
# Wald test
wald_robust<- estimate/robust_se_estimate
round(wald_robust,3)
# P-value
p_robust<- 2*(1-pnorm(abs(wald_robust))) 
p_robust
#
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust,p_robust)
round(table,3)
write.csv(table,file="lofu_exp_restricted.csv")
#
#
#
### LTFU adjusted analysis------------------------------------------------------

df_censoring<- df_ipcw_pp

analyses.boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  dd$wt1 <- NULL
  dd$stabwt1<- NULL
  knots0 = Hmisc::rcspline.eval(dd$time, knots.only = T, pc=T)
  knots1 = Hmisc::rcspline.eval(dd$AGE, knots.only = T, pc=T)
  knots2 = Hmisc::rcspline.eval(df_censoring$tltd_wins, knots.only = T, pc=T)
  
  ## Step 2: Fit the weight models based on dd
  ## Important: uncomment and execute only one specification at a time
  
  # Spec 1----------------------------------------------------------------------

  # Numerator control for LTFU
  nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
                       data=dd[dd$plannedtrt==0,], family =binomial())

  # Numerator exp for LTFU
   nmodel_lofu_1<- glm(censoringtd_new ~ time + time2,
                      data=dd[dd$plannedtrt==1,], family =binomial())

  # Predict
   dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
   dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')

  # Denominator control for LTFU
   dmodel_lofu_0<- glm(
     censoringtd_new ~ time + SMKHISGR1 + STRATRAN + ecogtdGR2
     + AGE + MICNSFL + tltd_wins + progtd + trttd + LIASE + DIAGINITGR3
    + time2
     + AGE2,
     data=dd[dd$plannedtrt==0,],
     family =binomial())

  # Denominator exp for LTFU
   dmodel_lofu_1<- glm(
     censoringtd_new ~ time + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2
     + tltd_wins + icprogtd + progtd + RACEGR1 + SMKHISGR1 + MICNSFL
     + DIAGINITGR3 + PRRADYN + time2 + AGE2,
     data=dd[dd$plannedtrt==1,],
     family =binomial())

  # Predict
  dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
  dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')
  #
  # 
  # Spec 2----------------------------------------------------------------------

  # # Numerator control for LTFU
  # nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
  #                     data=dd[dd$plannedtrt==0,], family =binomial())
  # 
  # # Numerator exp for LTFU
  # nmodel_lofu_1<- glm(censoringtd_new ~ time + time2,
  #                     data=dd[dd$plannedtrt==1,], family =binomial())
  # 
  # # Predict
  # dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
  # dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')
  # 
  # # Denominator control for LTFU
  # dmodel_lofu_0<- glm(
  #   censoringtd_new ~ time  + STRATRAN
  #   + AGE + DIAGINITGR3 + tltd_wins
  #   + time2
  #   + AGE2
  #   + progtd,
  #   data=dd[dd$plannedtrt==0,],
  #   family =binomial())
  # 
  # # Denominator exp for LTFU
  # dmodel_lofu_1<- glm(
  #   censoringtd_new ~ time + SEX + ECOGGR1 + ecogtdGR2 + icprogtd + progtd + SMKHISGR1
  #   + time2
  #   + DIAGINITGR3
  #   + AGE + AGE2,
  #   data=dd[dd$plannedtrt==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
  # dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')
  # 
  # 
  # Spec 3----------------------------------------------------------------------
# 
#   # Numerator control for LTFU
#   nmodel_lofu_0<- glm(censoringtd_new ~ rcs(time,knots0),
#                       data=dd[dd$plannedtrt==0,], family =binomial())
# 
#   # Numerator exp for LTFU
#   nmodel_lofu_1<- glm(censoringtd_new ~ rcs(time,knots0),
#                       data=dd[dd$plannedtrt==1,], family =binomial())
# 
#   # Predict
#   dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
#   dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')
# 
#   # Denominator control for LTFU
#   dmodel_lofu_0<- glm(
#     censoringtd_new ~ rcs(time,knots0)
#     + SMKHISGR1 + STRATRAN + ecogtdGR2
#     + rcs(AGE,knots1)
#     + MICNSFL
#     + rcs(tltd_wins,knots2)
#     + progtd + trttd + LIASE + DIAGINITGR3,
#     data=dd[dd$plannedtrt==0,],
#     family =binomial())
# 
#   # Denominator exp for LTFU
#   dmodel_lofu_1<- glm(
#     censoringtd_new ~ rcs(time,knots0)
#     + rcs(AGE,knots1)
#     + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR2
#     + rcs(tltd_wins,knots2)
#     + icprogtd + progtd + RACEGR1 + SMKHISGR1 + MICNSFL
#     + DIAGINITGR3 + PRRADYN,
#     data=dd[dd$plannedtrt==1,],
#     family =binomial())
# 
#   # Predict
#   dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
#   dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')
  # 
  # 
  # Spec 4----------------------------------------------------------------------

  # # Numerator control for LTFU
  # nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
  #                     data=dd[dd$plannedtrt==0,], family =binomial())
  # 
  # # Numerator exp for LTFU
  # nmodel_lofu_1<- glm(censoringtd_new ~ time + time2,
  #                     data=dd[dd$plannedtrt==1,], family =binomial())
  # 
  # # Predict
  # dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
  # dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')
  # 
  # # Denominator control for LTFU
  # dmodel_lofu_0<- glm(
  #   censoringtd_new ~ time + SMKHISGR1 + STRATRAN + ecogtdGR1
  #   + AGE + MICNSFL + tltd_wins + progtd + trttd + LIASE + DIAGINITGR3
  #   + time2
  #   + AGE2,
  #   data=dd[dd$plannedtrt==0,],
  #   family =binomial())
  # 
  # # Denominator exp for LTFU
  # dmodel_lofu_1<- glm(
  #   censoringtd_new ~ time + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR1
  #   + tltd_wins + icprogtd + progtd + RACEGR1 + SMKHISGR1 + MICNSFL
  #   + DIAGINITGR3 + PRRADYN + time2 + AGE2,
  #   data=dd[dd$plannedtrt==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
  # dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')

  # 
  # Spec 5----------------------------------------------------------------------
  # 
  # # Numerator control for LTFU
  # nmodel_lofu_0<- glm(censoringtd_new ~ rcs(time,knots0),
  #                     data=dd[dd$plannedtrt==0,], family =binomial())
  # 
  # # Numerator exp for LTFU
  # nmodel_lofu_1<- glm(censoringtd_new ~ rcs(time,knots0),
  #                     data=dd[dd$plannedtrt==1,], family =binomial())
  # 
  # # Predict
  # dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
  # dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')
  # 
  # # Denominator control for LTFU
  # dmodel_lofu_0<- glm(
  #   censoringtd_new ~ rcs(time,knots0)
  #   + STRATRAN
  #   + rcs(AGE,knots1)
  #   + DIAGINITGR3
  #   + rcs(tltd_wins,knots2)
  #   + progtd,
  #   data=dd[dd$plannedtrt==0,],
  #   family =binomial())
  # 
  # # Denominator exp for LTFU
  # dmodel_lofu_1<- glm(
  #   censoringtd_new ~ rcs(time,knots0)
  #   + SEX + ECOGGR1 + ecogtdGR2 + icprogtd + progtd + SMKHISGR1
  #   + DIAGINITGR3
  #   + rcs(AGE,knots1),
  #   data=dd[dd$plannedtrt==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
  # dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')

  # 
  # Spec 6----------------------------------------------------------------------
  # 
  # # Numerator control for LTFU
  # nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
  #                     data=dd[dd$plannedtrt==0,], family =binomial())
  # 
  # # Numerator exp for LTFU
  # nmodel_lofu_1<- glm(censoringtd_new ~ time + time2,
  #                     data=dd[dd$plannedtrt==1,], family =binomial())
  # 
  # # Predict
  # dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
  # dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')
  # 
  # # Denominator control for LTFU
  # dmodel_lofu_0<- glm(
  #   censoringtd_new ~ time  + STRATRAN
  #   + AGE + DIAGINITGR3 + tltd_wins
  #   + time2
  #   + AGE2
  #   + progtd,
  #   data=dd[dd$plannedtrt==0,],
  #   family =binomial())
  # 
  # # Denominator exp for LTFU
  # dmodel_lofu_1<- glm(
  #   censoringtd_new ~ time + AGE + ecogtdGR2 + icprogtd + progtd + SMKHISGR1
  #   + time2
  #   + AGE2,
  #   data=dd[dd$plannedtrt==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
  # dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')
  # 
  # 
  
  # Weight Calculation----------------------------------------------------------
  
  # Order the data by "id" and "time"
  dd<- dd[order(dd$id,dd$time),]
  
  # Calculate num1 and den1 
  dd<- dd%>%dplyr::mutate(
    num1= ifelse(plannedtrt==1,
                 (censoringtd_new*pnumerator1_1 + (1-censoringtd_new)*(1-pnumerator1_1)),
                 (censoringtd_new*pnumerator1_0 + (1-censoringtd_new)* (1-pnumerator1_0))),
    den1=ifelse(plannedtrt==1,
                (censoringtd_new*pdenominator1_1 + (1-censoringtd_new)* (1-pdenominator1_1)),
                (censoringtd_new*pdenominator1_0 + (1-censoringtd_new)* (1-pdenominator1_0))),
    num1= ifelse(time==0,1,num1),
    den1= ifelse(time==0,1,den1)
  ) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(
      n1= cumprod(num1),
      d1= cumprod(den1)
    )%>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      stabwt1= n1/d1, # stabilized weights
      wt1=1/d1        # unstabilized weights 
    )
  
  dd_wts= dd[dd$censoringtd_new==0,]
  
  # Distribution of wts
  mean_unstab_ltfu<- mean(dd_wts$wt1)
  sd_unstab_ltfu<- sd(dd_wts$wt1)
  min_unstab_ltfu<- min(dd_wts$wt1)
  max_unstab_ltfu<- max(dd_wts$wt1)
  
  
  # Distribution of Stabwts
  mean_stab_ltfu<- mean(dd_wts$stabwt1)
  sd_stab_ltfu<- sd(dd_wts$stabwt1)
  min_stab_ltfu<- min(dd_wts$stabwt1)
  max_stab_ltfu<- max(dd_wts$stabwt1)
  
  
  ## Step 3: Remove observations at censoring and fit the outcomes model--------
  
  dd_outcome<- dd[dd$censoringtd_new==0,]

  # Cox proportional hazard model

  ltfu.cox <- coxph(Surv(time,time+1,deathtd) ~ plannedtrt + cluster(id), robust = T,
                   data = dd_outcome, weights= stabwt1, ties = ("breslow"))
  
  ### HR
  HR<- exp(coef(ltfu.cox))[1]
  
  
  # Pooled logistic regression (dHR, cHR, RR)
  ltfu.logit<- glm(deathtd ~ time + time2 + factor(plannedtrt),
    data= dd_outcome, weights= stabwt1, family =quasibinomial())
  
  ### dHR
  dHR<- exp(coef(ltfu.logit))[4]
  ### cHR and RR
  dd_outcome$prob<- 1-predict(ltfu.logit, newdata=dd_outcome, type="response") # prob: survival probability
  dd_1<- dd_outcome%>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      surv=cumprod(prob))
  dd_1<- dd_1[,c('surv','plannedtrt','time')]
  results<- dd_1%>%
    dplyr::group_by(time, plannedtrt)%>%
    dplyr::summarize(mean_survival=mean(surv))
  results<- results%>%
    dplyr::ungroup()%>%
    dplyr:: mutate(
      time=time+1
    )
  results<- dplyr::bind_rows(c(time=0,plannedtrt=0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results )
  results$plannedtrtf<- factor(results$plannedtrt,labels=c("Crizotinib","Brigatinib"))
  wide_results<- reshape2::dcast(results, time ~ plannedtrtf,value.var = 'mean_survival')
  wide_results<- wide_results%>%
    mutate(
      risk0=(1-Crizotinib),
      risk1=(1-Brigatinib),
      RD= (1-Brigatinib)-(1-Crizotinib),
      cHR= log(Brigatinib)/log(Crizotinib),
      RR=(1-Brigatinib)/(1-Crizotinib))
  
  
  # KM Estimator (Note: run K= 48)
  kmfit<- survfit(Surv(time, time+1,deathtd) ~ plannedtrt, weights = stabwt1, data = dd_outcome)
  
  ### cHR
  S0<- summary(kmfit, times=k, extend=T)$surv[1]
  S1<- summary(kmfit, times=k, extend=T)$surv[2]
  cHR_km<- log(S1)/log(S0)
  
  ### RR
  # R0_km<- 1-summary(kmfit, times = k)$surv[1]
  # R1_km<- 1-summary(kmfit, times = k)$surv[2]
  # RD_km<- R1_km-R0_km
  # RR_km<- R1_km/R0_km
  
  
  
  # Return results--------------------------------------------------------------
  
  return(c(HR,
           dHR,
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)],
           cHR_km,
           RR_km,
           mean_unstab_ltfu,
           sd_unstab_ltfu,
           min_unstab_ltfu,
           max_unstab_ltfu,
           mean_stab_ltfu,
           sd_stab_ltfu,
           min_stab_ltfu,
           max_stab_ltfu))
} 

# Set replicate failures to NA
boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)

final.results<- boot(data= df_censoring, statistic= boot.robust, R=1000) 
final.results$t0

# CoxPH
HR<- round(final.results$t0[[1]],2)
HR
conf_interval_HR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 1)
conf_interval_HR


# Pooled logistic regression
dHR<- round(final.results$t0[[2]],2)
dHR
conf_interval_dHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 2)
conf_interval_dHR
#
cHR<- round(final.results$t0[[6]],2)
cHR
conf_interval_cHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 6)
conf_interval_cHR
#
RR<- round(final.results$t0[[7]],2)
RR
conf_interval_RR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 7)
conf_interval_RR


# KM Estimator
cHR_km<-round(final.results$t0[[8]],2)
cHR_km
conf_interval_cHR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 8)
conf_interval_cHR_km
#
RR_km<-round(final.results$t0[[9]],2)
RR_km
conf_interval_RR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 9)
conf_interval_RR_km
#
#
#
# Distribution of LTFU unstab wts
mean_unstab_ltfu<- round(as.numeric(final.results$t0[[10]]),2)
sd_unstab_ltfu<- round(as.numeric(final.results$t0[[11]]),2)
mean_sd_unstab_ltfu<- paste0(mean_unstab_ltfu,"(",sd_unstab_ltfu,")")
min_unstab_ltfu<- round(final.results$t0[[12]],2)
max_unstab_ltfu<- round(final.results$t0[[13]],2)
min_max_unstab_ltfu<- paste0(min_unstab_ltfu,"(",max_unstab_ltfu,")")

# Distribution of LTFU stab wts
mean_stab_ltfu<- round(as.numeric(final.results$t0[[14]]),2)
sd_stab_ltfu<- round(as.numeric(final.results$t0[[15]]),2)
mean_sd_stab_ltfu<- paste0(mean_stab_ltfu,"(",sd_stab_ltfu,")")
min_stab_ltfu<- round(as.numeric(final.results$t0[[16]]),2)
max_stab_ltfu<- round(as.numeric(final.results$t0[[17]]),2)
min_max_stab_ltfu<- paste0(min_stab_ltfu,"(",max_stab_ltfu,")")
#
#
#
# spec1 results (986 samples)---------------------------------------------------
spec1_ltfu_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5383,0.5275,0.5296,0.6131,0.5112,0.5944),
  UL= c(1.2613,1.2620,1.2604,1.1992,1.3116,1.2288)
)
spec1_ltfu_stab[,sapply(spec1_ltfu_stab, is.numeric)]<- round(spec1_ltfu_stab[,sapply(spec1_ltfu_stab, is.numeric)],2)
write.csv(spec1_ltfu_stab,file="spec1_ltfu_stab.csv",row.names = T)
#
#
#
stabwts_spec1_ltfu<- cbind(mean_sd_stab_ltfu,min_max_stab_ltfu)
colnames(stabwts_spec1_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec1_ltfu,file="stabwts_spec1_ltfu.csv",row.names = T)
#
#
#
spec1_ltfu_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5307,0.5137,0.5156,0.5886,0.5112,0.5944),
  UL= c(1.2665,1.2808,1.2792,1.2152,1.3116,1.2288)
)
spec1_ltfu_unstab[,sapply(spec1_ltfu_unstab, is.numeric)]<- round(spec1_ltfu_unstab[,sapply(spec1_ltfu_unstab, is.numeric)],2)
write.csv(spec1_ltfu_unstab,file="spec1_ltfu_unstab.csv",row.names = T)
#
#
#
unstabwts_spec1_ltfu<- cbind(mean_sd_unstab_ltfu,min_max_unstab_ltfu)
colnames(unstabwts_spec1_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec1_ltfu,file="unstabwts_spec1_ltfu.csv",row.names = T)





# spec2 results (986 samples)---------------------------------------------------
spec2_ltfu_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5173,0.5154,0.5172,0.5996,0.4970,0.5777),
  UL= c(1.2355,1.2288,1.2275,1.1729,1.2221,1.1751)
)
spec2_ltfu_stab[,sapply(spec2_ltfu_stab, is.numeric)]<- round(spec2_ltfu_stab[,sapply(spec2_ltfu_stab, is.numeric)],2)
write.csv(spec2_ltfu_stab,file="spec2_ltfu_stab.csv",row.names = T)
#
#
#
stabwts_spec2_ltfu<- cbind(mean_sd_stab_ltfu,min_max_stab_ltfu)
colnames(stabwts_spec2_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec2_ltfu,file="stabwts_spec2_ltfu.csv",row.names = T)
#
#
#
spec2_ltfu_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5122,0.5050,0.5070,0.5846,0.4970,0.5777),
  UL= c(1.2224,1.2252,1.2237,1.1726,1.2221,1.1751)
)
spec2_ltfu_unstab[,sapply(spec2_ltfu_unstab, is.numeric)]<- round(spec2_ltfu_unstab[,sapply(spec2_ltfu_unstab, is.numeric)],2)
write.csv(spec2_ltfu_unstab,file="spec2_ltfu_unstab.csv",row.names = T)
#
#
#
unstabwts_spec2_ltfu<- cbind(mean_sd_unstab_ltfu,min_max_unstab_ltfu)
colnames(unstabwts_spec2_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec2_ltfu,file="unstabwts_spec2_ltfu.csv",row.names = T)



# spec3 results (986 samples)---------------------------------------------------
spec3_ltfu_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5353,0.5212,0.5233,0.6096,0.4987,0.5924),
  UL= c(1.2421,1.2369,1.2354,1.1784,1.2810,1.2084)
)
spec3_ltfu_stab[,sapply(spec3_ltfu_stab, is.numeric)]<- round(spec3_ltfu_stab[,sapply(spec3_ltfu_stab, is.numeric)],2)
write.csv(spec3_ltfu_stab,file="spec3_ltfu_stab.csv",row.names = T)
#
#
#
stabwts_spec3_ltfu<- cbind(mean_sd_stab_ltfu,min_max_stab_ltfu)
colnames(stabwts_spec3_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec3_ltfu,file="stabwts_spec3_ltfu.csv",row.names = T)
#
#
#
spec3_ltfu_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5277,0.5070,0.5087,0.5909,0.4987,0.5924),
  UL= c(1.2670,1.2913,1.2893,1.2091,1.2810,1.2084)
)
spec3_ltfu_unstab[,sapply(spec3_ltfu_unstab, is.numeric)]<- round(spec3_ltfu_unstab[,sapply(spec3_ltfu_unstab, is.numeric)],2)
write.csv(spec3_ltfu_unstab,file="spec3_ltfu_unstab.csv",row.names = T)
#
#
#
unstabwts_spec3_ltfu<- cbind(mean_sd_unstab_ltfu,min_max_unstab_ltfu)
colnames(unstabwts_spec3_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec3_ltfu,file="unstabwts_spec3_ltfu.csv",row.names = T)




# spec4 results (986 samples)---------------------------------------------------
spec4_ltfu_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5299,0.5191,0.5210,0.6066,0.5058,0.5861),
  UL= c(1.2460,1.2536,1.2521,1.1861,1.2871,1.2157)
)
spec4_ltfu_stab[,sapply(spec4_ltfu_stab, is.numeric)]<- round(spec4_ltfu_stab[,sapply(spec4_ltfu_stab, is.numeric)],2)
write.csv(spec4_ltfu_stab,file="spec4_ltfu_stab.csv",row.names = T)
#
#
#
stabwts_spec4_ltfu<- cbind(mean_sd_stab_ltfu,min_max_stab_ltfu)
colnames(stabwts_spec4_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec4_ltfu,file="stabwts_spec4_ltfu.csv",row.names = T)
#
#
#
spec4_ltfu_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5146,0.4984,0.5003,0.5815,0.5058,0.5861),
  UL= c(1.2555,1.2651,1.2633,1.1982,1.2871,1.2157 )
)
spec4_ltfu_unstab[,sapply(spec4_ltfu_unstab, is.numeric)]<- round(spec4_ltfu_unstab[,sapply(spec4_ltfu_unstab, is.numeric)],2)
write.csv(spec4_ltfu_unstab,file="spec4_ltfu_unstab.csv",row.names = T)
#
#
#
unstabwts_spec4_ltfu<- cbind(mean_sd_unstab_ltfu,min_max_unstab_ltfu)
colnames(unstabwts_spec4_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec4_ltfu,file="unstabwts_spec4_ltfu.csv",row.names = T)





# spec5 results (986 samples)---------------------------------------------------
spec5_ltfu_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5124,0.5008,0.5028,0.5921,0.4743,0.5616),
  UL= c(1.2095,1.2077,1.2066,1.1522,1.1938,1.1471)
)
spec5_ltfu_stab[,sapply(spec5_ltfu_stab, is.numeric)]<- round(spec5_ltfu_stab[,sapply(spec5_ltfu_stab, is.numeric)],2)
write.csv(spec5_ltfu_stab,file="spec5_ltfu_stab.csv",row.names = T)
#
#
#
stabwts_spec5_ltfu<- cbind(mean_sd_stab_ltfu,min_max_stab_ltfu)
colnames(stabwts_spec5_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec5_ltfu,file="stabwts_spec5_ltfu.csv",row.names = T)
#
#
#
spec5_ltfu_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4998,0.4849,0.4869,0.5671,0.4743,0.5616),
  UL= c(1.2019,1.1948,1.1935,1.1486,1.1938,1.1471)
)
spec5_ltfu_unstab[,sapply(spec5_ltfu_unstab, is.numeric)]<- round(spec5_ltfu_unstab[,sapply(spec5_ltfu_unstab, is.numeric)],2)
write.csv(spec5_ltfu_unstab,file="spec5_ltfu_unstab.csv",row.names = T)
#
#
#
unstabwts_spec5_ltfu<- cbind(mean_sd_unstab_ltfu,min_max_unstab_ltfu)
colnames(unstabwts_spec5_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec5_ltfu,file="unstabwts_spec5_ltfu.csv",row.names = T)





# spec6 results (986 samples)---------------------------------------------------
spec6_ltfu_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5391,0.5305,0.5325,0.6175,0.5207,0.6009),
  UL= c(1.2790,1.2710,1.2692,1.1979,1.3125,1.2286)
)
spec6_ltfu_stab[,sapply(spec6_ltfu_stab, is.numeric)]<- round(spec6_ltfu_stab[,sapply(spec6_ltfu_stab, is.numeric)],2)
write.csv(spec6_ltfu_stab,file="spec6_ltfu_stab.csv",row.names = T)
#
#
#
stabwts_spec6_ltfu<- cbind(mean_sd_stab_ltfu,min_max_stab_ltfu)
colnames(stabwts_spec6_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec6_ltfu,file="stabwts_spec6_ltfu.csv",row.names = T)
#
#
#
spec6_ltfu_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5344,0.5117,0.5136,0.5945,0.5207,0.6009),
  UL= c(1.2789,1.2839,1.2822,1.2129,1.3125,1.2286)
)
spec6_ltfu_unstab[,sapply(spec6_ltfu_unstab, is.numeric)]<- round(spec6_ltfu_unstab[,sapply(spec6_ltfu_unstab, is.numeric)],2)
write.csv(spec6_ltfu_unstab,file="spec6_ltfu_unstab.csv",row.names = T)
#
#
#
unstabwts_spec6_ltfu<- cbind(mean_sd_unstab_ltfu,min_max_unstab_ltfu)
colnames(unstabwts_spec6_ltfu)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec6_ltfu,file="unstabwts_spec6_ltfu.csv",row.names = T)
#
#
#
### All specifications ltfu stab---------------------------
all_specs_ltfu_stab<- rbind(spec1_ltfu_stab,spec2_ltfu_stab,spec3_ltfu_stab,
                       spec4_ltfu_stab,spec5_ltfu_stab,spec6_ltfu_stab)
all_specs_ltfu_stab_df<- as.data.frame(all_specs_ltfu_stab)
rownames(all_specs_ltfu_stab_df)<- NULL
write.csv(all_specs_ltfu_stab_df,"all_specs_ltfu_stab_df.csv",row.names = T) # change later to table nb
#
#
#
### All specifications ltfu unstab---------------------------
all_specs_ltfu_unstab<- rbind(spec1_ltfu_unstab,spec2_ltfu_unstab,spec3_ltfu_unstab,
                       spec4_ltfu_unstab,spec5_ltfu_unstab,spec6_ltfu_unstab)
all_specs_ltfu_unstab_df<- as.data.frame(all_specs_ltfu_unstab)
rownames(all_specs_ltfu_unstab_df)<- NULL
write.csv(all_specs_ltfu_unstab_df,"all_specs_ltfu_unstab_df.csv",row.names = T) # change later to table nb
#
#
#
# Forest Plots ltfu cHR---------------------------

data_forest<- data.frame(
  Specification= c("1","2","3","4","5","6"),
  mean= c(0.84, 0.82, 0.83, 0.83,0.81, 0.84),
  lower=c(0.53, 0.52, 0.52, 0.52,0.50, 0.53),
  upper=c(1.26, 1.23, 1.24, 1.25,1.21, 1.27),
  cHR= c("0.84", "0.82", "0.83", "0.83","0.81", "0.84"),
  CI= c("0.53,1.26","0.52,1.23","0.52,1.24","0.52,1.25","0.50,1.21","0.53,1.27")
)

forest_ltfu_cHR<- data_forest |>
  forestplot(labeltext= c(Specification,cHR,CI),
             #title= "Forest plot: Cumulative Hazard ratio with 95% Confidence interval of Overall Survival adjusted for Lost to follow-up estimated using IPCW"
             clip= c(0.2,2),
             vertices=TRUE,
             xlog=T,
             boxsize=0.1,
             xlab= "cHR (95%CI)",
             graph.pos=4,
             text_size=2,
             spacing=0,
             txt_gp=fpTxtGp(cex=0.95), # size
             axes=gpar(cex=0.7))|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Specification= c("","Specification"),
                cHR= c("","cHR"),
                CI= c("","95% CI"))|>
  fp_set_zebra_style("#EFEFEF")
forest_ltfu_cHR


# Forest Plots ltfu RR---------------------------

data_forest<- data.frame(
  Specification= c("1","2","3","4","5","6"),
  mean= c(0.87,0.86,0.87,0.87,0.85,0.88),
  lower=c(0.61, 0.60, 0.61, 0.61,0.59, 0.62),
  upper=c(1.20, 1.17, 1.18, 1.19,1.15, 1.20),
  RR= c("0.87", "0.86", "0.87", "0.87","0.85", "0.88"),
  CI= c("0.61,1.20","0.60,1.17","0.61,1.18","0.61,1.19","0.59,1.15","0.62,1.20")
)

forest_ltfu_RR<- data_forest |>
  forestplot(labeltext= c(Specification,RR,CI),
             #title= "Forest plot: Risk ratio with 95% Confidence interval of Overall Survival adjusted for Lost to follow-up estimated using IPCW"
             clip= c(0.2,2),
             vertices=TRUE,
             xlog=T,
             boxsize=0.1,
             xlab= "RR (95%CI)",
             graph.pos=4,
             text_size=2,
             spacing=0,
             txt_gp=fpTxtGp(cex=0.95), # size
             axes=gpar(cex=0.7))|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Specification= c("","Specification"),
                RR= c("","RR"),
                CI= c("","95% CI"))|>
  fp_set_zebra_style("#EFEFEF")
forest_ltfu_RR



#-------------------------------------------------------------------------------
# Analysis 2: Switching --------------------------------------

load("df_ipcw_pp.Rda")


# Selection of covariates that predict death in control progressors-----------
#
# adjusted for progtime, trttd, baseline (except HI) and TVC (except progtd)
dat= subset(df_ipcw_pp,df_ipcw_pp$progtd==1 & df_ipcw_pp$plannedtrt==0)
table(dat$deathtd,useNA = "always") # 51 deaths # 65 censored
table(dat$DIAGSTE,useNA = "always") # exclude
table(dat$HISCLSE,useNA = "always") # exclude
table(dat$DIAGRFSTGR1,dat$deathtd,useNA = "always") # exclude seems to be not imp (equal deaths in both)
table(dat$AGEGR1N,dat$deathtd,useNA = "always")
table(dat$LIASE,dat$deathtd,useNA = "always")# does not seem to predict
#
#
#
#
# DIAGSTE (not imp), HISCLSE (1 large category), PRACTDS (captured in strata) 
# Model selection for control arm using glm
xom_0 <- glm(
  deathtd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3  
  + PRRADYN + STRATRAN + ECOGGR1 + tl_b_wins 
  + ecogtdGR2 + tltd_wins + icprogtd + progtime + trttd
  + AGE2
  + tl_b_wins2,
  #+ time2,
  #+ tltd_wins2, 
  #+ progtime2,
  #+ I(time^3) +  I(AGE^3) +  I(tl_b_wins^3) + I(tltd_wins^3) + I(progtime^3),
  data=dat,
  family = binomial())
summary(xom_0)
#library(MASS)
AIC(xom_0)
stepAIC(xom_0, direction = "both") 
### time + AGE + SMKHISGR1 + STRATRAN + ecogtdGR2 + progtime + trttd + AGE2 + tl_b_wins2

# Cluster GLM
xom_0 <- miceadds::glm.cluster(
  deathtd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3  
  + PRRADYN + STRATRAN + ECOGGR1 + tl_b_wins 
  + ecogtdGR2 + tltd_wins + icprogtd + progtime + trttd
  + AGE2
  + tl_b_wins2,
  #+ time2,
  #+ tltd_wins2, 
  #+ progtime2,
  #+ I(time^3) +  I(AGE^3) +  I(tl_b_wins^3) + I(tltd_wins^3) + I(progtime^3),
  data=dat,
  family=binomial(link= "logit"),
  cluster="id")
summary(xom_0)
## P value<=0.2
### time + AGE + SMKHISGR1 + LIASE + DIAGINITGR3 + STRATRAN + tl_b_wins + ecogtdGR2 + progtime + trttd + AGE2 + tl_b_wins2

# OR>1.33 or OR<0.75
est<- coef(xom_0)
exp(est)
### AGE + SMKHISGR1 +  LIASE + DIAGINITGR3 + STRATRAN + ecogtdGR2 + trttd


# Result:
### AGE + SMKHISGR1 + STRATRAN + ecogtdGR2 + trttd (with 3 approaches)
### progtime + AGE2 + tl_b_wins2  + LIASE + DIAGINITGR3  (with 2 approaches)


# CoxPH
library(MASS)
class(dat$deathtd)
xom_0<- coxph(
  Surv(time, time+1, deathtd) ~ 
    AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL +  DIAGINITGR3 + # HISCLSE irrelevant # DIAGSTE
    PRRADYN + STRATRAN + ECOGGR1 + tl_b_wins + # PRACTDS removed
    ecogtdGR2 + tltd_wins + icprogtd + progtime + trttd + cluster(id), data=dat, ties = "breslow")
stepAIC(xom_0, direction = "both")
# StepAIC: AGE + SMKHISGR1 + MICNSFL + STRATRAN + ecogtdGR2 + tltd_wins + progtime


# P value<=0.2
summary(xom_0)
### AGE + SMKHISGR1 + LIASE + DIAGINITGR3 + STRATRAN + ecogtdGR2 + tltd_wins + progtime

# OR<0.75, OR>1.33
### SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN + ecogtdGR2 + trttd


# Result:
#### SMKHISGR1 + STRATRAN + ecogtdGR2  (with 3 approaches)
### AGE + MICNSFL + tltd_wins + progtime (with 2 approaches)
### LIASE + DIAGINITGR3 (with 2 approaches).. not step function explore without
### trttd (with 1 approach) # keep



# Conclusion (predictors of death)
### SMKHISGR1 + STRATRAN + ecogtdGR2 (with 3 approaches)
### AGE + MICNSFL + tltd_wins + progtime (with 2 approaches)
### trttd (with 1 approach and 2 from glm) + tl_b_wins(2 from glm)
### LIASE + DIAGINITGR3 (with 2 approaches).. not stepAIC function explore without



# Selection of covariates from those predicting survival that also predict xo in control progressors (complete cases xotd)-----------
df_xotd<- df_ipcw_pp[complete.cases(df_ipcw_pp$xotd),]
table(df_xotd$xotd,useNA = "always")
table(df_xotd$progtd,df_xotd$xotd)# only progtd=1 predict switching
data.xo= subset(df_xotd, df_xotd$progtd==1 & df_xotd$plannedtrt==0)
table(data.xo$progtd)
table(data.xo$xotd)
table(data.xo$trttd)
#
#
### pooled logistic regression

model.xo0<- glm(
  xotd ~ time 
  + SMKHISGR1 + STRATRAN + ecogtdGR2 + AGE + MICNSFL+ tltd_wins + progtime
  + LIASE + DIAGINITGR3# less prognostic of death
  #+ time2
  #+ AGE2
  + progtime2,
  #+tltd_wins2,
  #+ I(time^3) +  I(AGE^3) +  I(tl_b_wins^3) + I(tltd_wins^3) + I(progtime^3),
  data = data.xo,
  family=binomial(link= "logit"))
#library(MASS)
AIC(model.xo0)
BIC(model.xo0)
summary(model.xo0)

# Step AIC
stepAIC(model.xo0, direction = "both") 
# time + AGE + tltd_wins + progtime + progtime2

# Cluster GLM
model.xo0.cluster<- miceadds::glm.cluster(
  xotd ~ time 
  + SMKHISGR1 + STRATRAN + ecogtdGR2 + AGE + MICNSFL+ tltd_wins + progtime
  + LIASE + DIAGINITGR3# less prognostic of death
  #+ time2
  #+ AGE2
  + progtime2,
  #+tltd_wins2,
  #+ I(time^3) +  I(AGE^3) +  I(tl_b_wins^3) + I(tltd_wins^3) + I(progtime^3),
  data = data.xo,
  family=binomial(link= "logit"),
  cluster="id")

# P value<=0.2
summary(model.xo0.cluster)
### time + STRATRAN + AGE  + tltd_wins + progtime + DIAGINITGR3 + progtime2

# OR<1.33 or OR>0.75
est<- coef(model.xo0.cluster)
exp(est)
###time + STRATRAN + ecogtdGR2 + MICNSFL + progtime + LIASE + DIAGINITGR3
#

# Result & conclusion:
# time + AGE + tltd_wins + progtime + progtime2 + + STRATRAN  + DIAGINITGR3 + 
# LIASE + MICNSFL + ecogtdGR2 (not really) ?? 
#
# 
# Table 3: Adjusted OR of XO in control arm after disease progression (full model-pooled logistic regression) with bootstrap CI---------------
df_xotd<- df_ipcw_pp[complete.cases(df_ipcw_pp$xotd),]
table(df_xotd$xotd)
table(df_xotd$progtd,df_xotd$xotd)# only progtd=1 predict switching
data.xo= subset(df_xotd, df_xotd$progtd==1 & df_xotd$plannedtrt==0)
#
#
#
# FULL Model for Denominator (predicting death):
# not sure if keep (LISE, DIAGINIT)..explore without
xo.logit<- glm(
  xotd ~ 
    AGE + DIAGINITGR3 +
    + MICNSFL + LIASE + STRATRAN
  + SMKHISGR1 + 
    + time
  + ecogtdGR2 + tltd_wins + progtime
  + progtime2, # keep it
  #+ time2,(BIC,AIC)
  #+ AGE2, (BIC,AIC)
  #+ tltd_wins2,(BIC,AIC)
  #+ progtime2, # progtime: time to progression
  data = data.xo, family=binomial(link = 'logit'))
AIC(xo.logit)
BIC(xo.logit)
summary(xo.logit)
stepAIC(xo.logit, direction = "both")
# AGE + time + tltd_wins + progtime + progtime2
# Estimate
estimate<- coef(xo.logit)
round(estimate,3)
# SE Estimate
se_estimate<- summary(xo.logit)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(xo.logit, vcov=vcovHC(xo.logit, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(xo.logit))
round(OR,3)
# CI using SE
lower<- exp(estimate - 1.96*se_estimate)
round(lower,2)
upper<- exp(estimate + 1.96*se_estimate)
round(upper,2)
# CI using robust SE
lower_robust<- exp(estimate - 1.96*robust_se_estimate)
round(lower_robust,3)
upper_robust<- exp(estimate + 1.96*robust_se_estimate)
round(upper_robust,3)
# Wald test
wald_robust<- estimate/robust_se_estimate
round(wald_robust,3)
# P-value
p_robust<- 2*(1-pnorm(abs(wald_robust))) 
p_robust
#
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust,p_robust)
round(table,3)
write.csv(table,file="xo_full.csv")
#
#
#
# Table 4: Adjusted OR of XO in control arm after disease progression (restricted model-pooled logistic regression) with bootstrap CI---------------
# Restricted Model for Denominator (predicting xo and Death):
# Also try without MICNSFL + LIASE + ecogtdGR2
# no need for tltd2 or age 2 only progtime2
xo.logit<- glm (
  xotd ~ 
    AGE + DIAGINITGR3 + STRATRAN
  + time + tltd_wins + progtime +  
    + progtime2,
  #+ MICNSFL + LIASE + ecogtdGR2, 
  data = data.xo, family=binomial(link = 'logit'))
AIC(xo.logit)
BIC(xo.logit)
summary(xo.logit)
stepAIC(xo.logit, direction = "both")# AGE + time +tltd_wins+ progtime + progtime2 + 
# Estimate
estimate<- coef(xo.logit)
round(estimate,3)
# SE Estimate
se_estimate<- summary(xo.logit)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(xo.logit, vcov=vcovHC(xo.logit, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(xo.logit))
round(OR,3)
# CI using SE
lower<- exp(estimate - 1.96*se_estimate)
round(lower,3)
upper<- exp(estimate + 1.96*se_estimate)
round(upper,3)
# CI using robust SE
lower_robust<- exp(estimate - 1.96*robust_se_estimate)
round(lower_robust,3)
upper_robust<- exp(estimate + 1.96*robust_se_estimate)
round(upper_robust,3)
# Wald test
wald_robust<- estimate/robust_se_estimate
round(wald_robust,3)
# P-value
p_robust<- 2*(1-pnorm(abs(wald_robust))) 
p_robust
#
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust,p_robust)
round(table,3)

write.csv(table,file="xo_restricted.csv")
#
#
#
#
### XO adjusted analysis--------------------------------------------------------

df_xotd<- df_ipcw_pp[complete.cases(df_ipcw_pp$xotd),]

analyses.boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  dd$wt2 <- NULL
  dd$stabwt2<- NULL
  
  knots0 = Hmisc::rcspline.eval(dd$time, knots.only = T, pc=T)
  knots1 = Hmisc::rcspline.eval(dd$AGE, knots.only = T, pc=T)
  knots2 = Hmisc::rcspline.eval(dd$tltd_wins, knots.only = T, pc=T)
  knots3 = Hmisc::rcspline.eval(dd$progtime, knots.only = T, pc=T)
  
  ## Step 2: Fit the weight models based on dd
  ## Important: uncomment and execute only one specification at a time
  
  # Spec 1----------------------------------------------------------------------
  # 
  ### Numerator control for XO
  nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
                       family =binomial()) # Predict P for control arm

  # Predict
  dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  dd$pnumerator2_1<- 0


  ### Denominator control for XO
  dmodel_xotd_0<- glm(
    xotd ~ time
    + SMKHISGR1 + ecogtdGR2 + AGE + tltd_wins + progtime
    + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL
    + progtime2,
    data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
    family =binomial())

  # Predict
  dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  dd$pdenominator2_1<- 0

  # Spec 2----------------------------------------------------------------------
 #  
 #  ### Numerator control for XO
 #  nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
 #                      family =binomial()) # Predict P for control arm
 # 
 # # Predict
 # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
 # dd$pnumerator2_1<- 0
 # 
 # 
 #  ### Denominator control for XO
 #   dmodel_xotd_0<- glm(
 #     xotd ~ time
 #     + AGE + tltd_wins + progtime + progtime2
 #     + STRATRAN +  DIAGINITGR3,
 #     data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
 #     family =binomial())
 #   
 #  # Predict
 #  dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
 #  dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
 #  dd$pdenominator2_1<- 0
  
  # Spec 3----------------------------------------------------------------------

  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ rcs(time,knots0), data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ rcs(time,knots0)
  #   + SMKHISGR1 + ecogtdGR2
  #   + rcs(AGE,knots1)
  #   + rcs(tltd_wins,knots2)
  #   + rcs(progtime,knots3)
  #   + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  # 
  # Spec 4----------------------------------------------------------------------
  # # 
  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ time
  #   + SMKHISGR1 + ecogtdGR1 + AGE + tltd_wins + progtime
  #   + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL
  #   + progtime2,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  
  # Spec 5----------------------------------------------------------------------
  
  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ rcs(time,knots0), data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ rcs(time,knots0)
  #   + rcs(AGE,knots1)
  #   + rcs(tltd_wins,knots2)
  #   + rcs(progtime,knots3)
  #   + STRATRAN +  DIAGINITGR3,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  
  # Spec 6----------------------------------------------------------------------

  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ time
  #   + AGE + tltd_wins + progtime + progtime2
  #   + STRATRAN,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  
  # Spec 7----------------------------------------------------------------------
  
  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ time
  #   + SMKHISGR1 + ecogtdGR2 + AGE + tltd_wins
  #   + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  
  # Spec 8----------------------------------------------------------------------
  
  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ time
  #   + AGE + tltd_wins
  #   + STRATRAN +  DIAGINITGR3,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  
  # Weight Calculation----------------------------------------------------------
  
  dd<- dd[order(dd$id,dd$time),] # Contribution from xotd(t)=0 is 1-P # Contribution from xotd(t)=1 is P
    
  dd<- dd%>%
    dplyr::mutate(num2= ifelse(plannedtrt==1,
                               (xotd*pnumerator2_1 + (1-xotd)*(1-pnumerator2_1)),
                               (xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0))),        
                  den2=ifelse(plannedtrt==1,
                              (xotd*pdenominator2_1 + (1-xotd)* (1-pdenominator2_1)),
                              (xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0))),
                  num2= ifelse(time==0,1,num2),
                  den2= ifelse(time==0,1,den2)
    ) %>%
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
  
  dd_wts_xo= dd[complete.cases(dd$xotd) & dd$xotd==0,]
  
  # Distribution of unstab wts
  mean_unstab_xo<- mean(dd_wts_xo$wt2)
  sd_unstab_xo<- sd(dd_wts_xo$wt2)
  min_unstab_xo<- min(dd_wts_xo$wt2)
  max_unstab_xo<- max(dd_wts_xo$wt2)
  
  
  # Distribution of stab wts
  mean_stab_xo<- mean(dd_wts_xo$stabwt2)
  sd_stab_xo<- sd(dd_wts_xo$stabwt2)
  min_stab_xo<- min(dd_wts_xo$stabwt2)
  max_stab_xo<- max(dd_wts_xo$stabwt2)
  
  ## Step 3: Remove observations at censoring and fit the outcomes model--------
  
  dd_outcome<- dd[dd$xotd==0,]
  
  # Cox proportional hazard model
  
  xo.cox <- coxph(Surv(time,time+1,deathtd) ~ plannedtrt + cluster(id), robust = T,
                    data = dd_outcome, weights=stabwt2, ties = ("breslow"))
  
  ### HR
  HR<- exp(coef(xo.cox))[1]
  
  
  # Pooled logistic regression (dHR, cHR, RR)
  xo.logit<- glm(deathtd ~ time + time2 + factor(plannedtrt),
                   data= dd_outcome, weights= stabwt2, family =quasibinomial())
  
  ### dHR
  dHR<- exp(coef(xo.logit))[4]
  ### cHR and RR
  dd_outcome$prob<- 1-predict(xo.logit, newdata=dd_outcome, type="response") # prob: survival probability
  dd_1<- dd_outcome%>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      surv=cumprod(prob))
  dd_1<- dd_1[,c('surv','plannedtrt','time')]
  results<- dd_1%>%
    dplyr::group_by(time, plannedtrt)%>%
    dplyr::summarize(mean_survival=mean(surv))
  results<- results%>%
    dplyr::ungroup()%>%
    dplyr:: mutate(
      time=time+1
    )
  results<- dplyr::bind_rows(c(time=0,plannedtrt=0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results )
  results$plannedtrtf<- factor(results$plannedtrt,labels=c("Crizotinib","Brigatinib"))
  wide_results<- reshape2::dcast(results, time ~ plannedtrtf,value.var = 'mean_survival')
  wide_results<- wide_results%>%
    mutate(
      risk0=(1-Crizotinib),
      risk1=(1-Brigatinib),
      RD= (1-Brigatinib)-(1-Crizotinib),
      cHR= log(Brigatinib)/log(Crizotinib),
      RR=(1-Brigatinib)/(1-Crizotinib))
  
  
  # KM Estimator (Note: run K= 48)
  kmfit<- survfit(Surv(time, time+1,deathtd) ~ plannedtrt, weights = stabwt2, data = dd_outcome)
  
  ### cHR
  S0<- summary(kmfit, times=k, extend=T)$surv[1]
  S1<- summary(kmfit, times=k, extend=T)$surv[2]
  cHR_km<- log(S1)/log(S0)
  
  ### RR
  R0_km<- 1-summary(kmfit, times = k)$surv[1]
  R1_km<- 1-summary(kmfit, times = k)$surv[2]
  RD_km<- R1_km-R0_km
  RR_km<- R1_km/R0_km
  
  
  # Return results--------------------------------------------------------------
  
  #assign("data_xo_final",dd_outcome,envir = .GlobalEnv)
  #assign("results_xo_final",results,envir = .GlobalEnv)
  
  return(c(HR,
           dHR,
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)],
           cHR_km,
           RR_km,
           mean_unstab_xo,
           sd_unstab_xo,
           min_unstab_xo,
           max_unstab_xo,
           mean_stab_xo,
           sd_stab_xo,
           min_stab_xo,
           max_stab_xo))
} 

# Set replicate failures to NA
boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)

final.results<- boot(data= df_xotd, statistic= boot.robust, R=1000) 
final.results$t0

# CoxPH
HR<- round(final.results$t0[[1]],2)
HR
conf_interval_HR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 1)
conf_interval_HR


# Pooled logistic regression
dHR<- round(final.results$t0[[2]],2)
dHR
conf_interval_dHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 2)
conf_interval_dHR
#
cHR<- round(final.results$t0[[6]],2)
cHR
conf_interval_cHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 6)
conf_interval_cHR
#
RR<- round(final.results$t0[[7]],2)
RR
conf_interval_RR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 7)
conf_interval_RR


# KM Estimator
cHR_km<-round(final.results$t0[[8]],2)
cHR_km
conf_interval_cHR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 8)
conf_interval_cHR_km
#
RR_km<-round(final.results$t0[[9]],2)
RR_km
conf_interval_RR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 9)
conf_interval_RR_km
#
#
#
# Distribution of XO unstab wts
mean_unstab_xo<- round(as.numeric(final.results$t0[[10]]),2)
sd_unstab_xo<- round(as.numeric(final.results$t0[[11]]),2)
mean_sd_unstab_xo<- paste0(mean_unstab_xo,"(",sd_unstab_xo,")")
min_unstab_xo<- round(final.results$t0[[12]],2)
max_unstab_xo<- round(final.results$t0[[13]],2)
min_max_unstab_xo<- paste0(min_unstab_xo,"(",max_unstab_xo,")")

# Distribution of xo stab wts
mean_stab_xo<- round(as.numeric(final.results$t0[[14]]),2)
sd_stab_xo<- round(as.numeric(final.results$t0[[15]]),2)
mean_sd_stab_xo<- paste0(mean_stab_xo,"(",sd_stab_xo,")")
min_stab_xo<- round(as.numeric(final.results$t0[[16]]),2)
max_stab_xo<- round(as.numeric(final.results$t0[[17]]),2)
min_max_stab_xo<- paste0(min_stab_xo,"(",max_stab_xo,")")
#
#
#
# spec1 results (858 samples)--------------------------
spec1_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4161,0.3880,0.3902,0.4887,0.3926,0.4894),
  UL= c(1.2099,1.2153,1.2139,1.1623,1.2830,1.2154)
)
spec1_xo_stab[,sapply(spec1_xo_stab, is.numeric)]<- round(spec1_xo_stab[,sapply(spec1_xo_stab, is.numeric)],2)
write.csv(spec1_xo_stab,file="spec1_xo_stab.csv",row.names = T)
#
#
#
stabwts_spec1_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec1_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec1_xo,file="stabwts_spec1_xo.csv",row.names = T)
#
#
#
spec1_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4128,0.3804,0.3824,0.4812,0.3926,0.4894),
  UL= c(1.1948,1.1821,1.1811,1.1446,1.2830,1.2154)
)
spec1_xo_unstab[,sapply(spec1_xo_unstab, is.numeric)]<- round(spec1_xo_unstab[,sapply(spec1_xo_unstab, is.numeric)],2)
write.csv(spec1_xo_unstab,file="spec1_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec1_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec1_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec1_xo,file="unstabwts_spec1_xo.csv",row.names = T)



# spec2 results (858 samples) -----------------------------
spec2_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4307,0.4114,0.4136,0.5148,0.3921,0.4909),
  UL= c(1.2206,1.2125,1.2112,1.1619,1.2908,1.2268)
)
spec2_xo_stab[,sapply(spec2_xo_stab, is.numeric)]<- round(spec2_xo_stab[,sapply(spec2_xo_stab, is.numeric)],2)
write.csv(spec2_xo_stab,file="spec2_xo_stab.csv",row.names = T)
#
#
#
stabwts_spec2_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec2_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec2_xo,file="stabwts_spec2_xo.csv",row.names = T)
#
#
#
spec2_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4260,0.4061,0.4087,0.5061,0.3921,0.4909),
  UL= c(1.2112,1.2094,1.2080,1.1556,1.2908,1.2268)
)
spec2_xo_unstab[,sapply(spec2_xo_unstab, is.numeric)]<- round(spec2_xo_unstab[,sapply(spec2_xo_unstab, is.numeric)],2)
write.csv(spec2_xo_unstab,file="spec2_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec2_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec2_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec2_xo,file="unstabwts_spec2_xo.csv",row.names = T)




# spec3 results (858 samples) -----------------------------
spec3_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4029,0.3732,0.3760,0.4856,0.3600,0.4712),
  UL= c(1.2616,1.2592,1.2577,1.2018,1.3483,1.2725)
)
spec3_xo_stab[,sapply(spec3_xo_stab, is.numeric)]<- round(spec3_xo_stab[,sapply(spec3_xo_stab, is.numeric)],2)
write.csv(spec3_xo_stab,file="spec3_xo_stab.csv",row.names = T)
#
#
#
stabwts_spec3_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec3_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec3_xo,file="stabwts_spec3_xo.csv",row.names = T)
#
#
#
spec3_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.3886,0.3572,0.3603,0.4699,0.3600,0.4712),
  UL= c(1.2295,1.2249,1.2235,1.1730,1.3483,1.2725 )
)
spec3_xo_unstab[,sapply(spec3_xo_unstab, is.numeric)]<- round(spec3_xo_unstab[,sapply(spec3_xo_unstab, is.numeric)],2)
write.csv(spec3_xo_unstab,file="spec3_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec3_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec3_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec3_xo,file="unstabwts_spec3_xo.csv",row.names = T)




# spec4 results (858 samples) -----------------------------
spec4_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4134,0.3888,0.3911,0.4915,0.3930,0.4931),
  UL= c(1.2092,1.2063,1.2050,1.1558,1.2633,1.2053 )
)
spec4_xo_stab[,sapply(spec4_xo_stab, is.numeric)]<- round(spec4_xo_stab[,sapply(spec4_xo_stab, is.numeric)],2)
write.csv(spec4_xo_stab,file="spec4_xo_stab.csv",row.names = T)
#
#
#
stabwts_spec4_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec4_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec4_xo,file="stabwts_spec4_xo.csv",row.names = T)
#
#
#
spec4_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4116,0.3807,0.3828,0.4834,0.3930,0.4931),
  UL= c(1.2095,1.1933,1.1920,1.1446,1.2633,1.2053)
)
spec4_xo_unstab[,sapply(spec4_xo_unstab, is.numeric)]<- round(spec4_xo_unstab[,sapply(spec4_xo_unstab, is.numeric)],2)
write.csv(spec4_xo_unstab,file="spec4_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec4_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec4_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec4_xo,file="unstabwts_spec4_xo.csv",row.names = T)




# spec5 results (858 samples) -----------------------------
spec5_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.3612,0.3198,0.3223,0.4330,0.3288,0.4489),
  UL= c(1.2180,1.2177,1.2163,1.1682,1.2534,1.2014)
)
spec5_xo_stab[,sapply(spec5_xo_stab, is.numeric)]<- round(spec5_xo_stab[,sapply(spec5_xo_stab, is.numeric)],2)
write.csv(spec5_xo_stab,file="spec5_xo_stab.csv",row.names = T)
#
#
#
stabwts_spec5_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec5_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec5_xo,file="stabwts_spec5_xo.csv",row.names = T)
#
#
#
spec5_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.3572,0.3056,0.3090,0.4219,0.3288,0.4489),
  UL= c(1.2065,1.1945,1.1935,1.1510,1.2534,1.2014)
)
spec5_xo_unstab[,sapply(spec5_xo_unstab, is.numeric)]<- round(spec5_xo_unstab[,sapply(spec5_xo_unstab, is.numeric)],2)
write.csv(spec5_xo_unstab,file="spec5_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec5_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec5_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec5_xo,file="unstabwts_spec5_xo.csv",row.names = T)




# spec6 results (858 samples) -----------------------------
spec6_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4577,0.4460,0.4481,0.5367,0.4297,0.5128),
  UL= c(1.2170,1.2176,1.2162,1.1674,1.3026,1.2321)
)
spec6_xo_stab[,sapply(spec6_xo_stab, is.numeric)]<- round(spec6_xo_stab[,sapply(spec6_xo_stab, is.numeric)],2)
write.csv(spec6_xo_stab,file="spec6_xo_stab.csv",row.names = T)
#
#
# 
stabwts_spec6_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec6_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec6_xo,file="stabwts_spec6_xo.csv",row.names = T)
#
#
#
spec6_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4428,0.4340,0.4361,0.5292,0.4297,0.5128),
  UL= c(1.2277,1.2199,1.2186,1.1666,1.3026,1.2321)
)
spec6_xo_unstab[,sapply(spec6_xo_unstab, is.numeric)]<- round(spec6_xo_unstab[,sapply(spec6_xo_unstab, is.numeric)],2)
write.csv(spec6_xo_unstab,file="spec6_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec6_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec6_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec6_xo,file="unstabwts_spec6_xo.csv",row.names = T)




# spec7 results (858 samples) -----------------------------
spec7_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.2279,0.0971,0.1070,0.3215,0.1450,0.3284),
  UL= c(1.1932,1.1995,1.1982,1.1581,1.3139,1.2518)
)
spec7_xo_stab[,sapply(spec7_xo_stab, is.numeric)]<- round(spec7_xo_stab[,sapply(spec7_xo_stab, is.numeric)],2)
write.csv(spec7_xo_stab,file="spec7_xo_stab.csv",row.names = T)
#
#
# 
stabwts_spec7_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec7_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec7_xo,file="stabwts_spec7_xo.csv",row.names = T)
#
#
#
spec7_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.2299,0.0982,0.1076,0.3237,0.1450,0.3284),
  UL= c(1.2114,1.2230,1.2215,1.1746,1.3139,1.2518)
)
spec7_xo_unstab[,sapply(spec7_xo_unstab, is.numeric)]<- round(spec7_xo_unstab[,sapply(spec7_xo_unstab, is.numeric)],2)
write.csv(spec7_xo_unstab,file="spec7_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec7_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec7_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec7_xo,file="unstabwts_spec7_xo.csv",row.names = T)




# spec8 results (858 samples) -----------------------------
spec8_xo_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.2153,0.1094,0.1187,0.3233,0.1476,0.3157),
  UL= c(0.9956,0.9801,0.9802,0.9841,1.0944,1.0749)
)
spec8_xo_stab[,sapply(spec8_xo_stab, is.numeric)]<- round(spec8_xo_stab[,sapply(spec8_xo_stab, is.numeric)],2)
write.csv(spec8_xo_stab,file="spec8_xo_stab.csv",row.names = T)
#
#
# 
stabwts_spec8_xo<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec8_xo)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec8_xo,file="stabwts_spec8_xo.csv",row.names = T)
#
#
#
spec8_xo_unstab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.2167,0.1069,0.1173,0.3212,0.1476,0.3157),
  UL= c(1.0068,0.9858,0.9859 ,0.9889,1.0944,1.0749)
)
spec8_xo_unstab[,sapply(spec8_xo_unstab, is.numeric)]<- round(spec8_xo_unstab[,sapply(spec8_xo_unstab, is.numeric)],2)
write.csv(spec8_xo_unstab,file="spec8_xo_unstab.csv",row.names = T)
#
#
#
unstabwts_spec8_xo<- cbind(mean_sd_unstab_xo,min_max_unstab_xo)
colnames(unstabwts_spec8_xo)<- c("Mean(SD)","Min(Max)")
write.csv(unstabwts_spec8_xo,file="unstabwts_spec8_xo.csv",row.names = T)



### All specifications xo stab---------------------------
all_specs_xo_stab<- rbind(spec1_xo_stab,spec2_xo_stab,spec3_xo_stab,
                          spec4_xo_stab,spec5_xo_stab,spec6_xo_stab,
                          spec7_xo_stab,spec8_xo_stab)
all_specs_xo_stab_df<- as.data.frame(all_specs_xo_stab)
rownames(all_specs_xo_stab_df)<- NULL
write.csv(all_specs_xo_stab_df,"all_specs_xo_stab_df.csv",row.names = T) # change later to table nb
#
#
#
### All specifications xo unstab---------------------------
all_specs_xo_unstab<- rbind(spec1_xo_unstab,spec2_xo_unstab,spec3_xo_unstab,
                            spec4_xo_unstab,spec5_xo_unstab,spec6_xo_unstab,
                            spec7_xo_unstab,spec8_xo_unstab)
all_specs_xo_unstab_df<- as.data.frame(all_specs_xo_unstab)
rownames(all_specs_xo_unstab_df)<- NULL
write.csv(all_specs_xo_unstab_df,"all_specs_xo_unstab_df.csv",row.names = T) # change later to table nb
#
#
#
# Forest Plots xo cHR---------------------------

data_forest<- data.frame(
  Specification= c("1","2","3","4","5","6","7","8"),
  mean= c(0.69,0.69, 0.67,0.69,0.65,0.73,0.40,0.38),
  lower=c(0.39,0.41,0.38,0.39,0.32,0.45,0.11,0.12),
  upper=c(1.21, 1.21, 1.26,1.21,1.22,1.22, 1.20, 0.98),
  cHR= c("0.69","0.69", "0.67" ,"0.69","0.65","0.73","0.40","0.38"),
  CI= c("0.39,1.21","0.41,1.21","0.38,1.26","0.39,1.21","0.32,1.22","0.45,1.22",
        "0.11,1.20","0.12,0.98")
)

forest_xo_cHR<- data_forest |>
  forestplot(labeltext= c(Specification,cHR,CI),
             #title= "Forest plot: Cumulative Hazard ratio with 95% Confidence interval of Overall Survival adjusted for Lost to follow-up estimated using IPCW"
             clip= c(0.1,2),
             vertices=TRUE,
             xlog=T,
             boxsize=0.1,
             xlab= "cHR (95%CI)",
             graph.pos=4,
             text_size=2,
             spacing=0,
             txt_gp=fpTxtGp(cex=0.95), # size
             axes=gpar(cex=0.7))|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Specification= c("","Specification"),
                cHR= c("","cHR"),
                CI= c("","95% CI"))|>
  fp_set_zebra_style("#EFEFEF")
forest_xo_cHR


# Forest Plots xo RR---------------------------

data_forest<- data.frame(
  Specification= c("1","2","3","4","5","6","7","8"),
  mean= c(0.75,0.75, 0.74,0.75,0.72,0.79,0.53,0.52),
  lower=c(0.49,0.51, 0.49,0.49,0.43,0.54,0.32,0.32),
  upper=c(1.16, 1.16, 1.20,1.16,1.17,1.17, 1.16, 0.98),
  RR= c("0.75","0.75", "0.74","0.75","0.72","0.79","0.53","0.52"),
  CI= c("0.49,1.16","0.51,1.16","0.49,1.20","0.49,1.16","0.43,1.17","0.54,1.17",
        "0.32,1.16","0.32,0.98")
)

forest_xo_RR<- data_forest |>
  forestplot(labeltext= c(Specification,RR,CI),
             #title= "Forest plot: Risk ratio with 95% Confidence interval of Overall Survival adjusted for Lost to follow-up estimated using IPCW"
             clip= c(0.2,2),
             vertices=TRUE,
             xlog=T,
             boxsize=0.1,
             xlab= "RR (95%CI)",
             graph.pos=4,
             text_size=2,
             spacing=0,
             txt_gp=fpTxtGp(cex=0.95), # size
             axes=gpar(cex=0.7))|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Specification= c("","Specification"),
                RR= c("","RR"),
                CI= c("","95% CI"))|>
  fp_set_zebra_style("#EFEFEF")
forest_xo_RR



#-------------------------------------------------------------------------------
### XO adjusted analysis Spec 7 with different truncation ----------------------

df_xotd<- df_ipcw_pp[complete.cases(df_ipcw_pp$xotd),]

analyses.boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  dd$wt2 <- NULL
  dd$stabwt2<- NULL
  
  
  ## Step 2: Fit the weight models based on dd
  
  ### Numerator control for XO
  nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
                       family =binomial()) # Predict P for control arm

  # Predict
  dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  dd$pnumerator2_1<- 0


  ### Denominator control for XO
  dmodel_xotd_0<- glm(
    xotd ~ time
    + SMKHISGR1 + ecogtdGR2 + AGE + tltd_wins
    + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL,
    data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
    family =binomial())

  # Predict
  dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  dd$pdenominator2_1<- 0
  

  # Weight Calculation
  
  dd<- dd[order(dd$id,dd$time),] # Contribution from xotd(t)=0 is 1-P # Contribution from xotd(t)=1 is P
  
  dd<- dd%>%
    dplyr::mutate(num2= ifelse(plannedtrt==1,
                               (xotd*pnumerator2_1 + (1-xotd)*(1-pnumerator2_1)),
                               (xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0))),        
                  den2=ifelse(plannedtrt==1,
                              (xotd*pdenominator2_1 + (1-xotd)* (1-pdenominator2_1)),
                              (xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0))),
                  num2= ifelse(time==0,1,num2),
                  den2= ifelse(time==0,1,den2)
    ) %>%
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
  
  # truncation percentile: 100
  percentile_100 <- quantile(dd$stabwt2, 1)
  dd$tstabwt2<- dd$stabwt2
  dd$tstabwt2[dd$stabwt2>percentile_100]<- percentile_100
  
  # truncation percentile: 99
  percentile_99 <- quantile(dd$stabwt2, 0.99)
  dd$tstabwt2<- dd$stabwt2
  dd$tstabwt2[dd$stabwt2>percentile_99]<- percentile_99
  # 
  # truncation percentile: 95
  percentile_95 <- quantile(dd$stabwt2, 0.95)
  dd$tstabwt2<- dd$stabwt2
  dd$tstabwt2[dd$stabwt2>percentile_95]<- percentile_95
  # 
  # truncation percentile: 90
  percentile_90 <- quantile(dd$stabwt2, 0.90)
  dd$tstabwt2<- dd$stabwt2
  dd$tstabwt2[dd$stabwt2>percentile_90]<- percentile_90
  # 
  # truncation percentile: 75
  percentile_75 <- quantile(dd$stabwt2, 0.75)
  dd$tstabwt2<- dd$stabwt2
  dd$tstabwt2[dd$stabwt2>percentile_75]<- percentile_75
  # 
  # # truncation percentile: 50
  # percentile_50 <- quantile(dd$stabwt2, 0.5)
  # dd$tstabwt2<- dd$stabwt2
  # dd$tstabwt2[dd$stabwt2>percentile_50]<- percentile_50

  # Distribution of truncated weights
  data_all= dd
  data= data_all[data_all$xotd==0,]
  mean_tstab<- round(mean(data$tstabwt2),2)
  sd_tstab<- round(sd(data$tstabwt2),2)
  min_tstab<- round(min(data$tstabwt2),2)
  max_tstab<- round(max(data$tstabwt2),2)
  
  ## Step 3: Remove observations at censoring and fit the outcomes model
  dd_outcome<- dd[dd$xotd==0,]
  
  # Cox proportional hazard model
  
  xo.cox <- coxph(Surv(time,time+1,deathtd) ~ plannedtrt + cluster(id), robust = T,
                  data = dd_outcome, weights=tstabwt2, ties = ("breslow"))
  
  ### HR
  HR<- exp(coef(xo.cox))[1]
  
  
  # Pooled logistic regression (dHR, cHR, RR)
  xo.logit<- glm(deathtd ~ time + time2 + factor(plannedtrt),
                 data= dd_outcome, weights= tstabwt2, family =quasibinomial())
  
  ### dHR
  dHR<- exp(coef(xo.logit))[4]
  ### cHR and RR
  dd_outcome$prob<- 1-predict(xo.logit, newdata=dd_outcome, type="response") # prob: survival probability
  dd_1<- dd_outcome%>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      surv=cumprod(prob))
  dd_1<- dd_1[,c('surv','plannedtrt','time')]
  results<- dd_1%>%
    dplyr::group_by(time, plannedtrt)%>%
    dplyr::summarize(mean_survival=mean(surv))
  results<- results%>%
    dplyr::ungroup()%>%
    dplyr:: mutate(
      time=time+1
    )
  results<- dplyr::bind_rows(c(time=0,plannedtrt=0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results )
  results$plannedtrtf<- factor(results$plannedtrt,labels=c("Crizotinib","Brigatinib"))
  wide_results<- reshape2::dcast(results, time ~ plannedtrtf,value.var = 'mean_survival')
  wide_results<- wide_results%>%
    mutate(
      risk0=(1-Crizotinib),
      risk1=(1-Brigatinib),
      RD= (1-Brigatinib)-(1-Crizotinib),
      cHR= log(Brigatinib)/log(Crizotinib),
      RR=(1-Brigatinib)/(1-Crizotinib))
  
  
  # KM Estimator (Note: run K= 48)
  kmfit<- survfit(Surv(time, time+1,deathtd) ~ plannedtrt, weights = tstabwt2, data = dd_outcome)
  
  ### cHR
  S0<- summary(kmfit, times=k, extend=T)$surv[1]
  S1<- summary(kmfit, times=k, extend=T)$surv[2]
  cHR_km<- log(S1)/log(S0)
  
  ### RR
  R0_km<- 1-summary(kmfit, times = k)$surv[1]
  R1_km<- 1-summary(kmfit, times = k)$surv[2]
  RD_km<- R1_km-R0_km
  RR_km<- R1_km/R0_km
  
  
  # Return results
  #print(head(dd_outcome))
  assign("data_xo_final",dd_outcome,envir = .GlobalEnv)
  assign("results_xo_final",results,envir = .GlobalEnv)
  
  return(c(HR,
           dHR,
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)],
           cHR_km,
           RR_km,
           mean_tstab,
           sd_tstab,
           min_tstab,
           max_tstab))
} 


boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)
final.results<- boot(data= df_xotd, statistic= boot.robust, R=1000) 
final.results$t0

# CoxPH
HR<- round(final.results$t0[[1]],2)
HR
conf_interval_HR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 1)
conf_interval_HR


# Pooled logistic regression
dHR<- round(final.results$t0[[2]],2)
dHR
conf_interval_dHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 2)
conf_interval_dHR
#
cHR<- round(final.results$t0[[6]],2)
cHR
conf_interval_cHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 6)
conf_interval_cHR
#
RR<- round(final.results$t0[[7]],2)
RR
conf_interval_RR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 7)
conf_interval_RR


# KM Estimator
cHR_km<-round(final.results$t0[[8]],2)
cHR_km
conf_interval_cHR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 8)
conf_interval_cHR_km
#
RR_km<-round(final.results$t0[[9]],2)
RR_km
conf_interval_RR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 9)
conf_interval_RR_km
#
# Distribution of xo tstab wts
mean_tstab<- round(as.numeric(final.results$t0[[10]]),2)
sd_tstab<- round(as.numeric(final.results$t0[[11]]),2)
mean_sd_tstab<- paste0(mean_tstab,"(",sd_tstab,")")
min_tstab<- round(as.numeric(final.results$t0[[12]]),2)
max_tstab<- round(as.numeric(final.results$t0[[13]]),2)
min_max_tstab<- paste0(min_tstab,"(",max_tstab,")")
#
#
# results for truncation percentile 100 (858 samples) --------------------------
spec7_tstab_100<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.2279,0.0971,0.1070,0.3215,0.1450,0.3284),
  UL= c(1.1932,1.1995,1.1982,1.1581,1.3139,1.2518)
)
spec7_tstab_100[,sapply(spec7_tstab_100, is.numeric)]<- round(spec7_tstab_100[,sapply(spec7_tstab_100, is.numeric)],2)
write.csv(spec7_tstab_100,file="spec7_tstab_100.csv",row.names = T)
#
tstabwt_spec7_100<- cbind(mean_sd_tstab,min_max_tstab)
colnames(tstabwt_spec7_100)<- c("Mean(SD)","Min(Max)")
write.csv(tstabwt_spec7_100,file="tstabwt_spec7_100.csv",row.names = T)
#
#
#
# results for truncation percentile 99 (858 samples) ---------------------------
spec7_tstab_99<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4040,0.3880,0.3904,0.4932,0.3763,0.4802),
  UL= c(1.1614,1.1596,1.1587,1.1251,1.2519,1.1964)
)
spec7_tstab_99[,sapply(spec7_tstab_99, is.numeric)]<- round(spec7_tstab_99[,sapply(spec7_tstab_99, is.numeric)],2)
write.csv(spec7_tstab_99,file="spec7_tstab_99.csv",row.names = T)
#
tstabwt_spec7_99<- cbind(mean_sd_tstab,min_max_tstab)
colnames(tstabwt_spec7_99)<- c("Mean(SD)","Min(Max)")
write.csv(tstabwt_spec7_99,file="tstabwt_spec7_99.csv",row.names = T)
#
#
# results for truncation percentile 95 (858 samples) ---------------------------
spec7_tstab_95<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5209,0.5168,0.5187,0.5949,0.4845,0.5665),
  UL= c(1.3454,1.3502,1.3479,1.2765,1.5114,1.4125)
)
spec7_tstab_95[,sapply(spec7_tstab_95, is.numeric)]<- round(spec7_tstab_95[,sapply(spec7_tstab_95, is.numeric)],2)
write.csv(spec7_tstab_95,file="spec7_tstab_95.csv",row.names = T)
#
tstabwt_spec7_95<- cbind(mean_sd_tstab,min_max_tstab)
colnames(tstabwt_spec7_95)<- c("Mean(SD)","Min(Max)")
write.csv(tstabwt_spec7_95,file="tstabwt_spec7_95.csv",row.names = T)
#
#
# results for truncation percentile 90 (858 samples)----------------------------
spec7_tstab_90<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5381,0.5327,0.5344,0.6060,0.4958,0.5803),
  UL= c(1.4074,1.4071,1.4047,1.3192,1.5547,1.4345)
)
spec7_tstab_90[,sapply(spec7_tstab_90, is.numeric)]<- round(spec7_tstab_90[,sapply(spec7_tstab_90, is.numeric)],2)
write.csv(spec7_tstab_90,file="spec7_tstab_90.csv",row.names = T)
#
tstabwt_spec7_90<- cbind(mean_sd_tstab,min_max_tstab)
colnames(tstabwt_spec7_90)<- c("Mean(SD)","Min(Max)")
write.csv(tstabwt_spec7_90,file="tstabwt_spec7_90.csv",row.names = T)
#
#
#
# results for truncation percentile 75 (858 samples)----------------------------
spec7_tstab_75<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5381,0.5327,0.5344,0.6060,0.4958,0.5803),
  UL= c(1.4074,1.4071,1.4047,1.3192,1.5547,1.4345)
)
spec7_tstab_75[,sapply(spec7_tstab_75, is.numeric)]<- round(spec7_tstab_75[,sapply(spec7_tstab_75, is.numeric)],2)
write.csv(spec7_tstab_75,file="spec7_tstab_75.csv",row.names = T)
#
tstabwt_spec7_75<- cbind(mean_sd_tstab,min_max_tstab)
colnames(tstabwt_spec7_75)<- c("Mean(SD)","Min(Max)")
write.csv(tstabwt_spec7_75,file="tstabwt_spec7_75.csv",row.names = T)
#
#
#
# results for truncation percentile 50 (858 samples)----------------------------
spec7_tstab_50<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5381,0.5327,0.5344,0.6060,0.4958,0.5803),
  UL= c(1.4074,1.4071,1.4047,1.3192,1.5547,1.4345)
)
spec7_tstab_50[,sapply(spec7_tstab_50, is.numeric)]<- round(spec7_tstab_50[,sapply(spec7_tstab_50, is.numeric)],2)
write.csv(spec7_tstab_50,file="spec7_tstab_50.csv",row.names = T)
#
tstabwt_spec7_50<- cbind(mean_sd_tstab,min_max_tstab)
colnames(tstabwt_spec7_50)<- c("Mean(SD)","Min(Max)")
write.csv(tstabwt_spec7_50,file="tstabwt_spec7_50.csv",row.names = T)
#
#
#
# All results for truncation ---------------------------
all_truncations<- rbind(spec7_tstab_100,spec7_tstab_99,spec7_tstab_95,
                        spec7_tstab_90,spec7_tstab_75,spec7_tstab_50)
all_truncations_df<- as.data.frame(all_truncations)
rownames(all_truncations_df)<- NULL
write.csv(all_truncations_df,"all_truncations_df.csv",row.names = T) # change later to table nb
#
#
#
#-------------------------------------------------------------------------------
### leverage pts analysis-------------------------------------------------------

df_xotd<- df_ipcw_pp[complete.cases(df_ipcw_pp$xotd),]

analyses.boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  dd$wt2 <- NULL
  dd$stabwt2<- NULL
  
  ## Step 2: Fit the weight models based on dd
  
  ### Numerator control for XO
  nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
                       family =binomial()) # Predict P for control arm

  # Predict
  dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  dd$pnumerator2_1<- 0


  ### Denominator control for XO
  dmodel_xotd_0<- glm(
    xotd ~ time
    + SMKHISGR1 + ecogtdGR2 + AGE + tltd_wins
    + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL,
    data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
    family =binomial())

  # Predict
  dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  dd$pdenominator2_1<- 0
  
  
  # Weight Calculation
  
  dd<- dd[order(dd$id,dd$time),] # Contribution from xotd(t)=0 is 1-P # Contribution from xotd(t)=1 is P
  
  dd<- dd%>%
    dplyr::mutate(num2= ifelse(plannedtrt==1,
                               (xotd*pnumerator2_1 + (1-xotd)*(1-pnumerator2_1)),
                               (xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0))),        
                  den2=ifelse(plannedtrt==1,
                              (xotd*pdenominator2_1 + (1-xotd)* (1-pdenominator2_1)),
                              (xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0))),
                  num2= ifelse(time==0,1,num2),
                  den2= ifelse(time==0,1,den2)
    ) %>%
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
  
  dd_outcome= dd[complete.cases(dd$xotd) & dd$xotd==0,]
  obs_with_extreme_wts<- dd_outcome$stabwt2>=8 & dd_outcome$deathtd==1
  dd_outcome$stabwt2[obs_with_extreme_wts]<- 5
  
  # Distribution of stab wts
  mean_stab_xo<- mean(dd_outcome$stabwt2)
  sd_stab_xo<- sd(dd_outcome$stabwt2)
  min_stab_xo<- min(dd_outcome$stabwt2)
  max_stab_xo<- max(dd_outcome$stabwt2)
  
  ## Step 3: Remove observations at censoring and fit the outcomes model
  
  
  # Cox proportional hazard model
  
  xo.cox <- coxph(Surv(time,time+1,deathtd) ~ plannedtrt + cluster(id), robust = T,
                  data = dd_outcome, weights=stabwt2, ties = ("breslow"))
  
  ### HR
  HR<- exp(coef(xo.cox))[1]
  
  
  # Pooled logistic regression (dHR, cHR, RR)
  xo.logit<- glm(deathtd ~ time + time2 + factor(plannedtrt),
                 data= dd_outcome, weights= stabwt2, family =quasibinomial())
  
  ### dHR
  dHR<- exp(coef(xo.logit))[4]
  ### cHR and RR
  dd_outcome$prob<- 1-predict(xo.logit, newdata=dd_outcome, type="response") # prob: survival probability
  dd_1<- dd_outcome%>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      surv=cumprod(prob))
  dd_1<- dd_1[,c('surv','plannedtrt','time')]
  results<- dd_1%>%
    dplyr::group_by(time, plannedtrt)%>%
    dplyr::summarize(mean_survival=mean(surv))
  results<- results%>%
    dplyr::ungroup()%>%
    dplyr:: mutate(
      time=time+1
    )
  results<- dplyr::bind_rows(c(time=0,plannedtrt=0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results )
  results$plannedtrtf<- factor(results$plannedtrt,labels=c("Crizotinib","Brigatinib"))
  wide_results<- reshape2::dcast(results, time ~ plannedtrtf,value.var = 'mean_survival')
  wide_results<- wide_results%>%
    mutate(
      risk0=(1-Crizotinib),
      risk1=(1-Brigatinib),
      RD= (1-Brigatinib)-(1-Crizotinib),
      cHR= log(Brigatinib)/log(Crizotinib),
      RR=(1-Brigatinib)/(1-Crizotinib))
  
  
  # KM Estimator (Note: run K= 48)
  kmfit<- survfit(Surv(time, time+1,deathtd) ~ plannedtrt, weights = stabwt2, data = dd_outcome)
  
  ### cHR
  S0<- summary(kmfit, times=k, extend=T)$surv[1]
  S1<- summary(kmfit, times=k, extend=T)$surv[2]
  cHR_km<- log(S1)/log(S0)
  
  ### RR
  R0_km<- 1-summary(kmfit, times = k)$surv[1]
  R1_km<- 1-summary(kmfit, times = k)$surv[2]
  RD_km<- R1_km-R0_km
  RR_km<- R1_km/R0_km
  
  
  # Return results
  
  return(c(HR,
           dHR,
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)],
           cHR_km,
           RR_km,
           mean_stab_xo,
           sd_stab_xo,
           min_stab_xo,
           max_stab_xo))
} 

# Set replicate failures to NA
boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)

final.results<- boot(data= df_xotd, statistic= boot.robust, R=1000) 
final.results$t0

# CoxPH
HR<- round(final.results$t0[[1]],2)
HR
conf_interval_HR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 1)
conf_interval_HR


# Pooled logistic regression
dHR<- round(final.results$t0[[2]],2)
dHR
conf_interval_dHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 2)
conf_interval_dHR
#
cHR<- round(final.results$t0[[6]],2)
cHR
conf_interval_cHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 6)
conf_interval_cHR
#
RR<- round(final.results$t0[[7]],2)
RR
conf_interval_RR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 7)
conf_interval_RR

# KM Estimator
cHR_km<-round(final.results$t0[[8]],2)
cHR_km
conf_interval_cHR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 8)
conf_interval_cHR_km
#
RR_km<-round(final.results$t0[[9]],2)
RR_km
conf_interval_RR_km<- boot.ci(final.results, conf = 0.95, type = "perc", index = 9)
conf_interval_RR_km
#
#
#
# Distribution of xo stab wts
mean_stab_xo<- round(as.numeric(final.results$t0[[10]]),2)
sd_stab_xo<- round(as.numeric(final.results$t0[[11]]),2)
mean_sd_stab_xo<- paste0(mean_stab_xo,"(",sd_stab_xo,")")
min_stab_xo<- round(as.numeric(final.results$t0[[12]]),2)
max_stab_xo<- round(as.numeric(final.results$t0[[13]]),2)
min_max_stab_xo<- paste0(min_stab_xo,"(",max_stab_xo,")")
#
#
#
# spec7 results after adjusting the weights of 3 leverage pts (858 samples) -----------------------------
spec7_xo_stab_leverage<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.3959,0.3794,0.3820,0.4875,0.3570,0.4682),
  UL= c(1.3168,1.4942,1.4917,1.4001,1.4177,1.3339)
)
spec7_xo_stab_leverage[,sapply(spec7_xo_stab_leverage, is.numeric)]<- 
  round(spec7_xo_stab_leverage[,sapply(spec7_xo_stab_leverage, is.numeric)],2)
write.csv(spec7_xo_stab_leverage,file="spec7_xo_stab_leverage.csv",row.names = T)
#
#
# 
stabwts_spec7_xo_leverage<- cbind(mean_sd_stab_xo,min_max_stab_xo)
colnames(stabwts_spec7_xo_leverage)<- c("Mean(SD)","Min(Max)")
write.csv(stabwts_spec7_xo_leverage,file="stabwts_spec7_xo_leverage.csv",row.names = T)
#-------------------------------------------------------------------------------
# Analysis 3: LTFU and XO adjusted analysis-------------------------------------

analyses.boot<- function(data, indices){
  
  # Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  dd$wt1 <- NULL
  dd$stabwt1<- NULL
  dd$wt2 <- NULL
  dd$stabwt2<- NULL
  
  # Step 2: Weighting model for LTFU
  
  # Numerator control for LTFU
  nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
                      data=dd[dd$plannedtrt==0,], family =binomial())
  
  # Numerator exp for LTFU
  nmodel_lofu_1<- glm(censoringtd_new ~ time + time2, 
                      data=dd[dd$plannedtrt==1,], family =binomial())
  
  # Predict
  dd$pnumerator1_0<- predict(nmodel_lofu_0, newdata=dd, type='response')
  dd$pnumerator1_1<- predict(nmodel_lofu_1, newdata=dd, type='response')
  
  # Denominator control for LTFU
  dmodel_lofu_0<- glm(
    censoringtd_new ~ time + SMKHISGR1 + STRATRAN + ecogtdGR1
    + AGE + MICNSFL + tltd_wins + progtd + trttd + LIASE + DIAGINITGR3
    + time2
    + AGE2,
    data=dd[dd$plannedtrt==0,],
    family =binomial())
  
  # Denominator exp for LTFU
  dmodel_lofu_1<- glm(
    censoringtd_new ~ time + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR1 
    + tltd_wins + icprogtd + progtd + RACEGR1 + SMKHISGR1 + MICNSFL 
    + DIAGINITGR3 + PRRADYN + time2 + AGE2,
    data=dd[dd$plannedtrt==1,],
    family =binomial())
  
  # Predict
  dd$pdenominator1_0<- predict(dmodel_lofu_0, newdata=dd, type='response')
  dd$pdenominator1_1<- predict(dmodel_lofu_1, newdata=dd, type='response')
  
  
  # Weight Calculation for LTFU
  
  # Order the data by "id" and "time"
  dd<- dd[order(dd$id,dd$time),]
  
  # Calculate num1 and den1 
  dd<- dd%>%dplyr::mutate(
    num1= ifelse(plannedtrt==1,
                 (censoringtd_new*pnumerator1_1 + (1-censoringtd_new)*(1-pnumerator1_1)),
                 (censoringtd_new*pnumerator1_0 + (1-censoringtd_new)* (1-pnumerator1_0))),
    den1=ifelse(plannedtrt==1,
                (censoringtd_new*pdenominator1_1 + (1-censoringtd_new)* (1-pdenominator1_1)),
                (censoringtd_new*pdenominator1_0 + (1-censoringtd_new)* (1-pdenominator1_0))),
    num1= ifelse(time==0,1,num1),
    den1= ifelse(time==0,1,den1)
  ) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(
      n1= cumprod(num1),
      d1= cumprod(den1)
    )%>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      stabwt1= n1/d1, # stabilized weights
      wt1=1/d1        # unstabilized weights 
    )
  
  dd_wts= dd[dd$censoringtd_new==0,]
  
  # Distribution of ltfu unstab wts
  mean_unstab<- mean(dd_wts$wt1)
  sd_unstab<- sd(dd_wts$wt1)
  min_unstab<- min(dd_wts$wt1)
  max_unstab<- max(dd_wts$wt1)
  
  
  # Distribution of ltfu Stabwts
  mean_stab<- mean(dd_wts$stabwt1)
  sd_stab<- sd(dd_wts$stabwt1)
  min_stab<- min(dd_wts$stabwt1)
  max_stab<- max(dd_wts$stabwt1)
  
  # Step 3: Weighting model for LTFU
  # Note: uncomment and execute only one spec at a time (either 4 or 7)
  
  # spec 4 --------------
  
  ### Numerator control for XO
  nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,], family =binomial()) # Predict P for control arm

  # Predict
  dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') #Set Numerator for Experimental =1 by setting P to 0
  dd$pnumerator2_1<- 0


  ### Denominator control for XO
  dmodel_xotd_0<- glm(
    xotd ~ time
    + SMKHISGR1 + ecogtdGR1 + AGE + tltd_wins + progtime
    + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL
    + progtime2,
    data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
    family =binomial())

  # Predict
  dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  dd$pdenominator2_1<- 0
  
  # spec 7 --------------
  
  # ### Numerator control for XO
  # nmodel_xotd_0<- glm( xotd ~ time, data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0,],
  #                      family =binomial()) # Predict P for control arm
  # 
  # # Predict
  # dd$pnumerator2_0<- predict(nmodel_xotd_0, newdata=dd, type='response') # Set Numerator for Experimental =1 by setting P to 0
  # dd$pnumerator2_1<- 0
  # 
  # 
  # ### Denominator control for XO
  # dmodel_xotd_0<- glm(
  #   xotd ~ time
  #   + SMKHISGR1 + ecogtdGR2 + AGE + tltd_wins
  #   + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL,
  #   data=dd[complete.cases(dd$xotd) & dd$plannedtrt==0 & dd$progtd==1,],
  #   family =binomial())
  # 
  # # Predict
  # dd$pdenominator2_0<- predict(dmodel_xotd_0, newdata=dd, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
  # dd$pdenominator2_0[dd$plannedtrt==0 & dd$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
  # dd$pdenominator2_1<- 0
  # 
  
  # Weight Calculation for XO
  
  dd<- dd[order(dd$id,dd$time),] 
  
  dd<- dd%>%
    dplyr::mutate(num2= ifelse(plannedtrt==1,
                               (xotd*pnumerator2_1 + (1-xotd)*(1-pnumerator2_1)),
                               (xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0))),        
                  den2=ifelse(plannedtrt==1,
                              (xotd*pdenominator2_1 + (1-xotd)* (1-pdenominator2_1)),
                              (xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0))),
                  num2= ifelse(time==0,1,num2),
                  den2= ifelse(time==0,1,den2)
    ) %>%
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
  
  
  dd_wts_xo= dd[complete.cases(dd$xotd) & dd$xotd==0,]
  
  # Distribution of XO unstab wts
  mean_unstab_xo<- mean(dd_wts_xo$wt2)
  sd_unstab_xo<- sd(dd_wts_xo$wt2)
  min_unstab_xo<- min(dd_wts_xo$wt2)
  max_unstab_xo<- max(dd_wts_xo$wt2)
  
  # Distribution of XO stab wts
  mean_stab_xo<- mean(dd_wts_xo$stabwt2)
  sd_stab_xo<- sd(dd_wts_xo$stabwt2)
  min_stab_xo<- min(dd_wts_xo$stabwt2)
  max_stab_xo<- max(dd_wts_xo$stabwt2)
  
  
  # Step 4: Remove observations at censoring for XO and ltfu and fit the outcomes model---------
  
  dd_outcome<- dd[dd$xotd==0 & dd$censoringtd_new==0,]
  
  
  # Cox proportional hazard model
  xo_lofu_cox <- coxph(Surv(time,time+1,deathtd) ~ plannedtrt,
                       data = dd_outcome, weights= stabwt1*stabwt2, ties = ("breslow"))
  ### HR
  HR<- exp(coef(xo_lofu_cox))[1]
  
  
  # Pooled logistic regression
  xo_lofu_glm<- glm(deathtd ~ time + time2 + factor(plannedtrt),
                    data= dd_outcome, weights= stabwt1*stabwt2, family =quasibinomial())
  ### dHR
  dHR<- exp(coef(xo_lofu_glm))[[4]]
  ### cHR and RR
  dd_outcome$prob<- 1-predict(xo_lofu_glm, newdata=dd_outcome, type="response")
  dd_outcome_1<- dd_outcome%>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      surv=cumprod(prob))
  dd_outcome_1<- dd_outcome_1[,c('surv','plannedtrt','time')]
  results<- dd_outcome_1%>%
    dplyr::group_by(time, plannedtrt)%>%
    dplyr::summarize(mean_survival=mean(surv))
  results<- results%>%
    dplyr::ungroup()%>%
    dplyr:: mutate(
      time=time+1
    )
  results<- dplyr::bind_rows(c(time=0,plannedtrt=0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results )
  results$plannedtrtf<- factor(results$plannedtrt,labels=c("Crizotinib","Brigatinib"))
  wide_results<- reshape2::dcast(results, time ~ plannedtrtf,value.var = 'mean_survival')
  wide_results<- wide_results%>%
    mutate(
      risk0=(1-Crizotinib),
      risk1=(1-Brigatinib),
      RD= (1-Brigatinib)-(1-Crizotinib),
      cHR= log(Brigatinib)/log(Crizotinib),
      RR=(1-Brigatinib)/(1-Crizotinib),
      s0=Crizotinib,
      s1=Brigatinib)
  
  
  # KM Estimator
  km.fit.xo.lofu = survfit(Surv(time,time+1,deathtd) ~ plannedtrt, data = dd_outcome, weights = stabwt1*stabwt2)
  ### cHR
  S0<- summary(km.fit.xo.lofu, times=k, extend=T)$surv[1]
  S1<- summary(km.fit.xo.lofu, times=k, extend=T)$surv[2]
  cHR_km<- log(S1)/log(S0)
  ### RR
  R0_km<- 1-summary(km.fit.xo.lofu, times = k)$surv[1]
  R1_km<- 1-summary(km.fit.xo.lofu, times = k)$surv[2]
  RD_km<- R1_km-R0_km
  RR_km<- R1_km/R0_km
  ### Surv. prob in control
  km_p0_12<- summary(km.fit.xo.lofu, times=12, extend=T)$surv[1]
  km_p0_24<- summary(km.fit.xo.lofu, times=24, extend=T)$surv[1]
  km_p0_36<- summary(km.fit.xo.lofu, times=36, extend=T)$surv[1]
  km_p0_48<- summary(km.fit.xo.lofu, times=48, extend=T)$surv[1]
  
  ### Surv. prob in exp
  km_p1_12<- summary(km.fit.xo.lofu, times=12, extend=T)$surv[2]
  km_p1_24<- summary(km.fit.xo.lofu, times=24, extend=T)$surv[2]
  km_p1_36<- summary(km.fit.xo.lofu, times=36, extend=T)$surv[2]
  km_p1_48<- summary(km.fit.xo.lofu, times=48, extend=T)$surv[2]
  
  # Return results--------------------------------------------------------------
  
  #print(head(dd_outcome))
  #assign("data_ipcw_final",dd_outcome,envir = .GlobalEnv)
  #assign("results_final",results,envir = .GlobalEnv)
  
  return(c(HR,
           dHR, 
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)],
           cHR_km,
           RR_km,
           wide_results$s0[which(wide_results$time==12)],   
           wide_results$s0[which(wide_results$time==24)],   
           wide_results$s0[which(wide_results$time==36)],   
           wide_results$s0[which(wide_results$time==48)],   
           wide_results$s1[which(wide_results$time==12)],   
           wide_results$s1[which(wide_results$time==24)],   
           wide_results$s1[which(wide_results$time==36)],   
           wide_results$s1[which(wide_results$time==48)],
           mean_unstab,
           sd_unstab,
           min_unstab,
           max_unstab,
           mean_stab,
           sd_stab,
           min_stab,
           max_stab,
           mean_unstab_xo,
           sd_unstab_xo,
           min_unstab_xo,
           max_unstab_xo,
           mean_stab_xo,
           sd_stab_xo,
           min_stab_xo,
           max_stab_xo,
           km_p0_12,
           km_p0_24,
           km_p0_36,
           km_p0_48,
           km_p1_12,
           km_p1_24,
           km_p1_36,
           km_p1_48
           ))  
}

# Set replicate failures to NA
boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)

log.results<- boot(data= df_ipcw_pp, statistic= boot.robust, R=10) 
log.results$t0

# CoxPH
HR<- round(log.results$t0[[1]],2)
HR
conf_interval_HR <- boot.ci(log.results, conf = 0.95, type = "perc", index = 1)
conf_interval_HR

# Pooled logistic regression
dHR<- round(log.results$t0[[2]],2)
dHR
conf_interval_dHR <- boot.ci(log.results, conf = 0.95, type = "perc", index = 2)
conf_interval_dHR
#
cHR<- round(log.results$t0[[6]],2)
cHR
conf_interval_cHR <- boot.ci(log.results, conf = 0.95, type = "perc", index = 6)
conf_interval_cHR
#
RR<- round(log.results$t0[[7]],2)
RR
conf_interval_RR <- boot.ci(log.results, conf = 0.95, type = "perc", index = 7)
conf_interval_RR

# KM Estimator
cHR_km<-round(log.results$t0[[8]],2)
cHR_km
conf_interval_cHR_km<- boot.ci(log.results, conf = 0.95, type = "perc", index = 8)
conf_interval_cHR_km
#
RR_km<-round(log.results$t0[[9]],2)
RR_km
conf_interval_RR_km<- boot.ci(log.results, conf = 0.95, type = "perc", index = 9)
conf_interval_RR_km

# Parametric survival prob in control
p0_12<- round(log.results$t0[[10]],2)
conf_interval_p0_12<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 10)
p0_24<- round(log.results$t0[[11]],2)
conf_interval_p0_24<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 11)
p0_36<-round(log.results$t0[[12]],2)
conf_interval_p0_36<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 12)
p0_48<-round(log.results$t0[[13]],2)
conf_interval_p0_48<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 13)
#
# parametric survival prob in exp
p1_12<- round(log.results$t0[[14]],2)
conf_interval_p1_12<-boot.ci(log.results, conf = 0.95, type = "perc", index = 14) 
p1_24<- round(log.results$t0[[15]],2)
conf_interval_p1_24<- boot.ci(log.results, conf = 0.95, type = "perc", index = 15)
p1_36<-round(log.results$t0[[16]],2)
conf_interval_p1_36<- boot.ci(log.results, conf = 0.95, type = "perc", index = 16)
p1_48<-round(log.results$t0[[17]],2)
conf_interval_p1_48<- boot.ci(log.results, conf = 0.95, type = "perc", index = 17)

# Distribution of LTFU unstab wts
mean_unstab<- round(as.numeric(log.results$t0[[18]]),2)
sd_unstab<- round(as.numeric(log.results$t0[[19]]),2)
mean_sd_unstab<- paste0(mean_unstab,"(",sd_unstab,")")
min_unstab<- round(log.results$t0[[20]],2)
max_unstab<- round(log.results$t0[[21]],2)
min_max_unstab<- paste0(min_unstab,"(",max_unstab,")")

# Distribution of LTFU stab wts
mean_stab<- round(as.numeric(log.results$t0[[22]]),2)
sd_stab<- round(as.numeric(log.results$t0[[23]]),2)
mean_sd_stab<- paste0(mean_stab,"(",sd_stab,")")
min_stab<- round(as.numeric(log.results$t0[[24]]),2)
max_stab<- round(as.numeric(log.results$t0[[25]]),2)
min_max_stab<- paste0(min_stab,"(",max_stab,")")

# Distribution of XO unstab wts
mean_unstab_xo<- round(as.numeric(log.results$t0[[26]]),2)
sd_unstab_xo<- round(as.numeric(log.results$t0[[27]]),2)
mean_sd_unstab_xo<- paste0(mean_unstab_xo,"(",sd_unstab_xo,")")
min_unstab_xo<- round(as.numeric(log.results$t0[[28]]),2)
max_unstab_xo<- round(as.numeric(log.results$t0[[29]]),2)
min_max_unstab_xo<- paste0(min_unstab_xo,"(",max_unstab_xo,")")

# Distribution of XO stab wts
mean_stab_xo<- round(as.numeric(log.results$t0[[30]]),2)
sd_stab_xo<- round(as.numeric(log.results$t0[[31]]),2)
mean_sd_stab_xo<- paste0(mean_stab_xo,"(",sd_stab_xo,")")
min_stab_xo<- round(as.numeric(log.results$t0[[32]]),2)
max_stab_xo<- round(as.numeric(log.results$t0[[33]]),2)
min_max_stab_xo<- paste0(min_stab_xo,"(",max_stab_xo,")")
  

# KM survival prob in control
km_p0_12<- round(log.results$t0[[34]],2)
conf_interval_km_p0_12<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 34)
km_p0_24<- round(log.results$t0[[35]],2)
conf_interval_km_p0_24<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 35)
km_p0_36<-round(log.results$t0[[36]],2)
conf_interval_km_p0_36<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 36)
km_p0_48<-round(log.results$t0[[37]],2)
conf_interval_km_p0_48<-  boot.ci(log.results, conf = 0.95, type = "perc", index = 37)
#
# KM survival prob in exp
km_p1_12<- round(log.results$t0[[38]],2)
conf_interval_km_p1_12<-boot.ci(log.results, conf = 0.95, type = "perc", index = 38) 
km_p1_24<- round(log.results$t0[[39]],2)
conf_interval_km_p1_24<- boot.ci(log.results, conf = 0.95, type = "perc", index = 39)
km_p1_36<-round(log.results$t0[[40]],2)
conf_interval_km_p1_36<- boot.ci(log.results, conf = 0.95, type = "perc", index = 40)
km_p1_48<-round(log.results$t0[[41]],2)
conf_interval_km_p1_48<- boot.ci(log.results, conf = 0.95, type = "perc", index = 41)
#
#
#
### spec 4x4 results (872 bootstrap replicates)---------------------------------

spec_4x4_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.4231,0.4127,0.4153,0.5161,0.3851,0.4979),
  UL= c(1.2087,1.2032,1.2020,1.1576,1.3124,1.2320 )
)
spec_4x4_stab[,sapply(spec_4x4_stab, is.numeric)]<- round(spec_4x4_stab[,sapply(spec_4x4_stab, is.numeric)],2)
write.csv(spec_4x4_stab,file="spec_4x4_stab.csv",row.names = T)
#
# spec 4x4 km prob (872 bootstrap replicates) -----------------------------------------------------
km_prob_ipcw_4x4 <- data.frame(
  Time=  c("12","24","36","48"),
  Estimate_control= c(km_p0_12,km_p0_24,km_p0_36,km_p0_48),
  LL_control= c(0.7833,0.5170,0.4482,0.3610),
  UL_control= c(0.9215,0.7825,0.7269,0.6761),
  Estimate_exp= c(km_p1_12,km_p1_24,km_p1_36,km_p1_48),
  LL_exp= c(0.7767,0.6653,0.6090,0.5233),
  UL_exp= c(0.9066,0.8262,0.7785,0.7331)
)
km_prob_ipcw_4x4[,sapply(km_prob_ipcw_4x4, is.numeric)]<- round(km_prob_ipcw_4x4[,sapply(km_prob_ipcw_4x4, is.numeric)],2)*100
write.csv(km_prob_ipcw_4x4,file="km_prob_ipcw_4x4.csv",row.names = T)

# spec 7x4 results (872 bootstrap replicates)-----------------------------------
spec_7x4_stab<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.2415,0.0894,0.1036,0.3469,0.1619,0.3540),
  UL= c(1.1856,1.1991,1.1976,1.1482,1.2705,1.2011)
)
spec_7x4_stab[,sapply(spec_7x4_stab, is.numeric)]<- round(spec_7x4_stab[,sapply(spec_7x4_stab, is.numeric)],2)
write.csv(spec_7x4_stab,file="spec_7x4_stab.csv",row.names = T)
#
# spec 7x4 km prob (872 bootstrap replicates) -----------------------------------------------------
km_prob_ipcw_7x4 <- data.frame(
  Time=  c("12","24","36","48"),
  Estimate_control= c(km_p0_12,km_p0_24,km_p0_36,km_p0_48),
  LL_control= c(0.7673,0.1206,0.0755,0.0685),
  UL_control= c(0.9274,0.7696,0.7100,0.6836),
  Estimate_exp= c(km_p1_12,km_p1_24,km_p1_36,km_p1_48),
  LL_exp= c(0.7767,0.6653,0.6090,0.5233),
  UL_exp= c(0.9066,0.8262,0.7785,0.7331)
)
km_prob_ipcw_7x4[,sapply(km_prob_ipcw_7x4, is.numeric)]<- round(km_prob_ipcw_7x4[,sapply(km_prob_ipcw_7x4, is.numeric)],2)*100
write.csv(km_prob_ipcw_7x4,file="km_prob_ipcw_7x4.csv",row.names = T)

# KM Plot IPCW 4x4 or 7x4 ------------------------------------------------------

# Note: run spec 4x4  or spec 4x7
# Change name or prob table and cHR and RR text accordingly
windowsFonts(x=windowsFont("Arial"))


# Numerator control for LTFU
nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
                    data=df_ipcw_pp[df_ipcw_pp$plannedtrt==0,], family =binomial())

# Numerator exp for LTFU
nmodel_lofu_1<- glm(censoringtd_new ~ time + time2, 
                    data=df_ipcw_pp[df_ipcw_pp$plannedtrt==1,], family =binomial())

# Predict
df_ipcw_pp$pnumerator1_0<- predict(nmodel_lofu_0, newdata=df_ipcw_pp, type='response')
df_ipcw_pp$pnumerator1_1<- predict(nmodel_lofu_1, newdata=df_ipcw_pp, type='response')

# Denominator control for LTFU
dmodel_lofu_0<- glm(
  censoringtd_new ~ time + SMKHISGR1 + STRATRAN + ecogtdGR1
  + AGE + MICNSFL + tltd_wins + progtd + trttd + LIASE + DIAGINITGR3
  + time2
  + AGE2,
  data=df_ipcw_pp[df_ipcw_pp$plannedtrt==0,],
  family =binomial())

# Denominator exp for LTFU
dmodel_lofu_1<- glm(
  censoringtd_new ~ time + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR1 
  + tltd_wins + icprogtd + progtd + RACEGR1 + SMKHISGR1 + MICNSFL 
  + DIAGINITGR3 + PRRADYN + time2 + AGE2,
  data=df_ipcw_pp[df_ipcw_pp$plannedtrt==1,],
  family =binomial())

# Predict
df_ipcw_pp$pdenominator1_0<- predict(dmodel_lofu_0, newdata=df_ipcw_pp, type='response')
df_ipcw_pp$pdenominator1_1<- predict(dmodel_lofu_1, newdata=df_ipcw_pp, type='response')


# Weight Calculation

# Order the data by "id" and "time"
df_ipcw_pp<- df_ipcw_pp[order(df_ipcw_pp$id,df_ipcw_pp$time),]

# Calculate num1 and den1 
df_ipcw_pp<- df_ipcw_pp%>%dplyr::mutate(
  num1= ifelse(plannedtrt==1,
               (censoringtd_new*pnumerator1_1 + (1-censoringtd_new)*(1-pnumerator1_1)),
               (censoringtd_new*pnumerator1_0 + (1-censoringtd_new)* (1-pnumerator1_0))),
  den1=ifelse(plannedtrt==1,
              (censoringtd_new*pdenominator1_1 + (1-censoringtd_new)* (1-pdenominator1_1)),
              (censoringtd_new*pdenominator1_0 + (1-censoringtd_new)* (1-pdenominator1_0))),
  num1= ifelse(time==0,1,num1),
  den1= ifelse(time==0,1,den1)
) %>%
  dplyr::group_by(id) %>%
  dplyr::mutate(
    n1= cumprod(num1),
    d1= cumprod(den1)
  )%>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    stabwt1= n1/d1, # stabilized weights
    wt1=1/d1        # unstabilized weights 
  )

# spec 4
# 
# ### Numerator control for XO
# nmodel_xotd_0<- glm( xotd ~ time, data=df_ipcw_pp[complete.cases(df_ipcw_pp$xotd) & df_ipcw_pp$plannedtrt==0,], family =binomial()) # Predict P for control arm
# 
# # Predict
# df_ipcw_pp$pnumerator2_0<- predict(nmodel_xotd_0, newdata=df_ipcw_pp, type='response') #Set Numerator for Experimental =1 by setting P to 0
# df_ipcw_pp$pnumerator2_1<- 0
# 
# 
# ### Denominator control for XO
# dmodel_xotd_0<- glm(
#   xotd ~ time
#   + SMKHISGR1 + ecogtdGR1 + AGE + tltd_wins + progtime
#   + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL
#   + progtime2,
#   data=df_ipcw_pp[complete.cases(df_ipcw_pp$xotd) & df_ipcw_pp$plannedtrt==0 & df_ipcw_pp$progtd==1,],
#   family =binomial())
# 
# # Predict
# df_ipcw_pp$pdenominator2_0<- predict(dmodel_xotd_0, newdata=df_ipcw_pp, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
# df_ipcw_pp$pdenominator2_0[df_ipcw_pp$plannedtrt==0 & df_ipcw_pp$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
# df_ipcw_pp$pdenominator2_1<- 0

# spec 7

### Numerator control for XO
nmodel_xotd_0<- glm( xotd ~ time, data=df_ipcw_pp[complete.cases(df_ipcw_pp$xotd) & df_ipcw_pp$plannedtrt==0,],
                     family =binomial()) # Predict P for control arm

# Predict
df_ipcw_pp$pnumerator2_0<- predict(nmodel_xotd_0, newdata=df_ipcw_pp, type='response') # Set Numerator for Experimental =1 by setting P to 0
df_ipcw_pp$pnumerator2_1<- 0


### Denominator control for XO
dmodel_xotd_0<- glm(
  xotd ~ time
  + SMKHISGR1 + ecogtdGR2 + AGE + tltd_wins
  + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL,
  data=df_ipcw_pp[complete.cases(df_ipcw_pp$xotd) & df_ipcw_pp$plannedtrt==0 & df_ipcw_pp$progtd==1,],
  family =binomial())

# Predict
df_ipcw_pp$pdenominator2_0<- predict(dmodel_xotd_0, newdata=df_ipcw_pp, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
df_ipcw_pp$pdenominator2_0[df_ipcw_pp$plannedtrt==0 & df_ipcw_pp$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
df_ipcw_pp$pdenominator2_1<- 0
# 

# Weight Calculation

df_ipcw_pp<- df_ipcw_pp[order(df_ipcw_pp$id,df_ipcw_pp$time),] # Contribution from xotd(t)=0 is 1-P # Contribution from xotd(t)=1 is P
df_ipcw_pp<- df_ipcw_pp%>%
  dplyr::mutate(num2= ifelse(plannedtrt==1,
                             (xotd*pnumerator2_1 + (1-xotd)*(1-pnumerator2_1)),
                             (xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0))),        
                den2=ifelse(plannedtrt==1,
                            (xotd*pdenominator2_1 + (1-xotd)* (1-pdenominator2_1)),
                            (xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0))),
                num2= ifelse(time==0,1,num2),
                den2= ifelse(time==0,1,den2)
  ) %>%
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

dd_outcome<- df_ipcw_pp[df_ipcw_pp$xotd==0 & df_ipcw_pp$censoringtd_new==0,]

kmfit_final = survfit(Surv(time,time+1,deathtd) ~ plannedtrt, data = dd_outcome,
                 weights = stabwt1*stabwt2)
survplot_ipcw<- ggsurvplot(kmfit_final,
                           data=dd_outcome,
                           #title="Overall Survival: IPCW adjusted analysis for switching and \n Loss to follow-up",
                           ylab="Overall survival (%)",
                           xlab="Time after randomisation (months)",
                           size=0.6,
                           conf.int = F,
                           censor=T,
                           #censor.shape="|",
                           censor.size=3,
                           ncensor.plot=F,
                           legend.title="",
                           legend.labs= c("Crizotinib","Brigatinib"),
                           xlim=c(0,48),
                           ylim= c(0,100),
                           break.time.by=6,
                           ggtheme = theme_classic2(base_size = 14, base_family = "x"),
                           font.family="x",    # size of base 
                           risk.table = F,     #"nrisk_cumevents",
                           fun="pct",          # plot cumulative incidence,
                           surve.scale='percent',
                           cumevents = F,
                           risk.table.height=0.13,
                           risk.table.y.text.col=T,
                           risk.table.y.text=F,
                           fontsize=4,          # data size in table
                           font.title=9,        # size of table title
                           legend=c(0.15,0.65), # position of legend
                           palette = c("#00539CFF","#F95700FF"),
                           tables.theme = clean_theme())

# plot.margin = c(top, right, bottom, left)
survplot_ipcw$plot<- survplot_ipcw$plot +
  theme(plot.margin = unit(c(10,20,10,30),"points"))

#plot.margin = c(top, right, bottom, left)
# survplot_ipcw$table<- survplot_ipcw$table +
#   theme(
#     plot.title = element_text(size=12,color="black", hjust=-0.049),
#     plot.margin = unit(c(2,20,0,30),"points"))

# add text to plot
survplot_ipcw$plot<- survplot_ipcw$plot +
  ggplot2::annotate(
    "text",
    x=Inf, y=Inf,
    vjust=3, hjust=1.2,
    label="cHR 0.43 (95% CI 0.10,1.20)\n RR 0.55 (95% CI 0.35,1.15)",
    # for spec 4x4: "cHR 0.70 (95% CI 0.42,1.20)\n RR 0.77 (95% CI 0.52,1.16)"
    # for spec 4x7: "cHR 0.43 (95% CI 0.10,1.20)\n RR 0.55 (95% CI 0.35,1.15)"
    size=4)

survplot_ipcw # Save as pdf: 6x8
#
#
#
# Parametric plot IPCW 4x4 -----------------------------------------------------

windowsFonts(x=windowsFont("Arial"))


# Numerator control for LTFU
nmodel_lofu_0<- glm(censoringtd_new ~ time + time2,
                    data=df_ipcw_pp[df_ipcw_pp$plannedtrt==0,], family =binomial())

# Numerator exp for LTFU
nmodel_lofu_1<- glm(censoringtd_new ~ time + time2, 
                    data=df_ipcw_pp[df_ipcw_pp$plannedtrt==1,], family =binomial())

# Predict
df_ipcw_pp$pnumerator1_0<- predict(nmodel_lofu_0, newdata=df_ipcw_pp, type='response')
df_ipcw_pp$pnumerator1_1<- predict(nmodel_lofu_1, newdata=df_ipcw_pp, type='response')

# Denominator control for LTFU
dmodel_lofu_0<- glm(
  censoringtd_new ~ time + SMKHISGR1 + STRATRAN + ecogtdGR1
  + AGE + MICNSFL + tltd_wins + progtd + trttd + LIASE + DIAGINITGR3
  + time2
  + AGE2,
  data=df_ipcw_pp[df_ipcw_pp$plannedtrt==0,],
  family =binomial())

# Denominator exp for LTFU
dmodel_lofu_1<- glm(
  censoringtd_new ~ time + AGE + SEX + LIASE + STRATRAN + ECOGGR1 + ecogtdGR1 
  + tltd_wins + icprogtd + progtd + RACEGR1 + SMKHISGR1 + MICNSFL 
  + DIAGINITGR3 + PRRADYN + time2 + AGE2,
  data=df_ipcw_pp[df_ipcw_pp$plannedtrt==1,],
  family =binomial())

# Predict
df_ipcw_pp$pdenominator1_0<- predict(dmodel_lofu_0, newdata=df_ipcw_pp, type='response')
df_ipcw_pp$pdenominator1_1<- predict(dmodel_lofu_1, newdata=df_ipcw_pp, type='response')


# Weight Calculation

# Order the data by "id" and "time"
df_ipcw_pp<- df_ipcw_pp[order(df_ipcw_pp$id,df_ipcw_pp$time),]

# Calculate num1 and den1 
df_ipcw_pp<- df_ipcw_pp%>%dplyr::mutate(
  num1= ifelse(plannedtrt==1,
               (censoringtd_new*pnumerator1_1 + (1-censoringtd_new)*(1-pnumerator1_1)),
               (censoringtd_new*pnumerator1_0 + (1-censoringtd_new)* (1-pnumerator1_0))),
  den1=ifelse(plannedtrt==1,
              (censoringtd_new*pdenominator1_1 + (1-censoringtd_new)* (1-pdenominator1_1)),
              (censoringtd_new*pdenominator1_0 + (1-censoringtd_new)* (1-pdenominator1_0))),
  num1= ifelse(time==0,1,num1),
  den1= ifelse(time==0,1,den1)
) %>%
  dplyr::group_by(id) %>%
  dplyr::mutate(
    n1= cumprod(num1),
    d1= cumprod(den1)
  )%>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    stabwt1= n1/d1, # stabilized weights
    wt1=1/d1        # unstabilized weights 
  )


### Numerator control for XO
nmodel_xotd_0<- glm( xotd ~ time, data=df_ipcw_pp[complete.cases(df_ipcw_pp$xotd) & df_ipcw_pp$plannedtrt==0,], family =binomial()) # Predict P for control arm

# Predict
df_ipcw_pp$pnumerator2_0<- predict(nmodel_xotd_0, newdata=df_ipcw_pp, type='response') #Set Numerator for Experimental =1 by setting P to 0
df_ipcw_pp$pnumerator2_1<- 0


### Denominator control for XO
dmodel_xotd_0<- glm(
  xotd ~ time
  + SMKHISGR1 + ecogtdGR1 + AGE + tltd_wins + progtime
  + STRATRAN +  LIASE + DIAGINITGR3 + MICNSFL
  + progtime2,
  data=df_ipcw_pp[complete.cases(df_ipcw_pp$xotd) & df_ipcw_pp$plannedtrt==0 & df_ipcw_pp$progtd==1,],
  family =binomial())

# Predict
df_ipcw_pp$pdenominator2_0<- predict(dmodel_xotd_0, newdata=df_ipcw_pp, type='response') # Set Denominator for Control non-progressors to 1 by setting P to 0
df_ipcw_pp$pdenominator2_0[df_ipcw_pp$plannedtrt==0 & df_ipcw_pp$progtd==0]=0 # Set Denominator for Experimental to 1 by setting P to 0
df_ipcw_pp$pdenominator2_1<- 0



# Weight Calculation

df_ipcw_pp<- df_ipcw_pp[order(df_ipcw_pp$id,df_ipcw_pp$time),] # Contribution from xotd(t)=0 is 1-P # Contribution from xotd(t)=1 is P
df_ipcw_pp<- df_ipcw_pp%>%
  dplyr::mutate(num2= ifelse(plannedtrt==1,
                             (xotd*pnumerator2_1 + (1-xotd)*(1-pnumerator2_1)),
                             (xotd*pnumerator2_0 + (1-xotd)* (1-pnumerator2_0))),        
                den2=ifelse(plannedtrt==1,
                            (xotd*pdenominator2_1 + (1-xotd)* (1-pdenominator2_1)),
                            (xotd*pdenominator2_0 + (1-xotd)* (1-pdenominator2_0))),
                num2= ifelse(time==0,1,num2),
                den2= ifelse(time==0,1,den2)
  ) %>%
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

dd_outcome<- df_ipcw_pp[df_ipcw_pp$xotd==0 & df_ipcw_pp$censoringtd_new==0,]
                        
# Pooled logistic regression
xo_lofu_glm<- glm(deathtd ~ time + time2 + factor(plannedtrt),
                  data= dd_outcome, weights= stabwt1*stabwt2, family =quasibinomial())

dd_outcome$prob<- 1-predict(xo_lofu_glm, newdata=dd_outcome, type="response")
dd_outcome_1<- dd_outcome%>%
  dplyr::arrange(id,time)%>%
  dplyr::group_by(id)%>%
  dplyr::mutate(
    surv=cumprod(prob))
dd_outcome_1<- dd_outcome_1[,c('surv','plannedtrt','time')]
results<- dd_outcome_1%>%
  dplyr::group_by(time, plannedtrt)%>%
  dplyr::summarize(mean_survival=mean(surv))
results<- results%>%
  dplyr::ungroup()%>%
  dplyr:: mutate(
    time=time+1
  )
results<- dplyr::bind_rows(c(time=0,plannedtrt=0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results )
results$plannedtrtf<- factor(results$plannedtrt,labels=c("Crizotinib","Brigatinib"))

results_plot<- results
results_plot$mean_survival<- results_plot$mean_survival*100
results_plot<- na.omit(results_plot)

ggplot2<- ggplot(
  results_plot,aes(x=time,y=mean_survival))+
  geom_line(aes(colour=plannedtrtf))+
  geom_point(aes(colour=plannedtrtf))+
  xlab("Months")+
  scale_x_continuous(limits=c(0,48),breaks=seq(0,48,6))+
  ylab("Overall Survival (%)")+
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100, by=25))+
  #ggtitle("IPCW: Standardized Survival Curve Weighted for Baseline and\n Time Varying Confounders")+
  labs(colour="Treatment")+
  theme_bw()+
  theme(legend.position = c(0.2,0.6),
        panel.border = element_blank(),
        legend.background = element_rect(fill="transparent"),
        #legend.key= element_rect(fill="transparent"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color="black"))+
  scale_color_manual(values=c("#00539CFF","#F95700FF"))
ggplot2

ggplot2+theme(axis.text = element_text(size=15),
              axis.title = element_text(size=15),
              #title=element_text(size=10),
              #legend.title=element_text(size=14),
              legend.text=element_text(size=10))

# add text to plot
ggplot2 + annotate("text", x=36,y=85, label="cHR 0.70 (95% CI 0.42,1.20)\n RR 0.77 (95% CI 0.52,1.16)", size=unit(4,"pt"))



