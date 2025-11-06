# Author: Amani Tawil
# Date: December 2023
# Trial: Takeda Trial_AP26113-13-301
# Methods: G-formula
# References: McGrath 2022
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

# Load datasets---------------------------

options("install.lock"=FALSE)
load("df_ipcw_pp.Rda")
load("baseline2.Rda")

# Prevent scientific notation

options(scipen=999)

# Set k (for time) to 48 months

k<- 48
#
#
#
#---------------------------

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

# Section VI: G-Formula with 500 bootstrap samples (no DIAGINIT, no LIASE in exp) ----------------------

# Remove variables with NA except Y
df_gformula <- subset(df_ipcw_pp, select= -c(xotd, lofutd))# xotd either remove here or in data set preparation
#
#
#
# Model Selection in control arm --------------------
final.gformula_control<- subset(df_gformula, df_gformula$plannedtrt==0)
final.gformula_control<- as.data.table(final.gformula_control)
head(final.gformula_control)
table(final.gformula_exp$deathtd)
#
#
# tltd
m1_tltd<- lm(
  tltd_wins ~  time 
  + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + MICNSFL # + LIASE + DIAGINITGR3 
  + PRRADYN + STRATRAN  
  + ecogtdGR1 + icprogtd + progtd + trttd,
  data=final.gformula_control)
summary(m1_tltd) 
# keep < 0.2: time + I(time^2) + AGE  + SEX + RACEGR1 + ECOGGR1 + MICNSFL 
#           + PRRADYN + STRATRAN + ecogtdGR1 + icprogtd + progtd + trttd
#
#
#
# Death in control:
m1_deathtd <- glm(
  deathtd ~ time + I(time^2) 
  + AGE + I(AGE^2)+ SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL
  + PRRADYN + STRATRAN  
  + ecogtdGR1 + icprogtd + progtime + progtime2 + trttd + tltd_wins + tltd_wins2,
  data= final.gformula_control[final.gformula_control$progtd==1,],
  family = binomial())  
summary(m1_deathtd) #<0.2
# keep < 0.2: time + I(time^2)  + AGE + I(AGE^2) + SMKHISGR1 + STRATRAN 
#             + ecogtdGR1 + progtime + trttd 
#
#
#
# Censoring
m1_censoring <- glm(
  censoringtd_new ~ time + I(time^2) +
    AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + MICNSFL+ 
    PRRADYN + STRATRAN  +
    ecogtdGR1 + icprogtd + progtd + trttd + tltd_wins + tltd_wins2,
  data= final.gformula_control,
  family = binomial())  
summary(m1_censoring)
# keep < 0.2: time + I(time^2) + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 
#            + SMKHISGR1 +  PRRADYN + STRATRAN + ecogtdGR1 + icprogtd +  progtd + tltd_wins 
#
#
#
# ecogtd
m1_ecogtd <- glm(
  ecogtdGR1 ~ time 
  + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL
  + PRRADYN + STRATRAN  
  + icprogtd + progtd + trttd + tltd_wins + tltd_wins2 , 
  data= final.gformula_control,
  family = binomial())  
summary(m1_ecogtd)# <0.2
# keep < 0.2: time + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + MICNSFL 
#           + PRRADYN + STRATRAN + icprogtd + progtd + trttd + tltd_wins + tltd_wins2 
#
#
#
# Treatment
# Because trt absorbing
df_trt<- final.gformula_control%>%
  group_by(id)%>%
  mutate(first_trt= min(which(trttd==1),default=n()+1))%>%
  filter(row_number()<= first_trt)
table(df_trt$trttd)# 65

m1_trttd <- glm(
  trttd ~ time + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + MICNSFL
  + PRRADYN + STRATRAN 
  + ecogtdGR1 + icprogtd + progtime + progtime2 + tltd_wins + tltd_wins2 , 
  data= df_trt[df_trt$progtd==1,],
  family = binomial())
summary(m1_trttd)
# keep < 0.2: time + AGE + I(AGE^2) + RACEGR1 + STRATRAN + icprogtd  + progtime + progtime2 
#
#
#
#
## Because icprogtd absorbing
df_icprog<- final.gformula_control%>%
  group_by(id)%>%
  mutate(first_icprog= min(which(icprogtd==1),default=n()+1))%>%
  filter(row_number()<= first_icprog)

m1_icprogtd <- glm(
  icprogtd ~ time + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL
  + PRRADYN + STRATRAN  
  + ecogtdGR1 + progtd + trttd + tltd_wins + tltd_wins2 , 
  data= df_icprog,
  family = binomial())  
summary(m1_icprogtd) 
# keep < 0.2: time + AGE + RACEGR1 + PRRADYN + STRATRAN + progtd + trttd + tltd_wins + tltd_wins2 
#
#
#
#
# Because progtd absorbing
df_prog<- final.gformula_control%>%
  group_by(id)%>%
  mutate(first_prog= min(which(progtd==1),default=n()+1))%>%
  filter(row_number()<= first_prog)
#
m1_progtd <- glm(
  progtd ~ time + I(time^2) 
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + MICNSFL
  + PRRADYN + STRATRAN 
  + ecogtdGR1 + icprogtd + tltd_wins + tltd_wins2,
  data= df_prog,
  family = binomial())  
summary(m1_progtd)
#
# keep < 0.2: time + I(time^2) + RACEGR1 + ECOGGR1 + SMKHISGR1 + icprogtd + tltd_wins + tltd_wins2 
#
#
#
#
#
# Model Selection for Exp arm-------

final.gformula_exp<- subset(df_gformula, df_gformula$plannedtrt==1)
final.gformula_exp<- as.data.table(final.gformula_exp)
head(final.gformula_exp)
#
#
#
#
# tltd
m1_tltd<- lm(
  tltd_wins ~  time 
  + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL
  + PRRADYN + STRATRAN 
  + ecogtdGR1 + icprogtd + progtd,
  data=final.gformula_exp)
summary(m1_tltd)
# keep < 0.2: time + I(time^2) + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1
#            + STRATRAN + ecogtdGR1 + icprogtd + progtd
#
#
#
m1_deathtd <- glm(
  deathtd ~ time + I(time^2)
  + AGE + I(AGE^2)+ SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL 
  + PRRADYN + STRATRAN  
  + ecogtdGR1 + icprogtd + progtime  + progtime2 + tltd_wins + tltd_wins2,
  data= final.gformula_exp[final.gformula_exp$progtd==1,],
  family = binomial())
summary(m1_deathtd)
# keep < 0.2: time + SEX + MICNSFL + STRATRAN + ecogtdGR1 + icprogtd + progtime
#
#
#
# Censoring
m1_censoring <- glm(
  censoringtd_new ~ time + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL
  + PRRADYN + STRATRAN
  + ecogtdGR1 + icprogtd +  progtd + tltd_wins + tltd_wins2,
  data= final.gformula_exp,
  family = binomial())  
summary(m1_censoring)
# keep < 0.2: time + I(time^2) + ECOGGR1 + SMKHISGR1 + ecogtdGR1 + icprogtd + progtd
#
#
#
#
#
# ecogtd
m1_ecogtd <- glm(
  ecogtdGR1 ~ time + I(time^2)
  + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL
  + PRRADYN + STRATRAN 
  + icprogtd + progtd + tltd_wins + tltd_wins2, 
  data= final.gformula_exp,
  family = binomial())  
summary(m1_ecogtd)
# keep < 0.2: time + I(time^2) + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  
#            + MICNSFL + PRRADYN + STRATRAN + icprogtd  + tltd_wins + tltd_wins2 
#
#
#
#
## Because icprogtd absorbing
df_icprog<- final.gformula_exp%>%
  group_by(id)%>%
  mutate(first_icprog= min(which(icprogtd==1),default=n()+1))%>%
  filter(row_number()<= first_icprog)

m1_icprogtd <- glm(
  icprogtd ~ time + I(time^2) 
  + AGE + I(AGE^2)  + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1  + MICNSFL 
  + PRRADYN + STRATRAN  
  + ecogtdGR1 + progtd + tltd_wins + tltd_wins2, 
  data= df_icprog,
  family = binomial())  
summary(m1_icprogtd)
# keep < 0.2:  time + I(time^2)  + ECOGGR1 + STRATRAN + progtd + tltd_wins + tltd_wins2
#
#
#
#
# Because progtd absorbing
df_prog<- final.gformula_exp%>%
  group_by(id)%>%
  mutate(first_prog= min(which(progtd==1),default=n()+1))%>%
  filter(row_number()<= first_prog)
table(df_prog$progtd)
#
m1_progtd <- glm(
  progtd ~ time + I(time^2)  
  + AGE + I(AGE^2)  + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + MICNSFL
  + PRRADYN + STRATRAN  
  + ecogtdGR1 + icprogtd + tltd_wins +tltd_wins2,
  data= df_prog,
  family = binomial())  
summary(m1_progtd)
# keep < 0.2: time + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + STRATRAN + icprogtd + tltd_wins
#
#
#
# Analysis-----------------
#
#
#
# Specification 1: Apply gformula in Control and Exp arm full model -----------------
#
#
#
# Specification 1: Apply gformula in control
final.gformula_control<- subset(df_gformula, df_gformula$plannedtrt==0)
final.gformula_control<- as.data.table(final.gformula_control)
#
# Custom history
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_control
class(obs_data)
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','absorbing')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
covparams= list(covmodels= c(
  progtd ~ time + I(time^2) + RACEGR1 + ECOGGR1 + SMKHISGR1 + lag1_icprogtd + lag1_tltd_wins, 
  
  ecogtdGR1 ~ time + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1+
    MICNSFL + PRRADYN + STRATRAN  + lag1_tltd_wins  + lag1_icprogtd + lag1_progtd + progtd + lag1_trttd,
  
  icprogtd ~ time + AGE + RACEGR1 + PRRADYN + STRATRAN + lag1_progtd + progtd + lag1_tltd_wins + lag1_trttd,
  
  tltd_wins ~  time + I(time^2) + AGE  + SEX + RACEGR1 + ECOGGR1 + MICNSFL + PRRADYN + STRATRAN +
    lag1_ecogtdGR1 +lag1_icprogtd +lag1_progtd +ecogtdGR1 + progtd + icprogtd + lag1_trttd,
  
  trttd ~  time + AGE + I(AGE^2) + RACEGR1 + STRATRAN  + lag1_icprogtd + icprogtd +  progtime + I(progtime^2))) 

ymodel <- deathtd ~ time + I(time^2) + AGE + I(AGE^2) + SMKHISGR1  + STRATRAN  + lag1_ecogtdGR1 +
  ecogtdGR1  + lag1_trttd + trttd + progtime

censor_model<- censoringtd_new ~ time + I(time^2) + AGE +  I(AGE^2)+ SEX + RACEGR1+
  ECOGGR1 + SMKHISGR1  + PRRADYN + STRATRAN  + lag1_icprogtd + icprogtd +
  lag1_tltd_wins + tltd_wins + lag1_progtd + progtd + ecogtdGR1 + lag1_ecogtdGR1 +
  lag1_trttd + trttd # + progtime (not possible, because of NA)

intvars= list('trttd')
interventions <- list(list(c(static, rep(0,time_points))))
int_descript <- c('Never treat')
nsimul <- 1000 #10000
nsamples<- 500 # 500   #1000:RR
ncores <- parallel::detectCores()-1

gform_1 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, covparams = covparams,
                    ymodel = ymodel, intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,histories = histories,
                    histvars = histvars,
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    boot_diag = TRUE,
                    model_fits = TRUE,
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),
                    restrictions = list(c('trttd','progtd==1',simple_restriction,0)),
                    yrestrictions = list(c('progtd==1',0)),
                    sim_data_b = F)
print(gform_1)
#
#
#
# Inspect simulated data

# Set sim_data_b = T with 0 samples and sim_data_b = F with nsamples >0
sim_nc<- gform_1$sim_data$'Natural course'
table(sim_nc$progtd, sim_nc$trttd)
table(sim_nc$progtd, sim_nc$Y)
table(sim_nc$progtd, sim_nc$now.progtd,useNA = "always")
sim_nt<- gform_1$sim_data$`Never treat`
table(sim_nt$progtd, sim_nt$trttd)
table(sim_nt$progtd, sim_nt$Y)
#
#
# Fit (remove > 0.1 for spec 2)
summary(gform_1$fits[["deathtd"]])  # remove: lag1_ecogtdGR1, ecogtdGR1
summary(gform_1$fits[["progtd"]])   # remove: I(time^2), SMKHISGR1       
summary(gform_1$fits[["icprogtd"]]) # remove: lag1_tltd_wins,lag1_trttd
summary(gform_1$fits[["ecogtdGR1"]])# remove: SEX, progtd
summary(gform_1$fits[["tltd_wins"]])# remove: lag1_ecogtdGR1 + lag1_icprogtd +lag1_progtd + ecogtdGR1 + icprogtd
summary(gform_1$fits[["trttd"]])    # remove: icprogtd
summary(gform_1$fits[["censoringtd_new"]])
# remove:lag1_icprogtd + icprogtd +
#        lag1_tltd_wins + tltd_wins + lag1_progtd + ecogtdGR1 + lag1_ecogtdGR1 +
#        lag1_trttd + trttd (do not remove trttd)
#
#
#
# Specification 1: Apply gformula in Exp arm
final.gformula_exp<- subset(df_gformula, df_gformula$plannedtrt==1)
final.gformula_exp<- as.data.table(final.gformula_exp)
#
# Custom history
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_exp
class(obs_data)
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','binary')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
covparams= list(covmodels= c(progtd ~ time + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + STRATRAN +
                               lag1_icprogtd + lag1_tltd_wins,
                             
                             ecogtdGR1 ~ time + I(time^2) + AGE + I(AGE^2) +SEX + RACEGR1 + ECOGGR1 +SMKHISGR1+
                               MICNSFL + PRRADYN + STRATRAN  +
                               lag1_tltd_wins + lag1_icprogtd , 

                             icprogtd ~ time + I(time^2) + ECOGGR1 + STRATRAN  + progtd +
                               lag1_progtd + lag1_tltd_wins ,
                             
                             tltd_wins ~ time + I(time^2) + AGE +  I(AGE^2) + SEX 
                             + RACEGR1 + ECOGGR1 + STRATRAN + ecogtdGR1 + progtd + lag1_ecogtdGR1 +
                               lag1_progtd + lag1_icprogtd + icprogtd,

                             trttd ~ 1)) 

ymodel <- deathtd ~  time  + SEX + MICNSFL + STRATRAN + ecogtdGR1 +
  icprogtd  +lag1_ecogtdGR1 + lag1_icprogtd + progtime


censor_model<- censoringtd_new ~ time + I(time^2)+ ECOGGR1 + SMKHISGR1 +
  ecogtdGR1 + icprogtd  + progtd + lag1_ecogtdGR1 + lag1_icprogtd + lag1_progtd

intvars= list('trttd')
interventions <- list(list(c(static, rep(1,time_points))))
int_descript <- c('Always treat')
nsimul <- 1000 #10000
nsamples<- 500 # 500 # 1000
ncores <- parallel::detectCores()-1
gform_2 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, 
                    covparams = covparams,
                    ymodel = ymodel,
                    intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,
                    histories = histories,
                    histvars = histvars,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),                    
                    yrestrictions = list(c('progtd==1',0)),
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,#
                    boot_diag = TRUE,
                    model_fits = TRUE)
gform_2
#
#
# remove > 0.1
summary(gform_2$fits[["deathtd"]])  # remove:  ecogtdGR1, lag1_ecogtdGR1
summary(gform_2$fits[["progtd"]])   # remove: sex
summary(gform_2$fits[["icprogtd"]]) # remove: time2 + lag1_tltd_wins
summary(gform_2$fits[["ecogtdGR1"]])# remove: nothing
summary(gform_2$fits[["trttd"]])    # remove: nothing
summary(gform_2$fits[["censoringtd_new"]]) # remove: ecogtdGR1, icprogtd, lag1_icprogtd, lag1_progtd
summary(gform_2$fits[["tltd_wins"]])  # remove: ecogtdGR1, lag1_ecogtdGR1, lag1_progtd, lag1_icprogtd, icprogtd 
#
#
#
#### Specification 1: RR and cHR---------

RR1 <-   0.406387/0.5607079 
round(RR1,2) # 0.72

cHR1<- log(1-0.406387)/log(1-0.5607079)
round(cHR1,2) # 0.63

#
#
# Bootstrap CI

bs_1<-gform_1$bootests
est_1<-bs_1[bs_1$t0==47,c(2,3)]
est_1
summary(est_1$`Never treat`)

bs_2<-gform_2$bootests
est_2<-bs_2[bs_2$t0==47,c(2,3)]
est_2
summary(est_2$`Always treat`) # 1 NA


rr_est<-as.numeric(est_2[[1]]/est_1[[1]])
rr_est

chr_est<- as.numeric(log(1-est_2[[1]])/log(1-est_1[[1]]))
chr_est

quantile(rr_est,c(0.025,0.5,0.95), na.rm=T) # 0.5019684 0.7150728 0.9803106
quantile(chr_est,c(0.025,0.5,0.95), na.rm=T)# 0.3834047 0.6254670 0.9727764 

mean(rr_est)  # 0.72
mean(chr_est) # 0.64
#
#
# 
# Specification 2: Apply gformula in Control and Exp arm with Restricted models-------
#
#
# Specification 2: Apply gformula in Control with restricted models
final.gformula_control<- subset(df_gformula, df_gformula$plannedtrt==0)
final.gformula_control<- as.data.table(final.gformula_control)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_control
summary(obs_data)
table(final.gformula_control$PRRADYN)
class(obs_data)
#
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','absorbing')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
#
covparams= list(covmodels= c(
  progtd ~ time  + RACEGR1 + ECOGGR1  + lag1_icprogtd + lag1_tltd_wins, 
  
  ecogtdGR1 ~ time + AGE + I(AGE^2) + RACEGR1 + ECOGGR1 + SMKHISGR1+
    MICNSFL + PRRADYN + STRATRAN  + lag1_tltd_wins  + lag1_icprogtd + lag1_progtd + lag1_trttd,
  
  icprogtd ~ time + AGE + RACEGR1 + PRRADYN + STRATRAN + lag1_progtd + progtd,
  
  tltd_wins ~  time + I(time^2) + AGE  + SEX + RACEGR1 + ECOGGR1 + MICNSFL + PRRADYN + STRATRAN +
    progtd  + lag1_trttd,
  
  trttd ~  time + AGE + I(AGE^2) + RACEGR1 + STRATRAN  + lag1_icprogtd +  progtime + I(progtime^2))) 

ymodel <- deathtd ~ time + I(time^2) + AGE + I(AGE^2) + SMKHISGR1  + STRATRAN +
  lag1_trttd + trttd + progtime

censor_model<- censoringtd_new ~ time + I(time^2) + AGE +  I(AGE^2)+ SEX + RACEGR1+
  ECOGGR1 + SMKHISGR1  + PRRADYN + STRATRAN + progtd+ lag1_trttd + trttd

intvars= list('trttd')
interventions <- list(list(c(static, rep(0,time_points))))
int_descript <- c('Never treat')
nsimul <- 1000 #10000
nsamples<- 500 #500   # 1000:RR
ncores <- parallel::detectCores()-1
gform_3 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, covparams = covparams,
                    ymodel = ymodel, intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,histories = histories,
                    histvars = histvars,
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,# 20
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    boot_diag = TRUE,
                    model_fits = TRUE,
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),
                    restrictions = list(c('trttd','progtd==1',simple_restriction,0)),
                    yrestrictions = list(c('progtd==1',0)),
                    sim_data_b = F)
print(gform_3)
#
#
# Fit: remove > 0.05
summary(gform_3$fits[["deathtd"]])  # remove: I(time^2) + SMKHIS
summary(gform_3$fits[["progtd"]])   # remove: nothing
summary(gform_3$fits[["icprogtd"]]) # remove: RACEGR1
summary(gform_3$fits[["ecogtdGR1"]])# remove: nothing
summary(gform_3$fits[["tltd_wins"]])# remove: nothing
summary(gform_3$fits[["trttd"]])    # remove: AGE, I(AGE^2), I(progtime^2)
summary(gform_3$fits[["censoringtd_new"]]) # remove: STRATRAN
#
#
#
# Specification 2: Apply gformula in Exp arm with restricted models
final.gformula_exp<- subset(df_gformula, df_gformula$plannedtrt==1)
final.gformula_exp<- as.data.table(final.gformula_exp)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_exp
class(obs_data)
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','binary')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
covparams= list(covmodels= c(progtd ~ time  + RACEGR1 + ECOGGR1 + SMKHISGR1 + STRATRAN +
                               lag1_icprogtd + lag1_tltd_wins,
                             
                             ecogtdGR1 ~ time + I(time^2) + AGE + I(AGE^2) +SEX + RACEGR1 + ECOGGR1 +SMKHISGR1+
                               MICNSFL + PRRADYN + STRATRAN  +
                               lag1_tltd_wins + lag1_icprogtd , 
                             
                             icprogtd ~ time  + ECOGGR1 + STRATRAN  + progtd +
                               lag1_progtd ,
                             
                             tltd_wins ~ time + I(time^2) + AGE +  I(AGE^2) + SEX 
                             + RACEGR1 + ECOGGR1 + STRATRAN + progtd ,
                             
                             trttd ~ 1)) 

ymodel <- deathtd ~  time  + SEX + MICNSFL + STRATRAN  +
  icprogtd   + lag1_icprogtd + progtime


censor_model<- censoringtd_new ~ time + I(time^2)+ ECOGGR1 + SMKHISGR1 + progtd + lag1_ecogtdGR1

intvars= list('trttd')
interventions <- list(list(c(static, rep(1,time_points))))
int_descript <- c('Always treat')
nsimul <- 1000 #10000
nsamples<- 500 # 1000
ncores <- parallel::detectCores()-1
gform_4 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, 
                    covparams = covparams,
                    ymodel = ymodel,
                    intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,
                    histories = histories,
                    histvars = histvars,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),                    
                    yrestrictions = list(c('progtd==1',0)),
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,#
                    boot_diag = TRUE,
                    model_fits = TRUE)
gform_4 
#
# Fit: remove > 0.05
summary(gform_4$fits[["deathtd"]])  # remove: SEX, MICNSFL, STRATRAN, progtime (do not remove)
summary(gform_4$fits[["progtd"]])   # remove: SMKHISGR
summary(gform_4$fits[["icprogtd"]]) # remove: nothing
summary(gform_4$fits[["ecogtdGR1"]])# remove: time2 + lag1_tltd_wins
summary(gform_4$fits[["trttd"]])    # remove:
summary(gform_4$fits[["censoringtd_new"]]) # remove: nothing
# 
#
#
#
#### Specification 2: RR and cHR-------------
RR2 <-  0.3946886  /0.5589157      
round(RR2,2) # 0.71


cHR2 <-  log(1-0.3946886 )/log(1-0.5589157)
round(cHR2,2) # 0.61


#Bootstrap CI
#
bs_1<-gform_3$bootests
#dim(bs_1)
#head(bs_1)
#tail(bs_1)
#plot(bs_1[,2])
est_1<-bs_1[bs_1$t0==47,c(2,3)]
est_1
summary(est_1$`Never treat`)

#head(est_1)
#dim(est_1)


bs_2<-gform_4$bootests
#dim(bs_2)
#head(bs_2)
est_2<-bs_2[bs_2$t0==47,c(2,3)]
est_2
summary(est_2$`Always treat`)

#dim(est_2)
rr_est<-as.numeric(est_2[[1]]/est_1[[1]])
rr_est
chr_est<- as.numeric(log(1-est_2[[1]])/log(1-est_1[[1]]))
chr_est
#
quantile(rr_est,c(0.025,0.5,0.95),na.rm = T)
quantile(chr_est,c(0.025,0.5,0.95),na.rm = T)
#
mean(rr_est)
mean(chr_est)

# Specification 3: Apply gformula in Control and Exp arm with further Restricted models-------
#
#
#
# Specification 3: Apply gformula in Control with further Restricted models
final.gformula_control<- subset(df_gformula, df_gformula$plannedtrt==0)
final.gformula_control<- as.data.table(final.gformula_control)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_control
summary(obs_data)
table(final.gformula_control$PRRADYN)
class(obs_data)
#
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','absorbing')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
#
covparams= list(covmodels= c(
  progtd ~ time  + RACEGR1 + ECOGGR1  + lag1_icprogtd + lag1_tltd_wins, 
  
  ecogtdGR1 ~ time + AGE + I(AGE^2) + RACEGR1 + ECOGGR1 + SMKHISGR1+
    MICNSFL + PRRADYN + STRATRAN  + lag1_tltd_wins  + lag1_icprogtd + lag1_progtd + lag1_trttd,
  
  icprogtd ~ time + AGE  + PRRADYN + STRATRAN + lag1_progtd + progtd,
  
  tltd_wins ~  time + I(time^2) + AGE  + SEX + RACEGR1 + ECOGGR1 + MICNSFL + PRRADYN + STRATRAN +
    progtd  + lag1_trttd,
  
  trttd ~  time + RACEGR1 + STRATRAN  + lag1_icprogtd +  progtime)) 

ymodel <- deathtd ~ time  + AGE + I(AGE^2)  + STRATRAN +
  lag1_trttd + trttd + progtime

censor_model<- censoringtd_new ~ time + I(time^2) + AGE +  I(AGE^2)+ SEX + RACEGR1+ECOGGR1 +
  SMKHISGR1  + PRRADYN + progtd + lag1_trttd + trttd

intvars= list('trttd')
interventions <- list(list(c(static, rep(0,time_points))))
int_descript <- c('Never treat')
nsimul <- 1000 #10000
nsamples<- 500   # 1000:RR
ncores <- parallel::detectCores()-1
gform_5 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, covparams = covparams,
                    ymodel = ymodel, intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,histories = histories,
                    histvars = histvars,
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,# 20
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    boot_diag = TRUE,
                    model_fits = TRUE,
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),
                    restrictions = list(c('trttd','progtd==1',simple_restriction,0)),
                    yrestrictions = list(c('progtd==1',0)),
                    sim_data_b = F)
print(gform_5)
#
#
#
# Specification 3: Apply gformula in Exp arm with further restricted models
final.gformula_exp<- subset(df_gformula, df_gformula$plannedtrt==1)
final.gformula_exp<- as.data.table(final.gformula_exp)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_exp
class(obs_data)
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','binary')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
covparams= list(covmodels= c(progtd ~ time  + RACEGR1 + ECOGGR1 + STRATRAN +
                               lag1_icprogtd + lag1_tltd_wins,
                             
                            ecogtdGR1 ~ time + AGE + I(AGE^2) +SEX + RACEGR1 + ECOGGR1 +SMKHISGR1+
                               MICNSFL + PRRADYN + STRATRAN + lag1_icprogtd , 
                             
                             icprogtd ~ time  + ECOGGR1 + STRATRAN  + progtd +
                               lag1_progtd ,
                             
                             tltd_wins ~ time + I(time^2) + AGE +  I(AGE^2) + SEX 
                             + RACEGR1 + ECOGGR1 + STRATRAN +  + progtd ,
                             
                             trttd ~ 1)) 
ymodel <- deathtd ~  time   + icprogtd   + lag1_icprogtd + progtime
censor_model<- censoringtd_new ~ time + I(time^2)+ ECOGGR1 + SMKHISGR1 + progtd + lag1_ecogtdGR1

intvars= list('trttd')
interventions <- list(list(c(static, rep(1,time_points))))
int_descript <- c('Always treat')
nsimul <- 1000 #10000
nsamples<- 500 # 1000
ncores <- parallel::detectCores()-1
gform_6 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, 
                    covparams = covparams,
                    ymodel = ymodel,
                    intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,
                    histories = histories,
                    histvars = histvars,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),               
                    yrestrictions = list(c('progtd==1',0)),
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,#
                    boot_diag = TRUE,
                    model_fits = TRUE)
gform_6 
# 
#
#
#### Specification 3: RR and cHR-------------
RR3 <-  0.3934181 /0.5216655         
round(RR3,2) # 0.75

cHR3 <- log(1-0.3934181 )/log(1-0.5216655 )
round(cHR3,2) # 0.68



#Bootstrap CI
#
bs_1<-gform_5$bootests
est_1<-bs_1[bs_1$t0==47,c(2,3)]
est_1
summary(est_1$`Never treat`)


bs_2<-gform_6$bootests
est_2<-bs_2[bs_2$t0==47,c(2,3)]
est_2
summary(est_2$`Always treat`)

rr_est<-as.numeric(est_2[[1]]/est_1[[1]])
rr_est

chr_est<- as.numeric(log(1-est_2[[1]])/log(1-est_1[[1]]))
chr_est

quantile(rr_est,c(0.025,0.5,0.95), na.rm = T)
quantile(chr_est,c(0.025,0.5,0.95), na.rm = T)
#
mean(rr_est)
mean(chr_est)
#
#
#
# Specification 4: sensitivity with ecogtd012----------------------
#
#
#
# Specification 4: sensitivity with ecogtd012 in control
final.gformula_control<- subset(df_gformula, df_gformula$plannedtrt==0)
final.gformula_control<- as.data.table(final.gformula_control)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_control
#
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR2','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','categorical','absorbing','normal','absorbing')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR2','icprogtd','tltd_wins','trttd'),c('progtd'))

covparams= list(covmodels= c(
  progtd ~ time + I(time^2) + RACEGR1 + ECOGGR1 + SMKHISGR1 + lag1_icprogtd + lag1_tltd_wins, 
  
  ecogtdGR2 ~ time + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1+
    MICNSFL + PRRADYN + STRATRAN  + lag1_tltd_wins  + lag1_icprogtd + lag1_progtd + progtd + lag1_trttd,
  
  icprogtd ~ time + AGE + RACEGR1 + PRRADYN + STRATRAN + lag1_progtd + progtd + lag1_tltd_wins + lag1_trttd,
  
  tltd_wins ~  time + I(time^2) + AGE  + SEX + RACEGR1 + ECOGGR1 + MICNSFL + PRRADYN + STRATRAN +
    lag1_ecogtdGR2 +lag1_icprogtd +lag1_progtd +ecogtdGR2 + progtd + icprogtd + lag1_trttd,
  
  trttd ~  time + AGE + I(AGE^2) + RACEGR1 + STRATRAN  + lag1_icprogtd + icprogtd +  progtime + I(progtime^2))) 

ymodel <- deathtd ~ time + I(time^2) + AGE + I(AGE^2) + SMKHISGR1  + STRATRAN  + lag1_ecogtdGR2 +
  ecogtdGR2  + lag1_trttd + trttd + progtime

censor_model<- censoringtd_new ~ time + I(time^2) + AGE +  I(AGE^2)+ SEX + RACEGR1+
  ECOGGR1 + SMKHISGR1  + PRRADYN + STRATRAN  + lag1_icprogtd + icprogtd +
  lag1_tltd_wins + tltd_wins + lag1_progtd + progtd + ecogtdGR2 + lag1_ecogtdGR2 +
  lag1_trttd + trttd # + progtime (not possible, because of NA)

intvars= list('trttd')
interventions <- list(list(c(static, rep(0,time_points))))
int_descript <- c('Never treat')
nsimul <- 1000 #10000
nsamples<- 500   # 1000:RR
ncores <- parallel::detectCores()-1
gform_7 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, covparams = covparams,
                    ymodel = ymodel, intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,histories = histories,
                    histvars = histvars,
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,# 20
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    boot_diag = TRUE,
                    model_fits = TRUE,
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),
                    restrictions = list(c('trttd','progtd==1',simple_restriction,0)),
                    yrestrictions = list(c('progtd==1',0)),
                    sim_data_b = F)
print(gform_7)
#
#
#
# Specification 4: sensitivity with ecogtd012 in exp
final.gformula_exp<- subset(df_gformula, df_gformula$plannedtrt==1)
final.gformula_exp<- as.data.table(final.gformula_exp)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_exp
class(obs_data)
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR2','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','categorical','absorbing','normal','binary')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR2','icprogtd','tltd_wins','trttd'),c('progtd'))

covparams= list(covmodels= c(progtd ~ time + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + STRATRAN +
                               lag1_icprogtd + lag1_tltd_wins,
                             
                             ecogtdGR2 ~ time + I(time^2) + AGE + I(AGE^2) +SEX + RACEGR1 + ECOGGR1 +SMKHISGR1+
                               MICNSFL + PRRADYN + STRATRAN  +
                               lag1_tltd_wins + lag1_icprogtd , 
                             
                             icprogtd ~ time + I(time^2) + ECOGGR1 + STRATRAN  + progtd +
                               lag1_progtd + lag1_tltd_wins ,
                             
                             tltd_wins ~ time + I(time^2) + AGE +  I(AGE^2) + SEX 
                             + RACEGR1 + ECOGGR1 + STRATRAN + ecogtdGR2 + progtd + lag1_ecogtdGR2 +
                               lag1_progtd + lag1_icprogtd + icprogtd,
                             
                             trttd ~ 1)) 

ymodel <- deathtd ~  time  + SEX + MICNSFL + STRATRAN + ecogtdGR2 +
  icprogtd  +lag1_ecogtdGR2 + lag1_icprogtd + progtime


censor_model<- censoringtd_new ~ time + I(time^2)+ ECOGGR1 + SMKHISGR1 +
  ecogtdGR2 + icprogtd  + progtd + lag1_ecogtdGR2 + lag1_icprogtd + lag1_progtd


intvars= list('trttd')
interventions <- list(list(c(static, rep(1,time_points))))
int_descript <- c('Always treat')
nsimul <- 1000 #10000
nsamples<- 500 # 1000
ncores <- parallel::detectCores()-1
gform_8 <- gformula(obs_data = obs_data,
                    outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, 
                    covparams = covparams,
                    ymodel = ymodel,
                    intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,
                    histories = histories,
                    histvars = histvars,
                    basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),                   
                    yrestrictions = list(c('progtd==1',0)),
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,#
                    boot_diag = TRUE,
                    model_fits = TRUE)
gform_8 
#
#
#
#
#### Specification 4: RR and cHR-----------------
RR4 <-  0.416389  /0.5265283      
round(RR4,2) # 0.79

cHR4 <-  log(1-0.416389 )/log(1-0.5265283 ) 
round(cHR4,2) # 0.72

#Bootstrap CI
#
bs_1<-gform_7$bootests
est_1<-bs_1[bs_1$t0==47,c(2,3)]
est_1
summary(est_1$`Never treat`)


bs_2<-gform_8$bootests
est_2<-bs_2[bs_2$t0==47,c(2,3)]
est_2
summary(est_2$`Always treat`)# 61 NA


rr_est<-as.numeric(est_2[[1]]/est_1[[1]])
rr_est

chr_est<- as.numeric(log(1-est_2[[1]])/log(1-est_1[[1]]))
chr_est

quantile(rr_est,c(0.025,0.5,0.95),na.rm = T)
quantile(chr_est,c(0.025,0.5,0.95),na.rm = T)
#
mean(rr_est)
mean(chr_est)
#
#
#
# Specification 5: sensitivity without progtime----
#
#
#
# Specification 5: sensitivity without progtime in control
final.gformula_control<- subset(df_gformula, df_gformula$plannedtrt==0)
final.gformula_control<- as.data.table(final.gformula_control)
#
obs_data = final.gformula_control
summary(obs_data)
class(obs_data)
#
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','absorbing')
histories = c(lagged)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'))
covparams= list(covmodels= c(
  progtd ~ time + I(time^2) + RACEGR1 + ECOGGR1 + SMKHISGR1 + lag1_icprogtd + lag1_tltd_wins, 
  
  ecogtdGR1 ~ time + AGE + I(AGE^2) + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1+
    MICNSFL + PRRADYN + STRATRAN  + lag1_tltd_wins  + lag1_icprogtd + lag1_progtd + progtd + lag1_trttd,
  
  icprogtd ~ time + AGE + RACEGR1 + PRRADYN + STRATRAN + lag1_progtd + progtd + lag1_tltd_wins + lag1_trttd,
  
  tltd_wins ~  time + I(time^2) + AGE  + SEX + RACEGR1 + ECOGGR1 + MICNSFL + PRRADYN + STRATRAN +
    lag1_ecogtdGR1 +lag1_icprogtd +lag1_progtd +ecogtdGR1 + progtd + icprogtd + lag1_trttd,
  
  trttd ~  time + AGE + I(AGE^2) + RACEGR1 + STRATRAN  + lag1_icprogtd + icprogtd)) 

ymodel <- deathtd ~ time + I(time^2) + AGE + I(AGE^2) + SMKHISGR1  + STRATRAN  + lag1_ecogtdGR1 +
  ecogtdGR1  + lag1_trttd + trttd 

censor_model<- censoringtd_new ~ time + I(time^2) + AGE +  I(AGE^2)+ SEX + RACEGR1+
  ECOGGR1 + SMKHISGR1  + PRRADYN + STRATRAN  + lag1_icprogtd + icprogtd +
  lag1_tltd_wins + tltd_wins + lag1_progtd + progtd + ecogtdGR1 + lag1_ecogtdGR1 +
  lag1_trttd + trttd 

intvars= list('trttd')
interventions <- list(list(c(static, rep(0,time_points))))
int_descript <- c('Never treat')
nsimul <- 1000 #10000
nsamples<- 500   # 1000:RR
ncores <- parallel::detectCores()-1
gform_9<- gformula(obs_data = obs_data,
                   outcome_type = outcome_type,
                   id=id,
                   time_points = time_points,
                   time_name = time_name,
                   covnames = covnames,
                   outcome_name = outcome_name,
                   covtypes = covtypes, covparams = covparams,
                   ymodel = ymodel, intvars = intvars,
                   interventions = interventions,
                   int_descript = int_descript,histories = histories,
                   histvars = histvars,
                   nsimul = nsimul,
                   seed = 1234,
                   nsamples= nsamples,# 20
                   parallel=TRUE,
                   ncores=ncores,
                   ci_method = 'percentile',
                   boot_diag = TRUE,
                   model_fits = TRUE,
                   censor_name=censor_name,
                   censor_model=censor_model,
                   ipw_cutoff_quantile = 0.95,
                   basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),
                   restrictions = list(c('trttd','progtd==1',simple_restriction,0)),
                   yrestrictions = list(c('progtd==1',0)),
                   sim_data_b = F)
print(gform_9) 
# 
#
#
# Specification 5: sensitivity without progtime in exp
final.gformula_exp<- subset(df_gformula, df_gformula$plannedtrt==1)
final.gformula_exp<- as.data.table(final.gformula_exp)
#
time_since_switch<- function(pool, histvars, time_name, t,id_name){
  if(t== 0){
    pool[progtd==1 & get(time_name)==t,':=' (progtime=0, now.progtd=1)]
    pool[progtd==0 & get(time_name)==t,':=' (progtime=NA, now.progtd=NA)]
  } else{
    pool[progtd==1 & lag1_progtd==0 & get(time_name)==t,':=' (progtime=t, now.progtd=1)]
    pool[progtd==1 & lag1_progtd==1 & get(time_name)==t,':=' (now.progtd=0)]
  }
}
#
obs_data = final.gformula_exp
class(obs_data)
outcome_name = 'deathtd'
outcome_type = 'survival'
censor_name= 'censoringtd_new'
id='id'
time_points= 48
time_name= 'time'
covnames = c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd')
covtypes = c('absorbing','binary','absorbing','normal','binary')
histories = c(lagged,time_since_switch)
histvars = list(c('progtd','ecogtdGR1','icprogtd','tltd_wins','trttd'),c('progtd'))
covparams= list(covmodels= c(progtd ~ time + SEX + RACEGR1 + ECOGGR1 + SMKHISGR1 + STRATRAN +
                               lag1_icprogtd + lag1_tltd_wins,
                             
                             ecogtdGR1 ~ time + I(time^2) + AGE + I(AGE^2) +SEX + RACEGR1 + ECOGGR1 +SMKHISGR1+
                               MICNSFL + PRRADYN + STRATRAN  +
                               lag1_tltd_wins + lag1_icprogtd , 
                             
                             icprogtd ~ time + I(time^2) + ECOGGR1 + STRATRAN  + progtd +
                               lag1_progtd + lag1_tltd_wins ,
                             
                             tltd_wins ~ time + I(time^2) + AGE +  I(AGE^2) + SEX 
                             + RACEGR1 + ECOGGR1 + STRATRAN + ecogtdGR1 + progtd + lag1_ecogtdGR1 +
                               lag1_progtd + lag1_icprogtd + icprogtd,
                             
                             trttd ~ 1)) 

ymodel <- deathtd ~  time  + SEX + MICNSFL + STRATRAN + ecogtdGR1 +
  icprogtd  +lag1_ecogtdGR1 + lag1_icprogtd 


censor_model<- censoringtd_new ~ time + I(time^2)+ ECOGGR1 + SMKHISGR1 +
  ecogtdGR1 + icprogtd  + progtd + lag1_ecogtdGR1 + lag1_icprogtd + lag1_progtd

intvars= list('trttd')
interventions <- list(list(c(static, rep(1,time_points))))
int_descript <- c('Always treat')
nsimul <- 1000 #10000
nsamples<- 500 # 1000
ncores <- parallel::detectCores()-1
gform_10<- gformula(obs_data = obs_data,
                   outcome_type = outcome_type,
                    id=id,
                    time_points = time_points,
                    time_name = time_name,
                    covnames = covnames,
                    outcome_name = outcome_name,
                    covtypes = covtypes, 
                    covparams = covparams,
                    ymodel = ymodel,
                    intvars = intvars,
                    interventions = interventions,
                    int_descript = int_descript,
                    histories = histories,
                    histvars = histvars,
                   basecovs = c('AGE','SEX','RACEGR1','ECOGGR1','SMKHISGR1','MICNSFL','PRRADYN','STRATRAN'),                 
                    yrestrictions = list(c('progtd==1',0)),
                    nsimul = nsimul,
                    seed = 1234,
                    nsamples= nsamples,
                    parallel=TRUE,
                    ncores=ncores,
                    ci_method = 'percentile',
                    censor_name=censor_name,
                    censor_model=censor_model,
                    ipw_cutoff_quantile = 0.95,#
                    boot_diag = TRUE,
                    model_fits = TRUE)

print(gform_10)
#
#
#
### Specification 5: RR and cHR-----------------
RR5 <-  0.3931092  /0.5508317    
round(RR5,2) # 0.71


cHR5 <-  log(1-0.3931092 ) /log(1-0.5508317 )
round(cHR5,2)# 0.62


#Bootstrap CI
#
bs_1<-gform_9$bootests
est_1<-bs_1[bs_1$t0==47,c(2,3)]
est_1
summary(est_1$`Never treat`)


bs_2<-gform_10$bootests
est_2<-bs_2[bs_2$t0==47,c(2,3)]
est_2
summary(est_2$`Always treat`)# 1NA

rr_est<-as.numeric(est_2[[1]]/est_1[[1]])
rr_est

chr_est<- as.numeric(log(1-est_2[[1]])/log(1-est_1[[1]]))
chr_est
#
quantile(rr_est,c(0.025,0.5,0.95),na.rm=T)
quantile(chr_est,c(0.025,0.5,0.95),na.rm=T)
#
mean(rr_est)
mean(chr_est)
#
#
#
# Forest plot for g-formula---------------
data_forest<- data.frame(
  Specification= c("1","2","3","4","5"),
  mean= c(0.63,0.61,0.68,0.72,0.62),
  lower=c(0.38,0.38,0.40,0.43,0.36),
  upper=c(0.97,0.91,0.97,1.07,0.92),
  cHR= c("0.63","0.61","0.68","0.72","0.62"),
  CI= c("0.38,0.97","0.38,0.91","0.40,0.97","0.43,1.07","0.36,0.92")
)

forest_all<- data_forest |>
  forestplot(labeltext= c(Specification,cHR,CI),
             clip= c(0.20,1.5),
             vertices=TRUE,
             xlog=TRUE,
             xlab= "cHR (95% CI)",
             boxsize=0.1,
             graph.pos=4,
             text_size=2,
             spacing=0,
             zero=1,
             #xticks=c(0.1,0.2),
             txt_gp=fpTxtGp(cex=0.95),
             axes=gpar(cex=0.7),
             #at= c(0.2,0.4,0.6),
             #labels= c("0.2","0.4","0.6"),
             #title= "Forest plot: Hazard ratio with 95% Confidence interval of Overall Survival adjusted for Lost to follow-up and treatment switching investigated using parametric g-formula"
  )|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Specification= c("","Specification"),
                cHR= c("","cHR"),
                CI= c("","95% CI"))|>
  #fpTxtGp(label=gpar(fontfamily="HersheySerif"))|>
  fp_set_zebra_style("#EFEFEF")


forest_all
#
# Forest plot for g-formula RR---------------
data_forest<- data.frame(
  Specification= c("1","2","3","4","5"),
  mean= c(0.72,0.71,0.75,0.79,0.71),
  lower=c(0.50,0.49,0.50,0.54,0.48),
  upper=c(0.98,0.93,0.98,1.05,0.94),
  RR= c("0.72","0.71","0.75","0.79","0.71"),
  CI= c("0.50,0.98","0.49,0.93","0.50,0.98","0.54,1.05","0.48,0.94")
)

forest_all<- data_forest |>
  forestplot(labeltext= c(Specification,RR,CI),
             clip= c(0.20,1.5),
             vertices=TRUE,
             xlog=TRUE,
             xlab= "RR (95% CI)",
             boxsize=0.1,
             graph.pos=4,
             text_size=2,
             spacing=0,
             zero=1,
             #xticks=c(0.1,0.2),
             txt_gp=fpTxtGp(cex=0.95),
             axes=gpar(cex=0.7),
             #at= c(0.2,0.4,0.6),
             #labels= c("0.2","0.4","0.6"),
             #title= "Forest plot: Hazard ratio with 95% Confidence interval of Overall Survival adjusted for Lost to follow-up and treatment switching investigated using parametric g-formula"
  )|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Specification= c("","Specification"),
                RR= c("","RR"),
                CI= c("","95% CI"))|>
  #fpTxtGp(label=gpar(fontfamily="HersheySerif"))|>
  fp_set_zebra_style("#EFEFEF")


forest_all
#
# ggplot--------------------------
result_control <- gform_1[["result"]]
result_0 <- subset(result_control, result_control$Interv.==1) 
result_0 <- result_0[,c("k","Interv.","g-form risk","Risk SE")]
result_0$Interv.<- 0
result_0$surv <- 1-result_0$`g-form risk`
result_0$se_s <- (result_0$surv)*(result_0$`Risk SE`)
result_0$ll<- (result_0$surv)-1.96*(result_0$se_s)
result_0$ul<- (result_0$surv)+1.96*(result_0$se_s)

result_exp <- gform_2[["result"]]
result_1 <- subset(result_exp, result_exp$Interv.==1) 
result_1 <- result_1[,c("k","Interv.","g-form risk","Risk SE")]
result_1$surv <- 1-result_1$`g-form risk`
result_1$se_s <- (result_1$surv)*(result_1$`Risk SE`)
result_1$ll<- (result_1$surv)-1.96*(result_1$se_s)
result_1$ul<- (result_1$surv)+1.96*(result_1$se_s)

results<- rbind(result_0,result_1)
results$Interv.<- factor(results$Interv.)
results$Interv.<- ifelse(results$Interv.==1,"brigatinib","crizotinib")


#
results_prob<- subset(results, results$k==0|results$k==12|results$k==24|results$k==36|
                        results$k==42|results$k==47)
results_prob<- results_prob[,c("k","Interv.","surv","ll","ul")]
results_prob<- as.data.frame(results_prob)
results_prob[,sapply(results_prob, is.numeric)]<- 
  round(results_prob[,sapply(results_prob, is.numeric)],2)
results_prob[,c("surv","ll","ul")]<- results_prob[,c("surv","ll","ul")]*100
write.csv(results_prob, file="V:/R_files_Amani/R_files_Amani_AP26113-13-301/Amani_export_results/to VIVLI/plots/survprob_tables/survprob_gformula.csv",row.names = T)

results$surv<- results$surv*100
ggplot_gform<- ggplot(results,aes(x=k,y=surv))+
  geom_line(aes(colour=Interv.))+
  geom_point(aes(colour=Interv.))+
  xlab("Time after randomization (months)")+
  scale_x_continuous(limits=c(0,48),breaks=seq(0,48,6))+
  ylab(" Overall Survival (%)")+
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100, by=25))+
  #ggtitle("Parametric G-formula: Overall Survival by each follow-up time")+
  labs(colour="")+
  theme_bw()+
  theme(legend.position = c(0.2,0.6),
        panel.border = element_blank(),
        legend.background = element_rect(fill="transparent"),
        #legend.key= element_rect(fill="transparent"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color="black"))+
  scale_color_manual(values=c("#F95700FF","#00539CFF"))
ggplot_gform

# add text to plot
ggplot_gform + annotate("text", x=36,y=85, label="cHR 0.63 (95% CI 0.38,0.97) \n RR 0.72 (95% CI 0.50,0.98)", size=unit(4,"pt"))
#
#
#
#------------------------

