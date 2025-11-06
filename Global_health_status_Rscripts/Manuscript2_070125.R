# Discontinuation adjusted analysis
# No LOFU adjusted analysis: N=17 very low number -- set weights to 1
#
#
#
# Install required Packages-----------------------------------------------------

if(!require("haven"))install.packages("DescTools")
library(haven)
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
if(!require("cmprsk"))install.packages("cmprsk") # ?? cannot download
library(cmprsk)
if(!require("tidyr"))install.packages("tidyr") 
library(tidyr)
if(!require("xlsx"))install.packages("xlsx") 
library(xlsx)
if(!require("naniar"))install.packages("naniar") 
library(naniar)
if(!require("visdat"))install.packages("visdat") 
library(visdat)
if(!require("imputeTS"))install.packages("imputeTS") 
library(imputeTS)
if(!require("forcats"))install.packages("forcats") 
library(forcats)
if(!require("tidyverse"))install.packages("tidyverse") 
library(tidyverse)
if(!require("Hmisc"))install.packages("Hmisc") 
library(Hmisc)
if(!require("splines"))install.packages("splines") 
library(splines)
#
#
#
# Set Working directory---------------------------------------------------------

setwd("V:\\Manuscript_3\\myproject3")
getwd()
dir()
#
#
#
# Load data set ---------------------------------------------------------------- 

load("df_ipcw_pp.Rda")
class(df_ipcw_pp$progtd)
colnames(df_ipcw_pp)
summary(df_ipcw_pp$time)


# Ignore these 8 deaths and consider them as discontinuation
table(df_ipcw_pp$deathtd,df_ipcw_pp$discontd,useNA = "always") 
table(df_ipcw_pp$lofutd,df_ipcw_pp$ghstd,useNA = "always") 
table(df_ipcw_pp$lofutd,df_ipcw_pp$discontd,useNA = "always") 
table(df_ipcw_pp$discontd,df_ipcw_pp$ghstd,useNA = "always") 
#
#
#
# Data management---------------------------------------------------------------
#
#
#
# Take only subset of data at last observation
#
#
#
lastobs<- df_ipcw_pp%>%
  group_by(id)%>%
  filter(time==max(time))%>%
  ungroup()

lastobs$total<- lastobs$discontd+ lastobs$ghstd+ lastobs$lofutd


# Create "Time" as min (discontrttime, ttwGlobal.health.status.QoL, pt_end)
lastobs$Time<- pmin(lastobs$discontrttime,lastobs$ttwGlobal.health.status.QoL)
lastobs$Time<- pmin(lastobs$Time,lastobs$pt_end)
# Check ID 205: Problem: min (..,..,..) was ttwGlobal.health.status.QoL but ind=0  
# Solved in Event but still Event=2 but time is for ttwGlobal.health.status.QoL
# Correct Time based on Event

# Create event variable
lastobs$Event<- 5*as.numeric(lastobs$Time==lastobs$discontrttime)+
  4*as.numeric(lastobs$Time==lastobs$ttwGlobal.health.status.QoL )+ 
  3*as.numeric(lastobs$Time==lastobs$pt_end)

table(lastobs$Event)


# Data cleaning for Event
lastobs$Event<- ifelse(lastobs$Event==12,0, # no ghsind=1 all 0
                      ifelse(lastobs$Event==9 & lastobs$ghstd==0,2,
                             ifelse(lastobs$Event==9 & lastobs$ghstd==1,1,
                                    ifelse(lastobs$Event==5,2,
                                           ifelse(lastobs$Event==4 & lastobs$ghstd==1,1,
                                                  ifelse(lastobs$Event==4 & lastobs$ghstd==0 & lastobs$pt_end<=lastobs$discontrttime,0,
                                                         ifelse(lastobs$Event==4 & lastobs$ghstd==0 & lastobs$pt_end> lastobs$discontrttime,2,lastobs$Event)))))))

table(lastobs$Event,useNA = "always")
summary(lastobs$Time)

# Data cleaning of Time
lastobs$Time<- ifelse(lastobs$Event==1, lastobs$ttwGlobal.health.status.QoL,
                     ifelse(lastobs$Event==2,lastobs$discontrttime,
                            ifelse(lastobs$Event==0, lastobs$pt_end,NA)))

table(lastobs$Event,useNA = "always")

lastobs$ghstd<-ifelse(lastobs$Event==1,1,0)
lastobs$discontd<-ifelse(lastobs$Event==2,1,0)
lastobs$lofutd<-ifelse(lastobs$Event==0,1,0)

table(lastobs$ghstd)
table(lastobs$lofutd)
table(lastobs$discontd)

#check Paloma data set and comment or uncomment accordingly
table(lastobs$deathtd,lastobs$discontd,useNA = "always") 
table(lastobs$lofutd,lastobs$ghstd,useNA = "always") 
table(lastobs$lofutd,lastobs$discontd,useNA = "always") 
table(lastobs$discontd,lastobs$ghstd,useNA = "always") 
#
#
#
# Take subset of data without last observation
#
#
#
df_ipcw_pp_bflast<- df_ipcw_pp%>%
  group_by(id)%>%
  filter(time!=max(time))%>%
  ungroup()
#
#
#
# Merge the two data sets
#
#
#
colnames(lastobs)
lastobs2<- lastobs[,c(1:83)]
df_ipcw_merged<- rbind(df_ipcw_pp_bflast,lastobs2)
df_ipcw_pp<-df_ipcw_merged%>%
  arrange(id,time)
#
#
#
table(df_ipcw_pp$ghstd)
table(df_ipcw_pp$lofutd)
table(df_ipcw_pp$discontd)# 133 discontinuation bf worsening
#
#
#
# Model Selection in control----------------------------------------------------

dat<- df_ipcw_pp
table(dat$ghstd)
length(unique(dat$id))
dat_control= subset(dat,dat$plannedtrt==0)
table(dat_control$ghstd) # 55
#
#
#
# Model selection for control arm using glm
colnames(dat_control)
table(dat_control$ghstd,useNA = "always")# 55
table(dat_control$ecogtdGR1,useNA = "always")
table(dat_control$progtd,useNA = "always")
table(dat_control$icprogtd,useNA = "always")
table(dat_control$cresponsetd,useNA = "always")
table(dat_control$iccresponsetd,useNA = "always")


xom_0 <- glm(
  ghstd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3  
  + PRRADYN + STRATRAN 
  + ECOGGR1  
  + ecogtdGR1 
  + progtd + cresponsetd + icprogtd + iccresponsetd
  + REGION1 +
  #+ trttd (not valid, xo does not affect discontinuation)
  + I(time^2),
  #+ I(AGE^2),
  # + I(time^3) 
  #+  I(AGE^3),
  data=dat_control,
  family = binomial())
summary(xom_0)
#library(MASS)
AIC(xom_0)
stepAIC(xom_0, direction = "both") 
### time + SEX + RACEGR1 + DIAGINITGR3 + ECOGGR1 + ecogtdGR1 + progtd + I(time^2)




# Cluster GLM
xom_0 <- miceadds::glm.cluster(
  ghstd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3  
  + PRRADYN + STRATRAN 
  + ECOGGR1  
  + ecogtdGR1 
  + progtd + cresponsetd + icprogtd + iccresponsetd
  + REGION1 +
    #+ trttd (not valid, xo does not affect discontinuation)
    + I(time^2),
  #+ I(AGE^2),
  # + I(time^3) 
  #+  I(AGE^3),
  data=dat_control,
  family=binomial(link= "logit"),
  cluster="id")
summary(xom_0)
## P value<=0.2
### time + SEX + DIAGINITGR3 + ECOGGR1 + ecogtdGR1 + progtd + REGION1 + I(time^2)

# OR>1.33 or OR<0.75
est<- coef(xom_0)
exp(est)
### SEX + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + icprogtd +iccresponsetd + REGION1



# Conclusion (predictors of worsening):
#  time + I(time^2)+ SEX + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + icprogtd +iccresponsetd + REGION1 
#
#
# 
# Model Selection in Exp -------------------------------------------------------

dat<- df_ipcw_pp
dat_exp= subset(dat,dat$plannedtrt==1)
table(dat_exp$ghstd) # 57
#
#
#
# Model selection for control arm using glm
colnames(dat_exp)
table(dat_exp$ghstd,useNA = "always")# 57
table(dat_exp$ecogtdGR1,useNA = "always")
table(dat_exp$progtd,useNA = "always")
table(dat_exp$icprogtd,useNA = "always")
table(dat_exp$cresponsetd,useNA = "always")
table(dat_exp$iccresponsetd,useNA = "always")

xom_0 <- glm(
  ghstd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3  
  + PRRADYN + STRATRAN 
  + ECOGGR1  
  + ecogtdGR1 
  + progtd + cresponsetd + icprogtd + iccresponsetd
  + REGION1 +
  #+ trttd (not valid, xo does not affect discontinuation)
  + I(time^2),
  #+ I(AGE^2),
  # + I(time^3) 
  #+  I(AGE^3),
  data=dat_exp,
  family = binomial())
summary(xom_0)
#library(MASS)
AIC(xom_0)
stepAIC(xom_0, direction = "both") 
### time + SEX + PRRADYN + icprogtd + iccresponsetd + I(time^2)

# Cluster GLM
xom_0 <- miceadds::glm.cluster(
  ghstd ~ time
  + AGE + SEX + RACEGR1 + SMKHISGR1 + LIASE + MICNSFL + DIAGINITGR3  
  + PRRADYN + STRATRAN 
  + ECOGGR1  
  + ecogtdGR1 
  + progtd + cresponsetd + icprogtd + iccresponsetd
  + REGION1 +
    #+ trttd (not valid, xo does not affect discontinuation)
    + I(time^2),
  #+ I(AGE^2),
  # + I(time^3) 
  #+  I(AGE^3),
  data=dat_exp,
  family=binomial(link= "logit"),
  cluster="id")
summary(xom_0)
## P value<=0.2
### time + PRRADYN + ECOGGR1 + ecogtdGR1 + icprogtd  + I(time^2)

# OR>1.33 or OR<0.75
est<- coef(xom_0)
exp(est)
### SEX  + LIASE + MICNSFL+ DIAGINITGR3 + PRRADYN +STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + cresponsetd + icprogtd + iccresponsetd+  REGION1


# Conclusion (predictors of worsening)
### time + I(time^2) + SEX  + LIASE + MICNSFL+ DIAGINITGR3 + PRRADYN +STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + cresponsetd + icprogtd + iccresponsetd+  REGION1


# Selection of covariates from those predicting worsening that also predict discontinuation in control-------------
#
#
#
#     stepAIC_control: time + SEX + RACEGR1 + DIAGINITGR3 + ECOGGR1 + ecogtdGR1 + progtd + I(time^2)
#  conclusion_control: time + I(time^2)+ SEX + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + icprogtd +iccresponsetd + REGION1
#
#
### pooled logistic regression

model.discont0<- glm(
  disconanytd ~  time + SEX + RACEGR1 + DIAGINITGR3 + ECOGGR1 + ecogtdGR1 + progtd + I(time^2),
  data = dat_control,
  family=binomial(link= "logit"))
#library(MASS)
AIC(model.discont0)
BIC(model.discont0)
summary(model.discont0)

# Step AIC
stepAIC(model.discont0, direction = "both") 
# from AIC: RACEGR1 + ECOGGR1 + ecogtdGR1 + progtd + I(time^2)

# Cluster GLM
model.discont0.cluster<- miceadds::glm.cluster(
  disconanytd ~ time + I(time^2)+ SEX + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN 
  + ECOGGR1 + ecogtdGR1 + progtd  + icprogtd +iccresponsetd + REGION1,
  data = dat_control,
  family=binomial(link= "logit"),
  cluster="id")

# P value<=0.2
summary(model.discont0.cluster)
# from conclusion:  LIASE  + MICNSFL + DIAGINITGR3+ ECOGGR1+ ecogtdGR1 + progtd + REGION1


# OR<1.33 or OR>0.75
est<- coef(model.discont0.cluster)
exp(est)
# from conclusion: SEX + LIASE + MICNSFL  + DIAGINITGR3 + STRATRAN+ ECOGGR1 + ecogtdGR1 + progtd+ icprogtd + iccresponsetd + REGION1
#
#
# Result & conclusion:
# SEX + LIASE + MICNSFL  + DIAGINITGR3 + STRATRAN+ ECOGGR1 + ecogtdGR1 + progtd+ icprogtd + iccresponsetd + REGION1
#
#
# 
# Selection of covariates from those predicting worsening that also predict discontinuation in exp-------------


#     stepAIC_exp: time + SEX + PRRADYN + icprogtd + iccresponsetd + I(time^2)
#  conclusion_exp: ### time + I(time^2) + SEX  + LIASE + MICNSFL+ DIAGINITGR3 + PRRADYN +STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + cresponsetd + icprogtd + iccresponsetd+  REGION1


### pooled logistic regression

model.discont1<- glm(
  disconanytd ~ time + SEX + PRRADYN + icprogtd + iccresponsetd + I(time^2),
  data = dat_exp,
  family=binomial(link= "logit"))
#library(MASS)
AIC(model.discont1)
BIC(model.discont1)
summary(model.discont1)

# Step AIC
stepAIC(model.discont1, direction = "both") 
# from step AIC: time + time2 + SEX + icprogtd

# Cluster GLM
model.discont1.cluster<- miceadds::glm.cluster(
  disconanytd ~time + I(time^2) + SEX  + LIASE + MICNSFL+ DIAGINITGR3 + PRRADYN 
  +STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + cresponsetd + icprogtd + iccresponsetd+  REGION1,
  data = dat_exp,
  family=binomial(link= "logit"),
  cluster="id")

# P value<=0.2
summary(model.discont1.cluster)
### time + time2  + LIASE + ECOGGR1 + ecogtdGR1 + progtd + icprogtd + iccresponsetd

# OR<1.33 or OR>0.75
est<- coef(model.discont1.cluster)
exp(est)
### SEX +  LIASE + MICNSFL+ DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd + icprogtd +iccresponsetd+REGION1
#
#
#
# Result & conclusion:
# SEX +  LIASE + MICNSFL+ DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd + icprogtd +iccresponsetd+REGION1 + time +I(time^2)
#
#
# 

## Conditional pooled logistic models-------------------------------------------

# First, we run a set of conditional pooled logistic models, 
# both as a first step to calculate the risk of worsening in GHS,
# and to calculate weights for discontinuation, and weights for censoring due to loss to follow-up


# LOFU weights -------------------------------------------------------------------------

# Number of LOFU=17  (very low to fit a model)
# Set unstabilized and stabilized weights to 1


df_ipcw_pp<- df_ipcw_pp %>%
  mutate(weights_cens= 1 / 1)


df_ipcw_pp<- df_ipcw_pp %>%
  mutate(weights_cens_stab= 1 / 1)


weights_cens<- df_ipcw_pp$weights_cens
weights_cens_stab<- df_ipcw_pp$weights_cens_stab

summary(df_ipcw_pp$weights_cens)
summary(df_ipcw_pp$weights_cens_stab)

df_ipcw_pp %>% 
  filter(id == 494) %>% #slice(45:60) %>% 
  select(id, time, weights_cens,weights_cens_stab) %>% 
  knitr::kable()


library(forecast)
df_ipcw_pp %>% 
  ggplot(aes(as_factor(time), weights_cens)) +
  geom_boxplot() +
  labs(title = "Unstabilized weights for censoring")


library(forecast)
df_ipcw_pp %>% 
  ggplot(aes(as_factor(time), weights_cens_stab)) +
  geom_boxplot() +
  labs(title = "Stabilized weights for censoring")



# Competing event weights ------------------------------------------------------

### Pooled logistic regression for treatment discontinuation

### Nominator
plrFitOnum_control <-
  glm(discontd ~ time + I(time ^ 2),
      data = df_ipcw_pp[df_ipcw_pp$plannedtrt==0,],
      family = binomial())
summary(plrFitOnum_control)

### Nominator
plrFitOnum_exp <-
  glm(discontd ~ time + I(time ^ 2),
      data = df_ipcw_pp[df_ipcw_pp$plannedtrt==1,],
      family = binomial())
summary(plrFitOnum_exp)


### Denominator

plrFitO_control <-
  glm(
    discontd ~  
    #time + I(time^2)+ SEX + LIASE + MICNSFL + DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + icprogtd +iccresponsetd + REGION1,
    #time +I(time^2)+ SEX + RACEGR1 + DIAGINITGR3 + ECOGGR1 + ecogtdGR1 + progtd,
    #time +I(time^2) + SEX + LIASE + MICNSFL  + DIAGINITGR3 + STRATRAN+ ECOGGR1 + ecogtdGR1 + progtd+ icprogtd + iccresponsetd + REGION1,
    time +I(time^2) + RACEGR1 + ECOGGR1 + ecogtdGR1 + progtd,
    data = df_ipcw_pp[df_ipcw_pp$plannedtrt==0,],
    family = binomial())
summary(plrFitO_control)
# 
#
#
# Estimate
estimate<- coef(plrFitO_control)
round(estimate,3)
# SE Estimate
se_estimate<- summary(plrFitO_control)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(plrFitO_control, vcov=vcovHC(plrFitO_control, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(plrFitO_control))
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
#p_robust<- 2*(1-pnorm(abs(wald_robust))) 
#p_robust
#9
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust)#,p_robust)
table<- round(table,3)
write.csv(table,file="CE_full_control.csv")


### Denominator
plrFitO_exp <-
  glm(
    discontd ~
      #time +I(time^2) + SEX  + LIASE + MICNSFL+ DIAGINITGR3 + PRRADYN +STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + cresponsetd + icprogtd + iccresponsetd+  REGION1,
      #time +I(time^2)+ SEX + PRRADYN + icprogtd + iccresponsetd,
      #time +I(time^2)+ SEX +  LIASE + MICNSFL+ DIAGINITGR3 + STRATRAN + ECOGGR1 + ecogtdGR1 + progtd + icprogtd +iccresponsetd+REGION1,
      time +I(time^2)+ SEX + icprogtd,
    data = df_ipcw_pp[df_ipcw_pp$plannedtrt==1,],
    family = binomial())
summary(plrFitO_exp)

# Estimate
estimate<- coef(plrFitO_exp)
round(estimate,3)
# SE Estimate
se_estimate<- summary(plrFitO_exp)$coef[,"Std. Error"]
round(se_estimate,3)
# Robust SE Estimate
robust_se <- coeftest(plrFitO_exp, vcov=vcovHC(plrFitO_exp, type="HC1"))
robust_se_estimate<- robust_se[,"Std. Error"] 
round(robust_se_estimate,3)
#
# OR
OR<- exp(coef(plrFitO_exp))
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
#p_robust<- 2*(1-pnorm(abs(wald_robust))) 
#p_robust
#9
table<- cbind(estimate,robust_se_estimate,OR,lower_robust,upper_robust)#,p_robust)
table<- round(table,3)
write.csv(table,file="CE_full_exp.csv")

# time + I(time^2) + SEX  + LIASE + MICNSFL+ DIAGINITGR3 + PRRADYN +STRATRAN + ECOGGR1 + ecogtdGR1 + progtd  + cresponsetd + icprogtd + iccresponsetd+  REGIONN

### Calculate unstabilized and stabilized weights for discontinuation

### Numerator
df_ipcw_pp$predOnum_control <- 1-predict(plrFitOnum_control, newdata = df_ipcw_pp, type = 'response')

df_ipcw_pp$predOnum_exp <- 1-predict(plrFitOnum_exp, newdata = df_ipcw_pp, type = 'response')


### Denominator
df_ipcw_pp$predO_control <- 1-predict(plrFitO_control, newdata = df_ipcw_pp, type = 'response')

df_ipcw_pp$predO_exp <- 1-predict(plrFitO_exp, newdata = df_ipcw_pp, type = 'response')


summary(df_ipcw_pp$predO_exp)
summary(df_ipcw_pp$predO_control)
summary(df_ipcw_pp$predOnum_exp)
summary(df_ipcw_pp$predOnum_control)

df_ipcw_pp$predOnum <- ifelse(df_ipcw_pp$plannedtrt==0, df_ipcw_pp$predOnum_control,df_ipcw_pp$predOnum_exp)
df_ipcw_pp$predO <- ifelse(df_ipcw_pp$plannedtrt==0,df_ipcw_pp$predO_control,df_ipcw_pp$predO_exp)

predOnum<- df_ipcw_pp$predOnum
predO <- df_ipcw_pp$predO
colnames(df_ipcw_pp)

### Calculate cumulative probability
df_ipcw_pp<- df_ipcw_pp[order(df_ipcw_pp$id, df_ipcw_pp$time),]

cumPredO <-
  unlist(aggregate(predO ~ df_ipcw_pp$id, FUN = cumprod)$predO,
         use.names = F)


cumPredOnum <-
  unlist(aggregate(predOnum ~ df_ipcw_pp$id, FUN = cumprod)$predOnum,
         use.names = F) 


### Add to data frame

df_ipcw_pp<- df_ipcw_pp%>%
  mutate(cumPredO=cumPredO,cumPredOnum=cumPredOnum)
colnames(df_ipcw_pp)


# Glimpse of data:

df_ipcw_pp %>% 
  filter(id == 418) %>% # slice(45:60) %>% 
  select(id, time, predOnum, predO,  cumPredOnum,cumPredO) %>% 
  knitr::kable()


### Weight calculation


# unstabilized weights
df_ipcw_pp<- df_ipcw_pp %>%
  mutate(weights_compev= 1 / cumPredO)


# stabilized weights
df_ipcw_pp<- df_ipcw_pp %>%
  mutate(weights_compev_stab= cumPredOnum / cumPredO)


weights_compev<- df_ipcw_pp$weights_compev
weights_compev_stab<- df_ipcw_pp$weights_compev_stab



df_ipcw_pp %>% 
  filter(id ==418) %>% #slice(45:60) %>% 
  select(id, time, predOnum,predO, cumPredOnum,cumPredO,  weights_compev,weights_compev_stab) %>% 
  knitr::kable()


library(forecast)
df_ipcw_pp %>% 
  ggplot(aes(as_factor(time), weights_compev)) +
  geom_boxplot() +
  labs(title = "Unstabilized weights for treatment discontinuation")


library(forecast)
df_ipcw_pp %>% 
  ggplot(aes(as_factor(time), weights_compev_stab)) +
  geom_boxplot() +
  labs(title = "Stabilized weights for treatment discontinuation")



# Multiply weights for censoring and for  treatment discontinuation-------------


# Unstabilized weights
df_ipcw_pp<- df_ipcw_pp %>%
  mutate(weights_de=  weights_compev*weights_cens) #

# Stabilized weights
df_ipcw_pp<- df_ipcw_pp %>%
  mutate(weights_de_stab=  weights_compev_stab*weights_cens_stab) #

summary(weights_compev)
summary(weights_compev_stab)


weights_de<- df_ipcw_pp$weights_de
weights_de_stab<- df_ipcw_pp$weights_de_stab

mean_stab<- mean(df_ipcw_pp$weights_de_stab)
mean_stab
sd_stab<- sd(df_ipcw_pp$weights_de_stab)
sd_stab
min_stab<- min(df_ipcw_pp$weights_de_stab)
min_stab
max_stab<- max(df_ipcw_pp$weights_de_stab)
max_stab


mean_unstab<- mean(df_ipcw_pp$weights_de)
sd_unstab<- sd(df_ipcw_pp$weights_de)
min_unstab<- min(df_ipcw_pp$weights_de)
max_unstab<- max(df_ipcw_pp$weights_de)


# Assess weights
summary(weights_de)
summary(weights_de_stab)


# Histogram for weights---------------------------------------------------------

df_ipcw_pp%>%
  pivot_longer(cols= c(weights_de,weights_de_stab),names_to="IPCW",values_to="Value")%>%
  ggplot(aes(x=Value, color=IPCW,fill=IPCW))+
  geom_histogram(bins=100)+
  facet_grid(rows=vars(IPCW))+
  theme_minimal(base_size = 14,base_family = "Roboto")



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

table(unique(df_ipcw_pp$id))
original_ids<- unique(df_ipcw_pp$id)
df_ipcw_pp$id<- match(df_ipcw_pp$id, original_ids)

# Utility function adapted from Saunero ----------------------------------------

#cutTimes<- c(0:50) # Does not give results for Cumulative incidence in the placebo arm
#cutTimes<- c(0:40)
cutTimes<- c(0:36)

nonParametricCumHaz <-
  function(weightVector,
           inputdata,
           grp,
           outcomeGHS = TRUE) {
    outputHazards <- rep(NA, length.out = length(cutTimes))
    counter <- 1
    for (i in cutTimes) {
      if (outcomeGHS) {
        indices <-
          inputdata$time == i &
          inputdata$plannedtrt == grp &
          inputdata$lofutd == 0 & inputdata$discontd == 0
        eventIndicator <- indices & inputdata$ghstd == 1
      } else{
        indices <-
          inputdata$time == i & inputdata$plannedtrt == grp & inputdata$lofutd == 0
        eventIndicator <- indices & inputdata$discontd == 1
      }
      outputHazards[counter] <-
        sum(weightVector[eventIndicator]) / sum(weightVector[indices])
      counter <- counter + 1
    }
    return(outputHazards)
  }

nonParametricCumInc <- function(hazard1, hazard2, competing = FALSE) {
  inc <- rep(NA, length.out = length(cutTimes))
  cumulativeSurvival <- c(1, cumprod((1 - hazard1) * (1 - hazard2)))
  counter <- 1
  for (i in 1:length(cutTimes)) {
    if (!competing) {
      inc[i] <- hazard1[i] * (1 - hazard2[i]) * cumulativeSurvival[i]
    } else{
      inc[i] <- hazard1[i] * cumulativeSurvival[i]
    }
  }
  cumInc <- cumsum(inc)
  return(cumInc)
}

# Direct effect estimation (Dudukina) -------------------------------------------

#In this section and the following ones, we will apply the nonParametricCumHaz and
#nonParametricCumInc functions from the `utility_functions` script available in this repository.
#These functions are necessary to calculate hazards and cumulative incidence.
#[Link](https://github.com/palolili23/SER_competing_events_workshop/blob/main/R/utility_functions.R)
# Following equation (37) from [Young et al. Statistics in Medicine. 2020]
# https://onlinelibrary.wiley.com/doi/abs/10.1002/sim.8471


direct_effect_boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  
  # Calculate cumulative hazards and cumulative incidence in the Exp arm
  
  ### UNSTABILIZED
  hazardG_brigatinib_ipcw_unstab <- nonParametricCumHaz( dd$weights_de,
                                                         inputdata = dd,
                                                         grp = 1,
                                                         outcomeGHS = TRUE)
  
  hazardD_brigatinib_ipcw_unstab <- rep(0, length.out = (length(cutTimes)))
  
  cumInc_brigatinib_ipcw_unstab <-nonParametricCumInc( hazard1= hazardG_brigatinib_ipcw_unstab,
                                                       hazardD_brigatinib_ipcw_unstab)
  
  ipcw_unstab_data_brigatinib<- bind_cols("HazardG_brigatinib"=hazardG_brigatinib_ipcw_unstab,
                                          "HazardD_brigatinib"=hazardD_brigatinib_ipcw_unstab,
                                          "CumInc_brigatinib"=cumInc_brigatinib_ipcw_unstab)
  
  ### STABILIZED
  hazardG_brigatinib_ipcw_stab <- nonParametricCumHaz( dd$weights_de_stab,
                                                       inputdata = dd,
                                                       grp = 1,
                                                       outcomeGHS = TRUE)
  
  hazardD_brigatinib_ipcw_stab <- rep(0, length.out = (length(cutTimes)))
  
  cumInc_brigatinib_ipcw_stab <-nonParametricCumInc(hazard1= hazardG_brigatinib_ipcw_stab,
                                                    hazardD_brigatinib_ipcw_stab)
  
  ipcw_stab_data_brigatinib<- bind_cols("HazardG_brigatinib"=hazardG_brigatinib_ipcw_stab,
                                        "HazardD_brigatinib"=hazardD_brigatinib_ipcw_stab,
                                        "CumInc_brigatinib"=cumInc_brigatinib_ipcw_stab)
  
  
  # Calculate cumulative hazards and cumulative incidence in the placebo arm
  
  
  
  ### UNSTABILIZED
  hazardG_crizotinib_ipcw_unstab <- nonParametricCumHaz( dd$weights_de,
                                                         inputdata = dd,
                                                         grp = 0,
                                                         outcomeGHS = TRUE)
  
  
  hazardD_crizotinib_ipcw_unstab <- rep(0, length.out = (length(cutTimes)))
  
  cumInc_crizotinib_ipcw_unstab <-nonParametricCumInc( hazard1= hazardG_crizotinib_ipcw_unstab,
                                                       hazardD_crizotinib_ipcw_unstab)
  
  ipcw_unstab_data_crizotinib<- bind_cols("HazardG_crizotinib"=hazardG_crizotinib_ipcw_unstab,
                                          "HazardD_crizotinib"=hazardD_crizotinib_ipcw_unstab,
                                          "CumInc_crizotinib"=cumInc_crizotinib_ipcw_unstab)%>%
    bind_cols(ipcw_unstab_data_brigatinib)
  
 
   ### STABILIZED
  hazardG_crizotinib_ipcw_stab <- nonParametricCumHaz( dd$weights_de_stab,
                                                       inputdata = dd,
                                                       grp = 0,
                                                       outcomeGHS = TRUE)
  
  hazardD_crizotinib_ipcw_stab <- rep(0, length.out = (length(cutTimes)))
  
  cumInc_crizotinib_ipcw_stab <-nonParametricCumInc(hazard1= hazardG_crizotinib_ipcw_stab,
                                                    hazardD_crizotinib_ipcw_stab)
  
  ipcw_stab_data_crizotinib<- bind_cols("HazardG_crizotinib"=hazardG_crizotinib_ipcw_stab,
                                        "HazardD_crizotinib"=hazardD_crizotinib_ipcw_stab,
                                        "CumInc_crizotinib"=cumInc_crizotinib_ipcw_stab)%>%
    bind_cols(ipcw_stab_data_brigatinib)
  
  
  
  # Risks under each treatment arm at 36 months of follow-up, risk difference and risk ratio
  
  cumInc_brigatinib_ipcw_unstab_36 <- cumInc_brigatinib_ipcw_unstab[length(cutTimes)]
  cumInc_brigatinib_ipcw_stab_36 <- cumInc_brigatinib_ipcw_stab[length(cutTimes)]
  
  cumInc_crizotinib_ipcw_unstab_36 <- cumInc_crizotinib_ipcw_unstab[length(cutTimes)]
  cumInc_crizotinib_ipcw_stab_36 <- cumInc_crizotinib_ipcw_stab[length(cutTimes)]
  
  RD_unstab<- cumInc_brigatinib_ipcw_unstab_36-cumInc_crizotinib_ipcw_unstab_36
  RD_stab<- cumInc_brigatinib_ipcw_stab_36-cumInc_crizotinib_ipcw_stab_36
  
  RR_unstab<- cumInc_brigatinib_ipcw_unstab_36 / cumInc_crizotinib_ipcw_unstab_36
  RR_stab<- cumInc_brigatinib_ipcw_stab_36 / cumInc_crizotinib_ipcw_stab_36

  return(
    c(cumInc_brigatinib_ipcw_unstab_36,
      cumInc_brigatinib_ipcw_stab_36,
      cumInc_crizotinib_ipcw_unstab_36,
      cumInc_crizotinib_ipcw_stab_36,
      RD_unstab,
      RD_stab,
      RR_unstab,
      RR_stab
      ))
}

boot.robust_direct<- function(data,indices){
  tryCatch({direct_effect_boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)

final.results_direct<- boot(data= df_ipcw_pp, statistic= boot.robust_direct, R=1000) 

final_estimates<- final.results_direct$t0
final_estimates


cumInc_brigatinib_ipcw_unstab_36= round(final_estimates[1],2)
cumInc_brigatinib_ipcw_stab_36= round(final_estimates[2],2)
cumInc_crizotinib_ipcw_unstab_36= round(final_estimates[3],2)
cumInc_crizotinib_ipcw_stab_36= round(final_estimates[4],2)
RD_unstab= round(final_estimates[5],2)
RD_stab= round(final_estimates[6],2)
RR_unstab= round(final_estimates[7],2)
RR_stab= round(final_estimates[8],2)
#
#
#
CI_cumInc_brigatinib_ipcw_unstab_36 <-  boot.ci(final.results_direct,conf=0.95,type="perc",index = 1)
CI_cumInc_brigatinib_ipcw_stab_36  <- boot.ci(final.results_direct,conf=0.95,type="perc",index = 2)
CI_cumInc_crizotinib_ipcw_unstab_36  <- boot.ci(final.results_direct,conf=0.95,type="perc",index =3)
CI_cumInc_crizotinib_ipcw_stab_36 <- boot.ci(final.results_direct,conf=0.95,type="perc",index = 4)
CI_RD_unstab <- boot.ci(final.results_direct,conf=0.95,type="perc",index = 5)
CI_RD_stab <-boot.ci(final.results_direct,conf=0.95,type="perc",index = 6)
CI_RR_unstab <- boot.ci(final.results_direct,conf=0.95,type="perc",index = 7)
CI_RR_stab <- boot.ci(final.results_direct,conf=0.95,type="perc",index = 8)

RR_stab
CI_RR_stab
# RR= 0.87 (0.6373,1.2205) 
#
#
# 
# Cumulative incidence curves (Dudukina)-----------------------------------------


# Calculate cumulative hazards and cumulative incidence in the Exp arm

### UNSTABILIZED
hazardG_brigatinib_ipcw_unstab <- nonParametricCumHaz( df_ipcw_pp$weights_de,
                                                       inputdata = df_ipcw_pp,
                                                       grp = 1,
                                                       outcomeGHS = TRUE)

hazardD_brigatinib_ipcw_unstab <- rep(0, length.out = (length(cutTimes)))

cumInc_brigatinib_ipcw_unstab <-nonParametricCumInc( hazard1= hazardG_brigatinib_ipcw_unstab,
                                                     hazardD_brigatinib_ipcw_unstab)

ipcw_unstab_data_brigatinib<- bind_cols("HazardG_brigatinib"=hazardG_brigatinib_ipcw_unstab,
                                        "HazardD_brigatinib"=hazardD_brigatinib_ipcw_unstab,
                                        "CumInc_brigatinib"=cumInc_brigatinib_ipcw_unstab)

### STABILIZED
hazardG_brigatinib_ipcw_stab <- nonParametricCumHaz( df_ipcw_pp$weights_de_stab,
                                                     inputdata = df_ipcw_pp,
                                                     grp = 1,
                                                     outcomeGHS = TRUE)

hazardD_brigatinib_ipcw_stab <- rep(0, length.out = (length(cutTimes)))

cumInc_brigatinib_ipcw_stab <-nonParametricCumInc(hazard1= hazardG_brigatinib_ipcw_stab,
                                                  hazardD_brigatinib_ipcw_stab)

ipcw_stab_data_brigatinib<- bind_cols("HazardG_brigatinib"=hazardG_brigatinib_ipcw_stab,
                                      "HazardD_brigatinib"=hazardD_brigatinib_ipcw_stab,
                                      "CumInc_brigatinib"=cumInc_brigatinib_ipcw_stab)


identical(ipcw_unstab_data_brigatinib,ipcw_stab_data_brigatinib)


# Calculate cumulative hazards and cumulative incidence in the placebo arm



### UNSTABILIZED
hazardG_crizotinib_ipcw_unstab <- nonParametricCumHaz( df_ipcw_pp$weights_de,
                                                       inputdata = df_ipcw_pp,
                                                       grp = 0,
                                                       outcomeGHS = TRUE)


hazardD_crizotinib_ipcw_unstab <- rep(0, length.out = (length(cutTimes)))

cumInc_crizotinib_ipcw_unstab <-nonParametricCumInc( hazard1= hazardG_crizotinib_ipcw_unstab,
                                                     hazardD_crizotinib_ipcw_unstab)

ipcw_unstab_data <- bind_cols("HazardG_crizotinib"=hazardG_crizotinib_ipcw_unstab,
                                        "HazardD_crizotinib"=hazardD_crizotinib_ipcw_unstab,
                                        "CumInc_crizotinib"=cumInc_crizotinib_ipcw_unstab)%>%
  bind_cols(ipcw_unstab_data_brigatinib)


### STABILIZED
hazardG_crizotinib_ipcw_stab <- nonParametricCumHaz( df_ipcw_pp$weights_de_stab,
                                                     inputdata = df_ipcw_pp,
                                                     grp = 0,
                                                     outcomeGHS = TRUE)

hazardD_crizotinib_ipcw_stab <- rep(0, length.out = (length(cutTimes)))

cumInc_crizotinib_ipcw_stab <-nonParametricCumInc(hazard1= hazardG_crizotinib_ipcw_stab,
                                                  hazardD_crizotinib_ipcw_stab)

ipcw_stab_data<- bind_cols("HazardG_crizotinib"=hazardG_crizotinib_ipcw_stab,
                                      "HazardD_crizotinib"=hazardD_crizotinib_ipcw_stab,
                                      "CumInc_crizotinib"=cumInc_crizotinib_ipcw_stab)%>%
  bind_cols(ipcw_stab_data_brigatinib)

identical(ipcw_unstab_data_brigatinib,ipcw_stab_data_brigatinib)


# Risks under each treatment arm at 36 months of follow-up, risk difference and risk ratio

cumInc_brigatinib_ipcw_unstab_36 <- cumInc_brigatinib_ipcw_unstab[length(cutTimes)]
cumInc_brigatinib_ipcw_stab_36 <- cumInc_brigatinib_ipcw_stab[length(cutTimes)]

cumInc_crizotinib_ipcw_unstab_36 <- cumInc_crizotinib_ipcw_unstab[length(cutTimes)]
cumInc_crizotinib_ipcw_stab_36 <- cumInc_crizotinib_ipcw_stab[length(cutTimes)]

RD_unstab<- cumInc_brigatinib_ipcw_unstab_36-cumInc_crizotinib_ipcw_unstab_36
RD_stab<- cumInc_brigatinib_ipcw_stab_36-cumInc_crizotinib_ipcw_stab_36

RR_unstab<- cumInc_brigatinib_ipcw_unstab_36 / cumInc_crizotinib_ipcw_unstab_36
RR_stab<- cumInc_brigatinib_ipcw_stab_36 / cumInc_crizotinib_ipcw_stab_36


# Calculating RD, RR
direct_effect<- list("IPCW,unstabilized"=ipcw_unstab_data,"IPCW,stabilized"=ipcw_stab_data)%>%
  map(~mutate(.x,
              RR=cumInc_brigatinib_ipcw_unstab/cumInc_crizotinib_ipcw_unstab,
              RD=cumInc_brigatinib_ipcw_unstab-cumInc_crizotinib_ipcw_unstab
              ))%>%
  bind_rows(.id="IPCW type")

  
# Estimate RR and RD
direct_effect%>%
  select(`IPCW type`, CumInc_brigatinib,CumInc_crizotinib,RR,RD)%>%
  group_by(`IPCW type`)%>%
  filter(
    row_number()==36
         )%>%
  mutate(across(where(is.numeric),~round(.,2)))%>%
  ungroup()%>%
  knitr::kable()


# Plot 
direct_effect %>%
  select(`IPCW type`,CumInc_crizotinib,CumInc_brigatinib)%>%
  group_by(`IPCW type`)%>%
  mutate(
    time=row_number()-1
  )%>%
  pivot_longer(
    cols=c(CumInc_crizotinib,CumInc_brigatinib),
    names_to = c("cohort"),
    values_to = "cuminc_value"
  )%>%
  ggplot(aes(x=time,y=cuminc_value,color=cohort,fill=cohort))+
  geom_step(stat = "identity", size=0.6)+
  scale_y_continuous(limits = c(0,0.7))+
  scale_x_continuous(breaks = seq(0,36, by=6))+
  theme_classic(base_size = 14)+
  theme(
    text = element_text(family="x"),
    axis.title = element_text(size=14),
    axis.text = element_text(size=12),
    legend.position = c(0.85,0.55),
    legend.title = element_text(size=10),
    legend.text = element_text(size=8)
  )+
  scale_color_manual(values = c("#F95700FF","#00539CFF"),
                     labels=c("Brigatinib","Crizotinib"))+
  xlab("Time since randomization, months")+
  ylab("Risk of worsening in GHS (direct effect), proportion")+
  labs(color="Treatment arm")+
  facet_grid(rows=vars(`IPCW type`))




# Total effect estimation on GHS (Dudukina) -------------------------------------------
# Since I do not estimate the weights for LOFU but set them to 1 
# no need for Unstab and stab


total_effect_boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  # Calculate cumulative hazards and cumulative incidence in the exp arm
  
  hazardG_brigatinib <-
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 1,
                         outcomeGHS = TRUE)
  
  hazardD_brigatinib <- 
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 1,
                         outcomeGHS = FALSE)
  
  cumInc_brigatinib <-nonParametricCumInc(
    hazard1= hazardG_brigatinib,
    hazardD_brigatinib)
  
  data_brigatinib<- bind_cols("HazardG_brigatinib"=hazardG_brigatinib,
                                          "HazardD_brigatinib"=hazardD_brigatinib,
                                          "CumInc_brigatinib"=cumInc_brigatinib)
  
  
  # Calculate cumulative hazards and cumulative incidence in the control arm

  hazardG_crizotinib <-
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 0,
                         outcomeGHS = TRUE)
  
  hazardD_crizotinib <- 
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 0,
                         outcomeGHS = FALSE)
  
  cumInc_crizotinib <-nonParametricCumInc(
    hazard1= hazardG_crizotinib,
    hazardD_crizotinib)
  
  data<- bind_cols("HazardG_crizotinib"=hazardG_crizotinib,
                                          "HazardD_crizotinib"=hazardD_crizotinib,
                                          "CumInc_crizotinib"=cumInc_crizotinib)%>%
    bind_cols(data_brigatinib)
  
  
  # Risks under each treatment arm at 36 months of follow-up, risk difference and risk ratio
  
  cumInc_brigatinib_36 <- cumInc_brigatinib[length(cutTimes)]
  cumInc_crizotinib_36 <- cumInc_crizotinib[length(cutTimes)]
  RD<- cumInc_brigatinib_36-cumInc_crizotinib_36
  RR<- cumInc_brigatinib_36 / cumInc_crizotinib_36
  
  return(
    c(cumInc_brigatinib_36,
      cumInc_crizotinib_36,
      RD,
      RR
    ))
}

boot.robust_total<- function(data,indices){
  tryCatch({total_effect_boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)

final.results_total<- boot(data= df_ipcw_pp, statistic= boot.robust_total, R=1000) 

final_estimates<- final.results_total$t0
final_estimates


cumInc_brigatinib_36= round(final_estimates[1],2)
cumInc_crizotinib_36= round(final_estimates[2],2)
RD= round(final_estimates[3],2)
RR= round(final_estimates[4],2)
#
#
#
CI_cumInc_brigatinib_36 <-  boot.ci(final.results_total,conf=0.95,type="perc",index = 1)
CI_cumInc_crizotinib36  <- boot.ci(final.results_total,conf=0.95,type="perc",index =2)
CI_RD <- boot.ci(final.results_total,conf=0.95,type="perc",index = 3)
CI_RR <- boot.ci(final.results_total,conf=0.95,type="perc",index = 4)
# Briatinib:( 0.3285,  0.5000 ) 
# Crotinib: ( 0.3178,  0.4955 )  
# RR= 1.03  ( 0.755,  1.393 )
RR
CI_RR
#
#
# 
# Cumulative incidence curve on GHS (Dudukina) ----------------------------------------


# Calculate cumulative hazards and cumulative incidence in the exp arm

hazardG_brigatinib <-
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 1,
                       outcomeGHS = TRUE)

hazardD_brigatinib <- 
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 1,
                       outcomeGHS = FALSE)

cumInc_brigatinib <-nonParametricCumInc(
  hazard1= hazardG_brigatinib,
  hazardD_brigatinib)

data_brigatinib<- bind_cols("HazardG_brigatinib"=hazardG_brigatinib,
                            "HazardD_brigatinib"=hazardD_brigatinib,
                            "CumInc_brigatinib"=cumInc_brigatinib)


# Calculate cumulative hazards and cumulative incidence in the control arm

hazardG_crizotinib <-
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 0,
                       outcomeGHS = TRUE)

hazardD_crizotinib <- 
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 0,
                       outcomeGHS = FALSE)

cumInc_crizotinib <-nonParametricCumInc(
  hazard1= hazardG_crizotinib,
  hazardD_crizotinib)

data<- bind_cols("HazardG_crizotinib"=hazardG_crizotinib,
                 "HazardD_crizotinib"=hazardD_crizotinib,
                 "CumInc_crizotinib"=cumInc_crizotinib)%>%
  bind_cols(data_brigatinib)


# Risks under each treatment arm at 36 months of follow-up, risk difference and risk ratio

cumInc_brigatinib_36 <- cumInc_brigatinib[length(cutTimes)]
cumInc_crizotinib_36 <- cumInc_crizotinib[length(cutTimes)]
RD<- cumInc_brigatinib_36-cumInc_crizotinib_36
RR<- cumInc_brigatinib_36 / cumInc_crizotinib_36  
 


# Calculating RD, RR
total_effect<- list("total_effect"=data)%>%#,"IPCW,stabilized"=ipcw_stab_data
  map(~mutate(.x,
              RR=cumInc_brigatinib/cumInc_crizotinib,
              RD=cumInc_brigatinib-cumInc_crizotinib
  ))%>%
  bind_rows(.id="Effect type")


total_effect%>%
  select(CumInc_brigatinib,CumInc_crizotinib,RR,RD)%>%
  filter(
    row_number()==37
  )%>%
  mutate(across(where(is.numeric),~round(.,2)))%>%
  ungroup()%>%
  knitr::kable()


# Plot 
total_effect %>%
  select(CumInc_crizotinib,CumInc_brigatinib)%>% #`IPCW type`,
  #group_by(`IPCW type`)%>%
  mutate(
    time=row_number()-1
  )%>%
  pivot_longer(
    cols=c(CumInc_crizotinib,CumInc_brigatinib),
    names_to = c("cohort"),
    values_to = "cuminc_value"
  )%>%
  ggplot(aes(x=time,y=cuminc_value,color=cohort,fill=cohort))+
  geom_step(stat = "identity", size=0.6)+
  scale_y_continuous(limits = c(0,0.7))+
  scale_x_continuous(breaks = seq(0,36, by=6))+
  theme_classic(base_size = 14)+
  theme(
    text = element_text(family="x"),
    axis.title = element_text(size=14),
    axis.text = element_text(size=12),
    legend.position = c(0.85,0.35),
    legend.title = element_text(size=10),
    legend.text = element_text(size=8)
  )+
  scale_color_manual(values = c("#F95700FF","#00539CFF"),
                     labels=c("Brigatinib","Crizotinib"))+
  xlab("Time since randomization, months")+
  ylab("Risk of worsening in GHS (total effect), proportion")+
  labs(color="Treatment arm")
  #facet_grid(rows=vars(`IPCW type`))

# RR= 1.03
#
#
#
# Total effect on discontinuation (Dudukina)----------------------------------------------

# We will use the hazards obtained for the total effect, from the previous section.

total_effect_disc_boot<- function(data, indices){
  
  ## Step 1: Generated bootstrap data, dd
  
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  hazardG_brigatinib <-
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 1,
                         outcomeGHS = TRUE)
  
  hazardD_brigatinib <- 
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 1,
                         outcomeGHS = FALSE)
  
  cumInc_brigatinib_comp <-
    nonParametricCumInc(hazardD_brigatinib, hazardG_brigatinib, competing = TRUE)
  
  
  hazardG_crizotinib <-
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 0,
                         outcomeGHS = TRUE)
  
  hazardD_crizotinib <- 
    nonParametricCumHaz( dd$weights_cens,
                         inputdata = dd,
                         grp = 0,
                         outcomeGHS = FALSE)

  
  
  cumInc_crizotinib_comp <-
    nonParametricCumInc(hazardD_crizotinib, hazardG_crizotinib, competing = TRUE)
  
  
  # Risks under each treatment arm at 60 months of follow-up, risk difference and risk ratio
  
  cumInc_brigatinib_comp_36 <- cumInc_brigatinib_comp[length(cutTimes)] 
  cumInc_crizotinib_comp_36 <- cumInc_crizotinib_comp[length(cutTimes)]
  RD_comp <- cumInc_brigatinib_comp_36 - cumInc_crizotinib_comp_36
  RR_comp <- cumInc_brigatinib_comp_36 / cumInc_crizotinib_comp_36
  
  return(c(cumInc_brigatinib_comp_36,
           cumInc_crizotinib_comp_36,
           RD_comp,
           RR_comp))
}

boot.robust_totaldisc<- function(data,indices){
  tryCatch({total_effect_disc_boot(data,indices)}, error= function(e){NA})
}

set.seed(7288)

final.results_total_disc<- boot(data= df_ipcw_pp, statistic= boot.robust_totaldisc, R=1000) 

final_estimates<- final.results_total_disc$t0
final_estimates

cumInc_brigatinib_comp_36 = round(final_estimates[1],2)
cumInc_crizotinib_comp_36= round(final_estimates[2],2)
RD_comp<- round(final_estimates[3],2)
RR_comp<- round(final_estimates[4],2)

CI_cumInc_brigatinib_comp_36<- boot.ci(final.results_total_disc,conf=0.95,type="perc",index = 1)
CI_cumInc_crizotinib_comp_36<- boot.ci(final.results_total_disc,conf=0.95,type="perc",index = 2)
CI_RD_comp<- boot.ci(final.results_total_disc,conf=0.95,type="perc",index = 3)
CI_RR_comp<- boot.ci(final.results_total_disc,conf=0.95,type="perc",index = 4)
#95%   ( 0.2206,  0.3835 )  
#95%   ( 0.4752,  0.6471 ) 
#95%   ( 0.3830,  0.7175 )
RR_comp
CI_RR_comp





# Cumulative incidence curve on discontinuation (Dudukina)-----------------------------------------

hazardG_brigatinib <-
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 1,
                       outcomeGHS = TRUE)

hazardD_brigatinib <- 
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 1,
                       outcomeGHS = FALSE)

cumInc_brigatinib_comp <-
  nonParametricCumInc(hazardD_brigatinib, hazardG_brigatinib, competing = TRUE)



hazardG_crizotinib <-
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 0,
                       outcomeGHS = TRUE)

hazardD_crizotinib <- 
  nonParametricCumHaz( df_ipcw_pp$weights_cens,
                       inputdata = df_ipcw_pp,
                       grp = 0,
                       outcomeGHS = FALSE)



cumInc_crizotinib_comp <-
  nonParametricCumInc(hazardD_crizotinib, hazardG_crizotinib, competing = TRUE)


data_comp<- bind_cols("CumInc_brigatinib"=cumInc_brigatinib_comp,
                      "CumInc_crizotinib"=cumInc_crizotinib_comp)


# Risks under each treatment arm at 60 months of follow-up, risk difference and risk ratio

cumInc_brigatinib_comp_36 <- cumInc_brigatinib_comp[length(cutTimes)] 
cumInc_crizotinib_comp_36 <- cumInc_crizotinib_comp[length(cutTimes)]
RD_comp <- cumInc_brigatinib_comp_36 - cumInc_crizotinib_comp_36
RR_comp <- cumInc_brigatinib_comp_36 / cumInc_crizotinib_comp_36


# Calculating RD, RR
total_effect_comp<- list("total_effect_comp"= data_comp)%>%
  map(~mutate(.x,
              RR=cumInc_brigatinib_comp/cumInc_crizotinib_comp,
              RD=cumInc_brigatinib_comp-cumInc_crizotinib_comp
  ))%>%
  bind_rows(.id="Effect type")


total_effect_comp%>%
  select(CumInc_brigatinib,CumInc_crizotinib,RR,RD)%>%
  filter(
    row_number()==36
  )%>%
  mutate(across(where(is.numeric),~round(.,2)))%>%
  ungroup()%>%
  knitr::kable()


# Plot 
total_effect_comp %>%
  select(CumInc_crizotinib,CumInc_brigatinib)%>%
  mutate(
    time=row_number()-1
  )%>%
  pivot_longer(
    cols=c(CumInc_crizotinib,CumInc_brigatinib),
    names_to = c("cohort"),
    values_to = "cuminc_value"
  )%>%
  ggplot(aes(x=time,y=cuminc_value,color=cohort,fill=cohort))+
  geom_step(stat = "identity", size=0.6)+
  scale_y_continuous(limits = c(0,0.7))+
  scale_x_continuous(breaks = seq(0,36, by=6))+
  theme_classic(base_size = 14)+
  theme(
    text = element_text(family="x"),
    axis.title = element_text(size=14),
    axis.text = element_text(size=12),
    legend.position = c(0.85,0.30),
    legend.title = element_text(size=10),
    legend.text = element_text(size=8)
  )+
  scale_color_manual(values = c("#F95700FF","#00539CFF"),
                     labels=c("Brigatinib","Crizotinib"))+
  xlab("Time since randomization, months")+
  ylab("Risk of treatment discontinuation (total effect), proportion")+
  labs(color="Treatment arm")


# RR= 0.52


# Combined total effects on GHS and Discontinuation -----------------------------

total_effect %>%
  mutate(
    `Total effect`= "GHS"
  )%>%
  bind_rows(total_effect_comp)%>%
  mutate(
    `Total effect`=if_else(is.na(`Total effect`), "Treatment_discontinuation", `Total effect`),
    `Total effect`=factor(`Total effect`, levels=c("GHS","Treatment_discontinuation"))
  )%>%
  select(`Effect type`, CumInc_crizotinib,CumInc_brigatinib,`Total effect`)%>%
  #filter(`IPCW type`=="IPCW,stabilized")%>%
  group_by(`Total effect`)%>%
  mutate(
    time=row_number()-1
  )%>%
  ungroup()%>%
  pivot_longer(
    cols=c(CumInc_crizotinib,CumInc_brigatinib),
    names_to = c("cohort"),
    values_to = "cuminc_value"
  )%>%
  ggplot(aes(x= time, y=cuminc_value,color=cohort,fill=cohort,linetype=`Total effect`))+
  geom_step(stat = "identity", size=0.6)+
  #geom_step(stat = "identity")+
  scale_linetype_manual(values = c("GHS"="solid","Treatment_discontinuation"="dotted"))+  
  scale_y_continuous(limits = c(0,0.7))+
  scale_x_continuous(breaks = seq(0,36, by=6))+
  theme_classic(base_size = 14)+
  #theme_minimal(base_size = 13, base_family = "Roboto")+
  theme(
   text = element_text(family="x"),
   axis.title = element_text(size=14),
   axis.text = element_text(size=12),
   legend.position = c(0.85,0.20),
   legend.title = element_text(size=10),
   legend.text = element_text(size=8)
   )+
  scale_color_manual(values = c("#F95700FF","#00539CFF"),
                    labels=c("Brigatinib","Crizotinib"))+
  #scale_color_brewer(palette = "Accent", breaks=c("CumInc_crizotinib","CumInc_brigatinib"),
   #                  labels= c("Crizotinib","Brigatinib"),guide = guide_legend(reverse = F))+
  xlab("Time since randomization, months")+
  ylab("Risk, proportion")+
  labs(color="Treatment arm",linetype="Total effect")#+
#facet_grid(rows=vars(`IPCW type`))

class(LL$Effect)
## Extras: Separable effects------------------------------------------------------------

#Following equation (11) from [Stensrud et al. Journal of the American Statistical Association. 2020](https://www.tandfonline.com/doi/full/10.1080/01621459.2020.1765783)
#To this matter, we will use the long format data set prepared before: `df_ipcw_pp`. 
#Make one extra copy of the exposure `plannedtrt`, named `Oplannedtrt`, to be used in the hazard of death due to other causes.

df_ipcw_pp$Oplannedtrt <- df_ipcw_pp$plannedtrt


# Fit conditional pooled logistic regression models

plrFitG <-
  glm(
    ghstd ~ plannedtrt*(time + I(time ^ 2)+ I(time ^ 3)) + SEX + RACEGR1 + DIAGINITGR3 + ECOGGR1 + 
      ecogtdGR1 + progtd + PRRADYN + icprogtd + iccresponsetd,
    data = df_ipcw_pp,
    family = binomial()
  )
summary(plrFitG)


plrFitO <-
  glm(
    discontd ~ Oplannedtrt * (time + I(time ^ 2) + I(time ^ 3)) + SEX + RACEGR1  + ECOGGR1 + 
      ecogtdGR1 + progtd + icprogtd ,
    data = df_ipcw_pp,
    family = binomial()
  )
summary(plrFitO)

# Create three copies of the data. 

# Data set construction where Ay and Ad = 1

baseline <- df_ipcw_pp[df_ipcw_pp$time == 0, ]

n <- length(unique(df_ipcw_pp$id))

treated <-
  baseline[rep(1:n, each = length(cutTimes)), ] #One row for each time

treated$time <- rep(cutTimes, n)

treated$plannedtrt <- 1

treated$Oplannedtrt <- 1



#Data set construction where Ay and Ad = 0


placebo <-
  baseline[rep(1:n, each = length(cutTimes)), ] #One row for each time

placebo$time <- rep(cutTimes, n)

placebo$plannedtrt <- 0

placebo$Oplannedtrt <- 0


# Data set construction where Ay = 1, Ad = 0

treatAy <-
  baseline[rep(1:n, each = length(cutTimes)), ]

treatAy$time <- rep(cutTimes, n)

treatAy$plannedtrt <- 1

treatAy$Oplannedtrt <- 0


# Calculate hazards for each time interval in the three cloned data sets


## For Ay = 1 and Ad = 1

treated$hazardG <-
  predict(plrFitG, newdata = treated, type = 'response')

treated$hazardO <-
  predict(plrFitO, newdata = treated, type = 'response')

treated$s <- (1 - treated$hazardG) * (1 - treated$hazardO)

## For Ay = 0, Ad = 0

placebo$hazardG <-
  predict(plrFitG, newdata = placebo, type = 'response')

placebo$hazardO <-
  predict(plrFitO, newdata = placebo, type = 'response')

placebo$s <- (1 - placebo$hazardG) * (1 - placebo$hazardO)

## For Ay = 1, Ad = 0

treatAy$hazardG <-
  predict(plrFitG, newdata = treatAy, type = 'response')

treatAy$hazardO <-
  predict(plrFitO, newdata = treatAy, type = 'response')

treatAy$s <- (1 - treatAy$hazardG) * (1 - treatAy$hazardO)



# Calculate weights for censoring for lost to follow-up


plrFitC <-
  glm(
    lofutd ~ Oplannedtrt* (time + I(time ^ 2) + I(time ^ 3)),
    data = df_ipcw_pp,
    family = binomial()
  )

predC <- 1 - predict(plrFitC, newdata = df_ipcw_pp, type = 'response')

# Create a new data frame with predicted hazard estimates from treated and 
weightFrame <-
  data.frame(
    time = treated$time,
    id = treated$id,
    predOa1 = (1 - placebo$hazardO),
    predOa0 = (1 - treated$hazardO)
  )

compWeightsO <-
  merge(df_ipcw_pp,
        weightFrame,
        by = c('id', 'time'),
        all.x = TRUE, sort = FALSE)

predOa0 <- compWeightsO$predOa0

predOa1 <- compWeightsO$predOa1

cum_pred_O_0 <-
  unlist(aggregate(predOa0 ~ compWeightsO$id, FUN = cumprod)$predOa0,
         use.names = F) #unlist because aggregate creates list

cum_pred_O_1 <-
  unlist(aggregate(predOa1 ~ compWeightsO$id, FUN = cumprod)$predOa1,
         use.names = F) #unlist because aggregate creates list

cum_pred_C <-
  unlist(aggregate(predC ~ compWeightsO$id, FUN = cumprod)$predC,
         use.names = F) #unlist because aggregate creates list

ipw_d <- rep(NA, length.out = length(cum_pred_C))

# index time zeros

t0 <- df_ipcw_pp$ghstd == 0

ipw_d <- cum_pred_O_1 / cum_pred_O_0

ipw_d <- cum_pred_O_1 / cum_pred_O_0

ipw_cens <- 1 / cum_pred_C

ipw_sep_eff <- ipw_d / cum_pred_C
summary(ipw_sep_eff)


# Last, we will use the function `discrete_cuminc_prost`, from the `utility_functions` script available in this repository.

discrete_cuminc_prost <- function(weight_vector, inputdata, grp=0, outcome_y=TRUE,follow_up=1:max_time){
  event_vec <- rep(NA, length.out=length(follow_up))
  counter <- 1 
  # count number of individuals in grp (that is, we cound those who were present at baseline)
  n_grp <- sum(inputdata$time==0 & inputdata$plannedtrt==grp)
  for(i in follow_up){
    if(outcome_y){
      indices <- inputdata$time==i & inputdata$plannedtrt == grp & inputdata$lofutd==0 & inputdata$discontd==0 
      eventIndicator <- indices & inputdata$ghstd==1 
    }else{
      indices <- inputdata$time==i & inputdata$plannedtrt == grp & inputdata$lofutd==0  
      eventIndicator <- indices &  inputdata$discontd==1
    }
    event_vec[counter] <- sum(weight_vector[eventIndicator]) / n_grp
    counter <- counter+1
  }
  output_cuminc <- cumsum(event_vec)
  return(output_cuminc)
}



cumIncTreatAyIPW <-
  discrete_cuminc_prost(ipw_sep_eff, df_ipcw_pp, grp = 1, follow_up = cutTimes)

cumIncTreatedIPW <-
  discrete_cuminc_prost(ipw_cens, df_ipcw_pp, grp = 1, follow_up = cutTimes)

cumIncPlaceboIPW <-
  discrete_cuminc_prost(ipw_cens, df_ipcw_pp, grp = 0, follow_up = cutTimes)


estimatesFullData <-
  data.frame(cumIncTreatedIPW, cumIncTreatAyIPW, cumIncPlaceboIPW)

knitr::kable(round(estimatesFullData[36,], 2))



# Cumulative incidence curves

plot(cutTimes,cumIncTreatedIPW, type="s",ylim=c(0,1), ylab="Cumulative incidence", 
     xlab="Months",lty=1,lwd=1,xlim=c(0,40))
lines(cutTimes,cumIncPlaceboIPW, type="s",col=2,ylim=c(0,1),lwd=1,lty=1)
lines(cutTimes,cumIncTreatAyIPW, type="s",col=3,ylim=c(0,1),lwd=1,lty=1)
legend(x=0,y=1, c(expression('Pr('*'Y'['k+1']^{"a"*'=1'} *'=1' * ')' ),expression('Pr('*'Y'['k+1']^{"a"['Y']*'=1' * ' , ' * "a"['D']*'=0'} *'=1' * ')' ),expression('Pr('*'Y'['k+1']^{"a"*'=0'} *'=1' * ')' )),bty = "n",
       col=c(1,3,2), lty=c(1,1,1),cex=1,pt.cex=1,lwd=1)


### [Go to: Data cleaning and setup here](https://palolili23.github.io/SER_competing_events_workshop/R/index.html)

### [Go to: Direct, total and separable effects, using G-formula](https://palolili23.github.io/SER_competing_events_workshop//R/gform.html)

### [Go to github repository](https://github.com/palolili23/SER_competing_events_workshop/)

# References
# Young JG, Stensrud MJ, Tchetgen Tchetgen EJ, Hernán MA. A causal framework for classical statistical estimands in failure time settings with competing events. Statistics in Medicine 2020. [Paper link](https://onlinelibrary.wiley.com/doi/abs/10.1002/sim.8471) [Code](https://github.com/CausalInference/CompetingEvents_Young_SIM_2020)
# Stensrud MJ, Young JG, Didelez V, Robins JM, Hernán MA. Separable Effects for Causal Inference in the Presence of Competing Events. Journal of the American Statistical Association 2022. [Paper link](https://www.tandfonline.com/doi/full/10.1080/01621459.2020.1765783)
# Rojas-Saunero LP, Young JG, Didelez V, Ikram MA, Swanson SA. Considering questions before methods in dementia research with competing events and causal goals. American Journal of Epidemiology. 2023. [Paper link](https://academic.oup.com/aje/advance-article/doi/10.1093/aje/kwad090/7120022) [Code](https://github.com/palolili23/competing_risks_dementia)
