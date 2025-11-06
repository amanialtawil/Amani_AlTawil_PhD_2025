# Author: Amani Tawil
# Date: December 2023
# Trial: Takeda Trial_AP26113-13-301
# Method: ITT 
# Data sets: df_ipcw (person-time format) & baseline (wide)
#
#
#
# Set Working directory---------------------------------------------------------

setwd("V:\\R_files_Amani\\treatment_switching")
getwd()
dir()
#
#
#
# Load datasets-----------------------------------------------------------------

options("install.lock"=FALSE)
load("df_ipcw.Rda")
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
#
#
#
#-------------------------------------------------------------------------------
# Section I: ITT Analysis ------------------------------------------------------
#-------------------------------------------------------------------------------

# Helper function which generates bootstrap data--------------------------------

create_bootstrap_data <- function(data){
  # Selecting which IDs are included in the bootstrap sample
  n_ids <- length(unique(df_ipcw$id))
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

# Unadjusted ITT ---------------------------------------------------------------
#
#
# Note: Run the above function "create_bootstrap_data"

analyses.boot<- function(data, indices){
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  
  # Cox proportional hazard model
  itt.cox <- coxph(Surv(time, time+1,deathtd) ~ plannedtrt + cluster(id), 
                   data = dd, method='breslow') 
  
  ### HR
  HR<- exp(coef(itt.cox))[1]
  
  
  # Pooled logistic regression (dHR, cHR, RR)
  itt.logit<- glm(deathtd ~ time + time2 + plannedtrt,
                  data = dd, family= binomial(link = 'logit'))
  
  ### dHR
  dHR<- exp(coef(itt.logit))[4]
  ### cHR and RR
  dd$prob<- 1-predict(itt.logit, newdata=dd, type="response") # prob: survival probability
  dd_1<- dd%>%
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
  kmfit<- survfit(Surv(time, time+1,deathtd) ~ plannedtrt, data = dd)
  
  ### cHR
  S0<- summary(kmfit, times=k, extend=T)$surv[1]
  S1<- summary(kmfit, times=k, extend=T)$surv[2]
  cHR_km<- log(S1)/log(S0)
  
  ### RR
  R0_km<- 1-summary(kmfit, times = k)$surv[1]
  R1_km<- 1-summary(kmfit, times = k)$surv[2]
  RD_km<- R1_km-R0_km
  RR_km<- R1_km/R0_km
  
  ### Surv. prob in control
  p0_12<- summary(kmfit, times=12, extend=T)$surv[1]
  p0_24<- summary(kmfit, times=24, extend=T)$surv[1]
  p0_36<- summary(kmfit, times=36, extend=T)$surv[1]
  p0_48<- summary(kmfit, times=48, extend=T)$surv[1]
  
  ### Surv. prob in exp
  p1_12<- summary(kmfit, times=12, extend=T)$surv[2]
  p1_24<- summary(kmfit, times=24, extend=T)$surv[2]
  p1_36<- summary(kmfit, times=36, extend=T)$surv[2]
  p1_48<- summary(kmfit, times=48, extend=T)$surv[2]
  
  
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
           p0_12,
           p0_24,
           p0_36,
           p0_48,
           p1_12,
           p1_24,
           p1_36,
           p1_48))
} 


boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

set.seed(7268)
final.results<- boot(data= df_ipcw, statistic= boot.robust, R=1000) 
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
# replicates: 
unadjuted_ITT_table3<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,cHR_km,RR_km),
  LL= c(0.5184,0.5105,0.5124,0.5921,0.5080,0.5869),
  UL= c(1.2230,1.2241,1.2227,1.1712,1.2809,1.2132)
)
unadjuted_ITT_table3[,sapply(unadjuted_ITT_table3, is.numeric)]<- round(unadjuted_ITT_table3[,sapply(unadjuted_ITT_table3, is.numeric)],2)
write.csv(unadjuted_ITT_table3,file="unadjuted_ITT_table3.csv",row.names = T)
#
#
#
# survival prob in control
p0_12<- round(final.results$t0[[10]],2)
conf_interval_p0_12<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 10)
p0_24<- round(final.results$t0[[11]],2)
conf_interval_p0_24<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 11)
p0_36<-round(final.results$t0[[12]],2)
conf_interval_p0_36<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 12)
p0_48<-round(final.results$t0[[13]],2)
conf_interval_p0_48<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 13)
#
# survival prob in exp
p1_12<- round(final.results$t0[[14]],2)
conf_interval_p1_12<-boot.ci(final.results, conf = 0.95, type = "perc", index = 14) 
p1_24<- round(final.results$t0[[15]],2)
conf_interval_p1_24<- boot.ci(final.results, conf = 0.95, type = "perc", index = 15)
p1_36<-round(final.results$t0[[16]],2)
conf_interval_p1_36<- boot.ci(final.results, conf = 0.95, type = "perc", index = 16)
p1_48<-round(final.results$t0[[17]],2)
conf_interval_p1_48<- boot.ci(final.results, conf = 0.95, type = "perc", index = 17)
#
#
#
itt_kmprob<- data.frame(
  time= c("12","24","36","48"),
  crizotinib= c(p0_12 ,p0_24,p0_36,p0_48),
  ll_crizotinib= c(0.8087,0.6566,0.5903,0.5029),
  ul_crizotinib= c(0.9225,0.8134 ,0.7565 ,0.6857),
  brigatinib=c(p1_12,p1_24,p1_36,p1_48),
  ll_brigatinib= c(0.7861,0.6794,0.6255,0.5562),
  ul_brigatinib= c(0.9127,0.8351,0.7894,0.7482)
)
itt_kmprob[,sapply(itt_kmprob, is.numeric)]<- round(itt_kmprob[,sapply(itt_kmprob, is.numeric)],2)*100
write.csv(itt_kmprob,file="itt_kmprob.csv",row.names = T)
#
#
#
#-------------------------------------------------------------------------------

# ITT: KM Survival Plot---------------------------------------------------------

windowsFonts(x=windowsFont("Arial"))
kmfit<- survfit(Surv(time, time+1,deathtd) ~ plannedtrt, data = df_ipcw)
survplot_itt<- ggsurvplot(fit=kmfit,
                          data=df_ipcw, # baseline # df_ipcw
                          #title="Kaplan-Meier plot for overall survival in the intention-to-treat population",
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
                          font.family="x", # size of base 
                          risk.table = F,  #"nrisk_cumevents",
                          fun="pct",       # plot cumulative incidence,
                          surve.scale='percent',
                          cumevents = F,
                          risk.table.height=0.13,
                          risk.table.y.text.col=T,
                          risk.table.y.text=F,
                          fontsize=4,    # data size in table
                          font.title=9,  # size of table title
                          legend=c(0.15,0.65), # position of legend
                          palette = c("#00539CFF","#F95700FF"),
                          tables.theme = clean_theme())

#plot.margin = c(top, right, bottom, left)
survplot_itt$plot<- survplot_itt$plot +
  theme(plot.margin = unit(c(10,20,10,30),"points"))

#plot.margin = c(top, right, bottom, left)
# survplot_itt$table<- survplot_itt$table +
#   theme(
#     plot.title = element_text(size=12,color="black", hjust=-0.049),
#     plot.margin = unit(c(2,20,0,30),"points"))

# add text to plot
survplot_itt$plot<- survplot_itt$plot + 
  ggplot2::annotate(
    "text",
    x=Inf, y=Inf,
    vjust=3, hjust=1.2,
    label="cHR 0.82 (95% CI 0.51,1.22) \n RR 0.86 (95% CI 0.59,1.17)" ,      
    size=4)

survplot_itt
# Save as pdf: 6x8
#
#
#
#-------------------------------------------------------------------------------

# Strata adjusted ITT ----------------------------------------------------------

# Note: Run helper function "create_bootstrap_data"

analyses.boot<- function(data, indices){
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  
  # Cox proportional hazard model
  itt.cox <- coxph(Surv(time, time+1,deathtd) ~ plannedtrt + cluster(id) + STRATRAN, 
                   data = dd, method='breslow') 
  
  ### HR
  HR<- exp(coef(itt.cox))[1]
  
  
  # Pooled logistic regression
  itt.logit<- glm(deathtd ~ time + time2 + plannedtrt + STRATRAN,
                  data = dd, family= binomial(link = 'logit'))
  
  ### dHR
  dHR<- exp(coef(itt.logit))[4]
  
  ### cHR and RR
  dd$prob<- 1-predict(itt.logit, newdata=dd, type="response") # prob: survival probability
  dd_1<- dd%>%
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
  
  # Return results
  return(c(HR,
           dHR,
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)]))
} 


boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

n_ids <- length(unique(df_ipcw$id))
set.seed(7268)
final.results<- boot(data= df_ipcw, statistic= boot.robust, R=1000) 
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
#
#
#
strata_adjuted_ITT_table3<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,NA,NA),
  LL= c(0.4981,0.4880,0.5561,0.6289,NA,NA),
  UL= c(1.2091,1.2118,1.3674,1.2872,NA,NA)
)
strata_adjuted_ITT_table3[,sapply(strata_adjuted_ITT_table3, is.numeric)]<- 
  round(strata_adjuted_ITT_table3[,sapply(strata_adjuted_ITT_table3, is.numeric)],2)
write.csv(strata_adjuted_ITT_table3,file="strata_adjuted_ITT_table3.csv",row.names = T) 
#
#
#
#-------------------------------------------------------------------------------

# Baseline adjusted ITT --------------------------------------------------------

# Note: Run helper function "create_bootstrap_data"

analyses.boot<- function(data, indices){
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  
  # Cox proportional hazard model 
  itt.cox <- coxph(Surv(time, time+1,deathtd) ~ plannedtrt + cluster(id) + STRATRAN + SEX + AGE +
                     RACEGR1 + SMKHISGR1 + LIASE + ECOGGR1 + MICNSFL + DIAGINITGR3 +
                     PRRADYN, 
                   data = dd, method='breslow') 
  
  ### HR
  HR<- exp(coef(itt.cox))[1]
  
  
  # Pooled logistic regression
  itt.logit<- glm(deathtd ~ time + time2 + plannedtrt + STRATRAN + SEX + AGE +
                    RACEGR1 + SMKHISGR1 + LIASE + ECOGGR1 + MICNSFL + DIAGINITGR3 +
                    PRRADYN,
                  data = dd, family= binomial(link = 'logit'))
  
  ### dHR
  dHR<- exp(coef(itt.logit))[4]
  
  ### cHR and RR
  dd$prob<- 1-predict(itt.logit, newdata=dd, type="response") # prob: survival probability
  dd_1<- dd%>%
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
  
  # Return results
  return(c(HR,
           dHR,
           wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)]))
} 


boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

n_ids <- length(unique(df_ipcw$id))
set.seed(7268)
final.results<- boot(data= df_ipcw, statistic= boot.robust, R=1000) 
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
#
#
#
baseline_adjuted_ITT_table3<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(HR,dHR,cHR,RR,NA,NA),
  LL= c(0.4419,0.4363,0.2977,0.3518,NA,NA),
  UL= c(1.3208,1.3312,1.7597,1.6505 ,NA,NA)
)
baseline_adjuted_ITT_table3[,sapply(baseline_adjuted_ITT_table3, is.numeric)]<- 
  round(baseline_adjuted_ITT_table3[,sapply(baseline_adjuted_ITT_table3, is.numeric)],2)
write.csv(baseline_adjuted_ITT_table3,file="baseline_adjuted_ITT_table3.csv",row.names = T) 
#------------------------
#
#
#
# Marginal Baseline adjusted ITT -----------------------------------------------
#
#
# Note: Run helper function "create_bootstrap_data"

analyses.boot<- function(data, indices){
  if (identical(indices, 1:length(indices))){
    dd <- data
  } else {
    dd <- create_bootstrap_data(data)
  }
  
  itt.logit<- glm(deathtd ~ time + time2 + plannedtrt + STRATRAN + SEX + AGE +
                     RACEGR1 + SMKHISGR1 + LIASE + ECOGGR1 + MICNSFL + 
                    DIAGINITGR3 + PRRADYN, data = dd, family=binomial())
  
  allbrigatinib<- dd
  allbrigatinib<- allbrigatinib%>%
    dplyr::arrange(id,time)%>%
    dplyr::mutate(plannedtrt=1)
  allbrigatinib$prob<- 1-predict(itt.logit, newdata=allbrigatinib, type='response')
  allbrigatinib<- allbrigatinib%>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      s=cumprod(prob)# create survival by taking cumulative product by individual
    )

  allcrizotinib<- dd
  allcrizotinib<- allcrizotinib%>%
    dplyr::arrange(id,time)%>%
    dplyr::mutate(plannedtrt=0)
  allcrizotinib$prob<- 1-predict(itt.logit, newdata=allcrizotinib, type='response')
  allcrizotinib<- allcrizotinib %>%
    dplyr::arrange(id,time)%>%
    dplyr::group_by(id)%>%
    dplyr::mutate(
      s=cumprod(prob)
    ) 
  
  botharms_new<- dplyr::bind_rows(allbrigatinib, allcrizotinib)
  botharms_new<- botharms_new[,c('s','plannedtrt','time')]
  
  results_new<- botharms_new%>%
    dplyr::group_by(time, plannedtrt)%>%
    dplyr::summarize(mean_survival=mean(s))
  # edit t to t+1
  results_new<- results_new%>%
    dplyr::ungroup()%>%
    dplyr:: mutate(
      time=time+1
    )
  results_new<- dplyr::bind_rows(c(time=0,plannedtrt= 0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results_new )
  results_new$plannedtrtf<- factor(results_new$plannedtrt,labels=c("Crizotinib","Brigatinib"))
  
  wide_results<- reshape2::dcast(results_new, time ~ plannedtrtf,value.var = 'mean_survival')
  wide_results<- wide_results%>%
    mutate(
      risk0=(1-Crizotinib),
      risk1=(1-Brigatinib),
      RD= (1-Brigatinib)-(1-Crizotinib),
      cHR= log(Brigatinib)/log(Crizotinib),
      RR=(1-Brigatinib)/(1-Crizotinib),
      s0=Crizotinib,
      s1=Brigatinib
    )
  
  # Return results
  return(c(wide_results$risk0[which(wide_results$time==k-1)],
           wide_results$risk1[which(wide_results$time==k-1)],
           wide_results$RD[which(wide_results$time==k-1)],
           wide_results$cHR[which(wide_results$time==k-1)],
           wide_results$RR[which(wide_results$time==k-1)],
           wide_results$s0[which(wide_results$time==12)],   
           wide_results$s0[which(wide_results$time==24)],   
           wide_results$s0[which(wide_results$time==36)],   
           wide_results$s0[which(wide_results$time==48)],   
           wide_results$s1[which(wide_results$time==12)],   
           wide_results$s1[which(wide_results$time==24)],   
           wide_results$s1[which(wide_results$time==36)],   
           wide_results$s1[which(wide_results$time==48)]
           ))
  
} 

boot.robust<- function(data,indices){
  tryCatch({analyses.boot(data,indices)}, error= function(e){NA})
}

n_ids <- length(unique(df_ipcw$id))
set.seed(7268)
final.results<- boot(data= df_ipcw, statistic= boot.robust, R=1000) 
final.results$t0

# Pooled logistic regression
cHR<- round(final.results$t0[[4]],2)
cHR
conf_interval_cHR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 4)
conf_interval_cHR
#
RR<- round(final.results$t0[[5]],2)
RR
conf_interval_RR <- boot.ci(final.results, conf = 0.95, type = "perc", index = 5)
conf_interval_RR
#
#
#
marginal_baseline_adjuted_ITT_table3<- data.frame(
  Method=  c("HR","dHR","cHR","RR","cHR_km","RR_km"),
  Estimate= c(NA,NA,cHR,RR,NA,NA),
  LL= c(NA,NA,0.5414,0.5869,NA,NA),
  UL= c(NA,NA,1.2509,1.2187,NA,NA)
)
marginal_baseline_adjuted_ITT_table3[,sapply(marginal_baseline_adjuted_ITT_table3, is.numeric)]<- 
  round(marginal_baseline_adjuted_ITT_table3[,sapply(marginal_baseline_adjuted_ITT_table3, is.numeric)],2)
write.csv(marginal_baseline_adjuted_ITT_table3,file="marginal_baseline_adjuted_ITT_table3.csv",row.names = T)
#
#
#
# survival prob in control
p0_12<- round(final.results$t0[[6]],2)
conf_interval_p0_12<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 6)
p0_24<- round(final.results$t0[[7]],2)
conf_interval_p0_24<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 7)
p0_36<-round(final.results$t0[[8]],2)
conf_interval_p0_36<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 8)
p0_48<-round(final.results$t0[[9]],2)
conf_interval_p0_48<-  boot.ci(final.results, conf = 0.95, type = "perc", index = 9)
#
# survival prob in exp
p1_12<- round(final.results$t0[[10]],2)
conf_interval_p1_12<-boot.ci(final.results, conf = 0.95, type = "perc", index = 10) 
p1_24<- round(final.results$t0[[11]],2)
conf_interval_p1_24<- boot.ci(final.results, conf = 0.95, type = "perc", index = 11)
p1_36<-round(final.results$t0[[12]],2)
conf_interval_p1_36<- boot.ci(final.results, conf = 0.95, type = "perc", index = 12)
p1_48<-round(final.results$t0[[13]],2)
conf_interval_p1_48<- boot.ci(final.results, conf = 0.95, type = "perc", index = 13)
#
#
#
survprob_itt_param<- data.frame(
  time= c("12","24","36","48"),
  crizotinib= c(p0_12 ,p0_24,p0_36,p0_48),
  ll_crizotinib= c(0.8244,0.7539,0.6939,0.5579),
  ul_crizotinib= c(0.9098,0.8606,0.8208,0.8297),
  brigatinib=c(p1_12 ,p1_24,p1_36,p1_48),
  ll_brigatinib= c(0.8536,0.7887,0.7299,0.6363),
  ul_brigatinib= c(0.9309,0.8936,0.8593,0.8532)
)
survprob_itt_param[,sapply(survprob_itt_param, is.numeric)]<- round(survprob_itt_param[,sapply(survprob_itt_param, is.numeric)],2)*100
write.csv(survprob_itt_param,file="survprob_itt_param.csv",row.names = T)
#
#
#
#-------------------------------------------------------------------------------

# ITT: ggplot_itt_standardized (Parametric) ------------------------------------

df_ipcw<- df_ipcw %>%
  mutate(
    plannedtrt_time= plannedtrt*time,
    plannedtrt_time2= plannedtrt*time2
  )

itt.logit3<- glm(deathtd ~ time + time2 + plannedtrt + STRATRAN + SEX + AGE +
                   RACEGR1 + SMKHISGR1 + LIASE + ECOGGR1 + MICNSFL + DIAGINITGR3 + PRRADYN, 
                 data = df_ipcw, family=binomial())

allbrigatinib<- df_ipcw
allbrigatinib<- allbrigatinib%>%
  dplyr::arrange(id,time)%>%
  dplyr::mutate(plannedtrt=1)
allbrigatinib$prob<- 1-predict(itt.logit3, newdata=allbrigatinib, type='response')
allbrigatinib<- allbrigatinib%>%
  dplyr::arrange(id,time)%>%
  dplyr::group_by(id)%>%
  dplyr::mutate(
    s=cumprod(prob)# create survival by taking cumulative product by individual
  )

allcrizotinib<- df_ipcw
allcrizotinib<- allcrizotinib%>%
  dplyr::arrange(id,time)%>%
  dplyr::mutate(plannedtrt=0)
allcrizotinib$prob<- 1-predict(itt.logit3, newdata=allcrizotinib, type='response')
allcrizotinib<- allcrizotinib %>%
  dplyr::arrange(id,time)%>%
  dplyr::group_by(id)%>%
  dplyr::mutate(
    s=cumprod(prob)
  ) 

botharms_new<- dplyr::bind_rows(allbrigatinib, allcrizotinib)
botharms_new<- botharms_new[,c('s','plannedtrt','time')]

results_new<- botharms_new%>%
  dplyr::group_by(time, plannedtrt)%>%
  dplyr::summarize(mean_survival=mean(s))
results_new<- results_new%>%
  dplyr::ungroup()%>%
  dplyr:: mutate(
    time=time+1
  )

results_new<- dplyr::bind_rows(c(time=0,plannedtrt= 0,mean_survival=1),c(time=0,plannedtrt=1,mean_survival=1),results_new )
results_new$plannedtrtf<- factor(results_new$plannedtrt,labels=c("Crizotinib","Brigatinib"))

results_plot<- results_new
results_plot$mean_survival<- results_plot$mean_survival*100

ggplot2<- ggplot(results_plot,aes(x=time,y=mean_survival))+
  geom_line(aes(colour=plannedtrtf))+
  geom_point(aes(colour=plannedtrtf))+
  xlab("Time after randomization (months)")+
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
ggplot2 + annotate("text", x=36,y=88,
                   label="cHR 0.84 (95% CI 0.54,1.25) \n RR 0.86 (95% CI 0.59,1.22)",
                   size=unit(4,"pt"))
#
#
#
