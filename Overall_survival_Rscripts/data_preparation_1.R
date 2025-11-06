# Author:Amani Tawil
# Date:June 2023
# Data: Takeda Trial_AP26113-13-301
# Aim: Preparing Data set for IPCW & g-foRmula
# Data sets: adtte

# Packages --------------------------
#install.packages("haven")
require(haven)
#
#
#
# Create datavector --------------------------
getwd()
setwd("V:\\R_files_Amani\\treatment_switching")
#
data.path<-"V:/AP26113-13-301/AP26113-13-301_IPD"
data.content <- dir(data.path)
#
obj.names.1 <- strsplit(data.content, "[.]")# split the elements of a character vector x into substrings, for e.g. changing from adae.sas7bdat to "ae" "sas7bdat"
obj.names.2 <- lapply(obj.names.1, function(x){x[[1]]})# lapply function that takes a function and do a loop, lapply(dataset, function(x){x[[1]]} ) take first part of the name
#
file.names<-unlist(obj.names.2)# unlist, change list into vector, from vertical to horizontal
datalength <- length(data.content)
#
datavector <- vector("list", datalength)# create a vector
for (iii in c(1:datalength)) datavector[[iii]] <- read_sas(paste(data.path,data.content[iii],sep="\\"))   
names(datavector)<-file.names
#
#
#
# adtte --------------------------
# Time to Event Analysis Data set
# For Overall survival, PFS & intracranial PFS analysis
adtte<-datavector[[(1:datalength)[names(datavector)=="adtte"]]]
length(unique(adtte$SUBJID)) # n= 275
#
# Relevel Brigatinib (Exp) to 1, Crizotinib (control) as 0
# Planned Treatment
adtte$TRTPN<- ifelse(adtte$TRTPN==1,1,
                     ifelse(adtte$TRTPN==2,0,adtte$TRTPN)) 
# Actual Treatment 
adtte$TRTAN<- ifelse(adtte$TRTAN==1,1,
                     ifelse(adtte$TRTAN==2,0,adtte$TRTAN))
#
#
#
# Prepare OS data set: Take only OS Parameter Code--------------------
adtte.os<- subset(adtte, adtte$PARAMCD=="OS") # n=275
os <- subset(adtte.os, adtte.os$ITTFL=="Y") # take ITT population = randomized 
#
# Create event variable from censoring
os$event <- 1-(os$CNSR) 
table(os$TRTPN, os$event)# 92 deaths: 51 in control, 41 in exp.
table(os$TRTPN, os$CNSR)# 183 censored: 87 in control, 96 in exp 
table(os$CNSDTDSC)# all censors are due to last date of contact
#
# Change time to death from months to days
os$AVAL <- os$AVAL*30.4375 
summary(os$AVAL)
summary_table<- by (os$AVAL, os$TRTPN,summary)
summary_table
# Add admin censoring time in days
os$admin <- 1803 # last pt out - first pt consent
#
# Add switching date: swtrtdt = Brigatinib start date when cross over flag is Yes 
os$swtrtdt <- ifelse(os$CROSPOFL == "N", NA, os$BRSTDTC)
os$swtrtdt <- as.Date(os$swtrtdt)
table(os$CROSPOFL, useNA = "always")# 65 pts crossed over from control to exp.
table(os$swtrtdt, useNA = "always") # 275-65 = 210 pts with NA dates 
#
# Add time to switch: ttxo = switching date - (start date+1)
os$ttxo <- as.numeric((os$swtrtdt) - (os$STARTDT)+1)
summary_table<- by (os$ttxo, os$TRTPN,summary)
summary_table
#
# Add switching indicator
os$xoind<- ifelse(os$CROSPOFL=="Y",1,0)
table(os$xoind,useNA = "always")
#
# Exp arm discontinuation
# Create discontinue experimental trt variable in pts: 1) in exp arm 2) in control arm & switch
class(os$BRSTDTC)
class(os$BRENDTC)
os$BRSTDTC<- as.Date(os$BRSTDTC)
os$BRENDTC <- as.Date(os$BRENDTC)
os$ttdisconexp<- ifelse(os$TRTPN==1,(os$BRENDTC - os$STARTDT)+1,
                      ifelse(os$TRTPN==0 & os$xoind== 1, (os$BRENDTC - os$STARTDT)+1, NA))
table(os$ttdisconexp, useNA = "always") # 74 NAs #control arm non switchers and 1 ID who did not take exp trt 
#
# Treatment discontinuation # P1
os$CRENDTC<- as.Date(os$CRENDTC)
os$CRSTDTC <- as.Date(os$CRSTDTC)
os$ttdiscontrt<- ifelse(os$TRTPN==1,(os$BRENDTC - os$STARTDT)+1,
                          ifelse(os$TRTPN==0, (os$CRENDTC - os$STARTDT)+1, NA))
table(os$ttdiscontrt, useNA = "always") # 2 NA that never started trt
#
#
#
# Select needed variables from os data set (including ID, baseline variables, trt, important dates, outcome variable )
# Age as a baseline covariate is not in the adtte data set (will take it from another data set)
os.g <- os[, c("SUBJID","DIAGINIT", "DIAGSTE","HISCLSE", "MICNSFL", "RACEGR1", "SEX", "SMKHIS", "ECOG","AGEGR1","ALKFDA","ICNSMTFL","PCHEMFL",
               "STRATRAN","TRTPN","TRTAN", "STARTDT","ADT","BRSTDTC","BRENDTC","ttdisconexp","CRSTDTC","CRENDTC","ttdiscontrt","xoind", "swtrtdt" ,"ttxo", 
               "event","AVAL", "CNSR","admin")]
#
# Rename columns
#library(plyr)
os.g <- plyr::rename(os.g, c("event"="deathind" ,"AVAL"="deathtime",
                                                          "CNSR"="censor","TRTPN"="plannedtrt","TRTAN"= "actualtrt", "ADT"="EOS"))
colnames(os.g)
#
#
#
# Prepare PFS dataset: Take all parameters (PARAM) related to progression (not only BIRC)--------------------
# Important: not suitable for analysis of primary endpoint
# needed to capture all types of progression to capture all switchers
adtte2 <- adtte
adtte2 <- subset(adtte2, PARAM == "BIRC Assessed Progression-free Survival (PFS)" | 
                   PARAM == "BIRC Assessed Progression-free Survival (PFS) Sensitivity Analysis 1" |
                   PARAM == "BIRC Assessed Progression-free Survival (PFS) Sensitivity Analysis 2" |
                   PARAM == "Investigator Assessed Progression-free Survival (PFS)" |
                   PARAM == "Investigator Assessed Progression-free Survival (PFS) Sensitivity Analysis 2" |
                   PARAM == "Investigator Assessed Progression-free Survival (PFS)  Sensitivity Analysis 1")

adtte2.prog <- NA
for (subj in unique(adtte2$USUBJID)) {
  ds.subset = adtte2[adtte2$USUBJID== subj,]
  if(min(ds.subset$CNSR)==0){
    ds.subset$prog <- 1
  } else{
    ds.subset$prog <- 0
  }
  
  adtte2.prog <- rbind(adtte2.prog, ds.subset)
  
}

pfs.analysis<- subset(adtte2.prog, adtte2.prog$PARAMCD=="BIRCPFS")
unique(pfs.analysis$SUBJID)# n=275
pfs.ITT <- subset(pfs.analysis, pfs.analysis$ITTFL=="Y")
pfs.ITT$event <- pfs.ITT$prog
table(pfs.ITT$event)# 208
table(pfs.ITT$event, pfs.ITT$TRTAN)# 45 versus 91
table(pfs.ITT$TRTPN)
summary_table<- by (pfs.ITT$AVAL, pfs.ITT$TRTPN,summary)
summary_table
#pfs.ITT$AVAL <- ifelse(pfs.ITT$event == 0, NA, pfs.ITT$AVAL)
#
#
#
# Select needed variables from pfs data set: ID, event indicator, time to progression
colnames(pfs.ITT)
pfs.g <- pfs.ITT[, c("SUBJID","event", "AVAL")]
colnames(pfs.g)[which(names(pfs.g)=="AVAL")]<- "progtime"
colnames(pfs.g)[which(names(pfs.g)=="event")]<- "progind"
#
# Change prog time from months to days # from SAP
pfs.g$progtime <- pfs.g$progtime*30.4375
summary(pfs.g$progtime)
#
#
#
# Merge OS & PFS dataset--------------------
merge.g <- merge(os.g, pfs.g, all.x = TRUE, by="SUBJID" )# nrow=275 ncol=32
colnames(merge.g)
#
merge.g.brig <- subset(merge.g, merge.g$plannedtrt==1)
merge.g.criz <- subset(merge.g, merge.g$plannedtrt==0)
#
table(merge.g.brig$progind,merge.g.brig$deathind)
table(merge.g.criz$progind,merge.g.criz$deathind)
#
#
#
# Time dependent variable 1: BIRC Intracranial Progression-free Survival (icPFS)--------------------
adtte.icpfs <- subset(adtte, adtte$PARAMN=="5")
icpfs.itt <- subset(adtte.icpfs, adtte.icpfs$ITTFL=="Y") # n=275
icpfs.itt$event <- 1-(icpfs.itt$CNSR) # Create event variable from censor 
table(icpfs.itt$TRTPN, icpfs.itt$event) # 110 events, 58 in control, 52 in exp.
# Select needed variables from icpfs.itt data set
icpfs.g <- icpfs.itt [, c("SUBJID","event", "AVAL")]
colnames(icpfs.g)[which(names(icpfs.g)=="AVAL")]<- "icprogtime"
colnames(icpfs.g)[which(names(icpfs.g)=="event")]<- "icprogind"
icpfs.g$icprogtime <- icpfs.g$icprogtime*30.4375
summary(icpfs.g$icprogtime)
#
#
#
# Merged Data sets: OS , PFS and icPFS--------------------                                          
merge.ggg <- merge(merge.g, icpfs.g, all.x = TRUE, by="SUBJID" )# nrow=275, ncol=34
#View(merge.gg)
#
#
#
#
#
# Prepare adsl Data set (Subject-Level Analysis Data set)--------------------
#
adsl<-datavector[[(1:datalength)[names(datavector)=="adsl"]]] # n=311
adsl.rand <- subset(adsl, RANDFL=="Y") # n=275
#
table(adsl.rand$ACTARM, useNA = "always") #n=136 Brig  #n=137 Crizo #n=2 (did not take any) 
#
adsl.itt <- subset(adsl.rand, ITTFL =="Y")# all randomized were included in ITT
#
adsl.trt <- subset(adsl.rand,TRTFL =="Y" )# n=273 as treated population
# PP--------------------
table(adsl.itt$PPROTFL)
adsl.pp <- subset(adsl.rand, PPROTFL=="Y") # n= 221 PP-Population
table(adsl.pp$ACTARM)# n=115 Brig   n=106 Crizo
adsl.npp <- subset(adsl.rand, PPROTFL=="N")# n= 54 violations
# 
adsl.rand$check <- ifelse(adsl.rand$ARM=="BRIGATINIB" & adsl.rand$ACTARM=="BRIGATINIB", "ok",
                          ifelse(adsl.rand$ARM == "CRIZOTINIB" & adsl.rand$ACTARM== "CRIZOTINIB", "ok", "not ok"))
table(adsl.rand$check) # Only 2 randomized patients did not take treatment as planned
# Switching--------------------
crossover <- subset(adsl.rand, adsl.rand$TRT01AN != adsl.rand$TRT02AN)
table(crossover$TRT02AN) # n=65 crossed from Crizo to Brig, no other cross-over 
#
# Number of Sites--------------------
length(table(adsl.rand$SITEID))# 92 sites
#
# Date of first and last pt signed consent--------------------
min(adsl.rand$RFICDTC)#  first pt signed consent: "2016-03-30"
max(adsl.rand$RFICDTC)#  last pt signed consent: "2017-10-01"
#
# Date of first and last pt randomized--------------------
min(adsl.rand$RANDDT) # first pt randomized: "2016-04-13"
max(adsl.rand$RANDDT) # last pt randomized: "2017-10-09" 
# Takeda reported Aug 2017
#
# last pt out --------------------
max(adsl.rand$RFPENDTC)# last pt out: "2021-03-06"
# Takeda reported jan 2021.
#
# Number of Deaths and causes of deaths--------------------
table( adsl.rand$ARM, adsl.rand$DTHFL)# 92 deaths # 41 brig # 51 Crizo
table(adsl.rand$DTHCGR1, adsl.rand$ARM)# causes of deaths: Mainly cancer
#
# Reasons for discontinue from study (p1 &p2)--------------------
table(adsl.rand$DCSREAS, adsl.rand$ARM) # reasons for discontinue from study (p1 &p2): mainly coded as others
#
# P1
table(adsl.rand$EOP01STT)# P1 status # 40 (20x20) were alive in FU, 235 discontinued from P1
table(adsl.rand$EOP01STT, adsl.rand$ARM)# p1 status per arm
table(adsl.rand$DCP01RS, adsl.rand$ARM)# reasons for discontinuation from P1 # deaths in brig # Cross over # sponsor termination brig
table( adsl.rand$DCT01RS,adsl.rand$ARM)# Important #reasons for discontinue trt from P1
# 
# P2
table(adsl.rand$EOP02STT, adsl.rand$ARM)# p2 status per arm, only crizotinib
table(adsl.rand$DCP02RS, adsl.rand$ARM)# reasons for discontinuation from P2
table( adsl.rand$DCT02RS,adsl.rand$ARM)# reasons for discontinue trt (brigatinib) from P2
#
# Median follow up per arm--------------------
# median follow up in P1
tapply(adsl.rand$FU01DUR,adsl.rand$ARM, summary)# 40.4 (Brig) vs 15.2 (Crizo)
# Median follow up in P2
tapply(adsl.rand$FU02DUR,adsl.rand$ARM, summary)# 22.5 not reported
#
# Median duration of assigned trt--------------------
class(adsl.rand$TR01EDT)
class(adsl.rand$TR01SDT)
adsl.rand$timeontrt.1 <-  as.numeric((adsl.rand$TR01EDT) - (adsl.rand$TR01SDT)+1) /30.4375 # p1
adsl.rand$timeontrt.2 <-  as.numeric((adsl.rand$TR02EDT) - (adsl.rand$TR02SDT)+1) /30.4375 # p2
#
tapply(adsl.rand$timeontrt.1,adsl.rand$ARM, summary)# P1: 34.85 # 9.26
tapply(adsl.rand$timeontrt.2,adsl.rand$ARM, summary)# P2: 17.24 
#
# Time to end--------------------
adsl.rand$RFPENDTC <- as.Date(adsl.rand$RFPENDTC)
max(adsl.rand$RFPENDTC)- min(adsl.rand$RANDDT)+1 # 1789
adsl.rand$end <- as.numeric((adsl.rand$RFPENDTC) - (adsl.rand$RANDDT)+1)
table(adsl.rand$end)
summary(adsl.rand$end)
#
# Time to death--------------------
adsl.rand$ttdeath <- (adsl.rand$DTHDT) - (adsl.rand$RANDDT)+1
#adsl.rand$DTHDTC <-as.Date(adsl.rand$DTHDTC)
#adsl.rand$ttdeath <- (adsl.rand$DTHDTC) - (adsl.rand$RANDDT)+1 (same as bf)
adsl.rand$ttdeath <- as.numeric(adsl.rand$ttdeath)
summary(adsl.rand$ttdeath)
summary(adsl.rand$end)# same as AVAL from os
# Check if time to end after death # same day
adsl.rand$diff2 <- adsl.rand$end - adsl.rand$ttdeath
summary(adsl.rand$diff2)
#
# Loss to follow up:--------------------
# Indicator of Loss to follow up
adsl.rand$lofuind<- ifelse(adsl.rand$DCP01RS== "Withdrew Consent",1,
                        ifelse(adsl.rand$DCP01RS== "Study Terminated by Sponsor",0,
                               ifelse(adsl.rand$DCP01RS== "Other",1,
                                      ifelse(adsl.rand$DCP01RS== "Lost to Follow-up",1,
                                             ifelse(adsl.rand$DCP01RS== "Died",0,
                                                    ifelse(adsl.rand$DCP01RS== "Alive in Follow-up",0,
                                                           ifelse(adsl.rand$DCP01RS== "Crossover" & adsl.rand$DCP02RS== "Died",0,
                                                                  ifelse(adsl.rand$DCP01RS== "Crossover" & adsl.rand$DCP02RS== "Alive in Follow-up",0,
                                                                         ifelse(adsl.rand$DCP01RS== "Crossover" & adsl.rand$DCP02RS== "Study Terminated by Sponsor",0,
                                                                                ifelse(adsl.rand$DCP01RS== "Crossover" & adsl.rand$DCP02RS== "Withdrew Consent",1,
                                                                                       ifelse(adsl.rand$DCP01RS== "Crossover" & adsl.rand$DCP02RS== "Physician Decision",1,NA)))))))))))


# Total duration of follow up /patient in days
summary(adsl.rand$FU01DUR)
summary(adsl.rand$FU02DUR)
adsl.rand$FU <- rowSums(adsl.rand[,c("FU01DUR","FU02DUR")], na.rm = TRUE)
summary((adsl.rand$FU))
adsl.rand$FU<- adsl.rand$FU*30.4375
table(adsl.rand$FU)
#
# time to loss to FU
adsl.rand$ttlofu<- adsl.rand$FU
summary(adsl.rand$ttlofu)
#
# Check if time to end of FU before end date
adsl.rand$diff <- adsl.rand$end - adsl.rand$ttlofu
summary(adsl.rand$diff)
adsl.rand$ttlofu<- ifelse(adsl.rand$ttlofu > adsl.rand$end,adsl.rand$end,adsl.rand$ttlofu)
#
# Discontinuation of treatment:--------------------
# Consider those due to ae as discontinuers
# Indicator of discontinuation of treatment:
adsl.rand$discontrtind <- ifelse(adsl.rand$DCT01RS=="STUDY TERMINATED BY SPONSOR",0,1)# use in robins analysis 
table(adsl.rand$discontrtind)
table(adsl.rand$ARM, adsl.rand$DCT01RS)
# Time to discontinuation of treatment:
adsl.rand$ttdiscontrt1 <- (adsl.rand$TR01EDT)-(adsl.rand$RANDDT)+1
adsl.rand$ttdiscontrt1 <- as.numeric(adsl.rand$ttdiscontrt1)
summary(adsl.rand$ttdiscontrt1) 
#summary(os$ttdiscontrt)same as bf
#adsl.rand$ttdiscontrt1 <- ifelse(adsl.rand$discontrtind==1, adsl.rand$ttdiscontrt1, NA)
adsl.rand$ttdiscontrt1 <- ifelse(adsl.rand$discontrtind==1, adsl.rand$ttdiscontrt1, adsl.rand$end )
summary(adsl.rand$ttdiscontrt1)
summary(os$ttdiscontrt)
#impute 2 NA in ttdiscontrt1 with 0
#adsl.rand$ttdiscontrt1<- ifelse(is.na(adsl.rand$ttdiscontrt1),0,adsl.rand$ttdiscontrt1)
#
# OR
#
#Consider those due to ae as non discontinuers
adsl.rand$discontrtindae<- ifelse(adsl.rand$DCT01RS=="STUDY TERMINATED BY SPONSOR" | adsl.rand$DCT01RS=="ADVERSE EVENT",0,1)# use for robins analysis 4
adsl.rand$ttdiscontrt1ae <- (adsl.rand$TR01EDT)-(adsl.rand$RANDDT)+1
adsl.rand$ttdiscontrt1ae <- as.numeric(adsl.rand$ttdiscontrt1ae)
adsl.rand$ttdiscontrt1ae <- ifelse(adsl.rand$discontrtindae==1, adsl.rand$ttdiscontrt1ae, adsl.rand$end )
summary(adsl.rand$ttdiscontrt1ae)
#
#

# Final adsl--------------------
adsl.final <- adsl.rand [, c("SUBJID", "SITEID", "RFICDTC", "RANDDT", "AGE", "PRTBRNFL","DCTREAS","DCT01RS","DCT02RS","EOTFUFL","EOT01STT","EOT02STT", "DCP01RS",
                             "DCP02RS", "DCSREAS","ttdiscontrt1", "ttdiscontrt1ae","discontrtind","discontrtindae", "EOP01STT","EOP02STT","FUSTATUS","FU01DUR", "FU02DUR","ttlofu","FU","lofuind","RFPENDTC", "end","DTHDT","DTHFL",
                             "ttdeath","DTHCGR1","PPROTFL","PPFAL1FL","PPFAL2FL","PPFAL3FL","PPFAL4FL", "DIAGRFST","LAMSRFST","PRRADYN","PRRBRYN","LIASE","AGEGR1N","AGEGR2N","AGEGR3N","REGION1N","PRACTDS")]
# Different PP flags--------------------
adsl.sub1 <- subset(adsl.itt, adsl.itt$PPFAL1FL=="Y")
adsl.sub2 <- subset(adsl.itt, adsl.itt$PPFAL2FL=="Y")
adsl.sub3 <- subset(adsl.itt, adsl.itt$PPFAL3FL=="Y")
adsl.sub4 <- subset(adsl.itt, adsl.itt$PPFAL4FL=="Y")
#
#
#
# Merged Data sets: OS , PFS, icPFS  and adsl.final --------------------
merge.gg <- merge(merge.ggg, adsl.final, all.x = TRUE, by="SUBJID" )# nrow=275 ncol=71
#merge.gg$RFPENDTC <- as.Date(merge.gg$RFPENDTC)
#merge.gg$enddt <- as.numeric((merge.gg$RFPENDTC) - (merge.gg$STARTDT)+1)
#
#
#
# Time dependent variable 2: ECOG data set --------------------
adecog<-datavector[[(1:datalength)[names(datavector)=="adecog"]]]
length(unique(adecog$SUBJID)) # n=275
adecog$TRTPN<- ifelse(adecog$TRTPN==1,1,
                     ifelse(adecog$TRTPN==2,0,adecog$TRTPN))
adecog$TRTAN<- ifelse(adecog$TRTAN==1,1,
                     ifelse(adecog$TRTAN==2,0,adecog$TRTAN))
ecog.itt <- subset(adecog, adecog$ITTFL== "Y")# same as adecog
ecog.g <- ecog.itt [, c("SUBJID","TRTAN","TRTPN","AVAL", "ADT")]
#
# Merge with start date from merge.gg to calculate time of ecog measurement
gg.stdt <- merge.gg [, c("SUBJID","STARTDT")]
ecog.g.1 <- merge(ecog.g, gg.stdt, all.x = TRUE, by="SUBJID" )
ecog.g.1$ecogtime<- as.numeric((ecog.g.1$ADT) - (ecog.g.1$STARTDT)+1)
colnames(ecog.g.1)[which(names(ecog.g.1)=="AVAL")]<- "ecogvalue"
colnames(ecog.g.1)[which(names(ecog.g.1)=="TRTAN")]<- "trt" #trt is the time varying treatment
ecog.g.1 <- ecog.g.1[,c("SUBJID","trt","ecogvalue","ecogtime")]
head(ecog.g.1)
#
# Remove rows with no ecog time and ecog value
ecog.g.1 <- ecog.g.1[!is.na(ecog.g.1$ecogtime) | !is.na(ecog.g.1$ecogvalue),]
head(ecog.g.1)
#
# Check for duplicates that have same ID & ECOG value & ECOG time (only differ in trt at the time of switching)
xx<- duplicated(ecog.g.1[,c(1,3,4)])
table(xx, useNA = "always")# 74 duplicates
# remove duplicates: default retain first row
ecog.g.1 <- ecog.g.1[!duplicated(ecog.g.1[c(1,3,4)]),]
#
# Create ecog data set with intervals of 28 days, ID and ecogvalue at each interval
# Divide time by 28 to have increments of 1
x <- seq(from = -30.4375, to = 1643.625, by = 30.4375)
#original.ecog.g.1 <- ecog.g.1
#ecog.g.1 <- original.ecog.g.1
#options("install.lock"=FALSE) (run this line in case there is a problem installing packages, lock error)
#install.packages("padr")
library(padr)

for (i in 1:nrow(ecog.g.1)){
  theMinIndex = which(abs(x-ecog.g.1$ecogtime[i]) == min(abs(x-ecog.g.1$ecogtime[i])))
  if(theMinIndex <= 1){
    ecog.g.1$time_name[i] = -30.4375
  }
  else if(theMinIndex > 1){
    if((abs(x-ecog.g.1$ecogtime[i])[theMinIndex - 1]) < 30.4375 ){
      ecog.g.1$time_name[i] = x[which(abs(x-ecog.g.1$ecogtime[i]) == (abs(x-ecog.g.1$ecogtime[i])[theMinIndex - 1]))]
    }
    else{
      ecog.g.1$time_name[i] = x[which(abs(x-ecog.g.1$ecogtime[i]) == (abs(x-ecog.g.1$ecogtime[i])[theMinIndex]))]
    }
  }
}
ecog.g.1$time_index = ifelse(is.na(ecog.g.1$time_name),NA, ecog.g.1$time_name/30.4375)
ecog.g.1 <- pad_int(ecog.g.1, by= 'time_index', start_val = -1, end_val = 54,  group = "SUBJID")# complete missing by NA per ID
#
# Check duplicates in time_index & ID. 2 different ecog values with different measurement times lie within the same interval (duplicate time index)
class(ecog.g.1$ecogvalue)
colnames(ecog.g.1)
kk<- duplicated(ecog.g.1[,c(1,2)])
table(kk) # 1221 True
#
# Remove duplicates and take average of ecogvalue (this is because different measurements taken at different times lie within same interval)
colnames(ecog.g.1)
library(plyr)
# we will have ecog as decimal?
ecog.g.1 <- ddply(ecog.g.1, c("time_index","SUBJID"), summarise, ecogvalue=mean(as.numeric(ecogvalue)),trt=head(trt,1),ecogtime=head(ecogtime,1),time_name=head(time_name,1))
ecog.g.1$ecogvalue <- round(ecog.g.1$ecogvalue, digits = 2)
#
# Sort by ID and by time index
ecog.g.1 <- ecog.g.1[with(ecog.g.1, order(SUBJID, time_index)),]
#
#
#
# Time dependent variable 3: Target Lesion Size Data set --------------------
adtl<-datavector[[(1:datalength)[names(datavector)=="adtl"]]]
adtl$TRTPN<- ifelse(adtl$TRTPN==1,1,
                    ifelse(adtl$TRTPN==2,0,adtl$TRTPN))
adtl$TRTAN<- ifelse(adtl$TRTAN==1,1,
                    ifelse(adtl$TRTAN==2,0,adtl$TRTAN))
adtl.itt <- subset(adtl, adtl$ITTFL== "Y")
length(unique(adtl.itt$SUBJID)) # n=274 # check which patient is missing
tl.size <- subset(adtl.itt, adtl.itt$PARAM=="Sum of Target Lesion Diameter (mm)")
tl.g <- tl.size [, c("SUBJID","TRTAN","AVAL", "ADT")]
#
gg.stdt <- merge.gg [, c("SUBJID","STARTDT")]
tl.g.1 <- merge(tl.g, gg.stdt, all.x = TRUE, by="SUBJID" )
tl.g.1$tltime<- as.numeric((tl.g.1$ADT) - (tl.g.1$STARTDT)+1)
#
colnames(tl.g.1)[which(names(tl.g.1)=="AVAL")]<- "tlsize"
colnames(tl.g.1)[which(names(tl.g.1)=="TRTAN")]<- "trt"
tl.g.1 <- tl.g.1[,c("SUBJID","trt","tlsize","tltime")]
colnames(tl.g.1)
#
# Remove rows with no tl time and tl value # nothing
tl.g.1 <- tl.g.1[!is.na(tl.g.1$tltime) | !is.na(tl.g.1$tlsize),]
#
#Check for duplicates that have same ID & tlsize & tl time (only differ in trt at the time of switching)
xy<- duplicated(tl.g.1[,c(1,3,4)])
table(xy) # 18 duplicates
#remove duplicate #retain first row
tl.g.1 <- tl.g.1[!duplicated(tl.g.1[c(1,3,4)]),]
#
# Create tl data set with intervals of 28 days, ID and tl size at each interval
# Divide time by 28 to have increments of 1
x <- seq(from = -30.4375, to = 1643.625, by = 30.4375)
#original.tl.g.1 <- tl.g.1
#tl.g.1 <- original.tl.g.1
#options("install.lock"=FALSE)
#install.packages("padr")
#library(padr)

for (i in 1:nrow(tl.g.1)){
  theMinIndex = which(abs(x-tl.g.1$tltime[i]) == min(abs(x-tl.g.1$tltime[i])))
  if(theMinIndex <= 1){
    tl.g.1$time_name[i] = -30.4375
  }
  else if(theMinIndex > 1){
    if((abs(x-tl.g.1$tltime[i])[theMinIndex - 1]) < 30.4375 ){
      tl.g.1$time_name[i] = x[which(abs(x-tl.g.1$tltime[i]) == (abs(x-tl.g.1$tltime[i])[theMinIndex - 1]))]
    } else{
      tl.g.1$time_name[i] = x[which(abs(x-tl.g.1$tltime[i]) == (abs(x-tl.g.1$tltime[i])[theMinIndex]))]
    }
  }
}
tl.g.1$time_index = ifelse(is.na(tl.g.1$time_name),NA, tl.g.1$time_name/30.4375)
tl.g.1 <- pad_int(tl.g.1, by= 'time_index', start_val = -1, end_val = 54,  group = "SUBJID")# fill missing time index
#
#check duplicates in time_index & ID. 2 different tl size with different measurement times lie within the same interval (duplicate time index)
colnames(tl.g.1)
dd<- duplicated(tl.g.1[,c(1,2)])
table(dd) # 15
#remove duplicates and replace with average tlsize (this is because different measurements taken at different times lie within same interval)
#install.packages("plyr")
#library(plyr)
tl.g.1 <- ddply(tl.g.1, c("time_index","SUBJID"), summarise, tlsize=mean(as.numeric(tlsize)),trt=head(trt,1),tltime=head(tltime,1),time_name=head(time_name,1))
tl.g.1$tlsize <- round(tl.g.1$tlsize, digits = 2)
#
# Sort by ID and by time index
tl.g.1 <- tl.g.1[with(tl.g.1, order(SUBJID, time_index)),]
#
#
#
# Merging the ecog and tl data sets--------------------
length(unique(tl.g.1$SUBJID))#n=271
length(unique(ecog.g.1$SUBJID))#n=275
merge.tdc.na <- merge(tl.g.1, ecog.g.1,by.x = c("SUBJID", "time_index"), by.y = c("SUBJID", "time_index"), all.y=TRUE)
length(unique(merge.tdc.na$SUBJID))# n=275
#
# Take needed variables from merged ecog and tl data sets
merge.tdc.na.x <- merge.tdc.na[, c("SUBJID", "time_index","trt.y", "ecogvalue","ecogtime", "tlsize","tltime")]
colnames(merge.tdc.na.x)
# 
#
#
# Merge ecog and tl with merge.gg--------------------
final.ds <- merge(merge.tdc.na.x, merge.gg, all.x = TRUE, by= "SUBJID")
length(unique(final.ds$SUBJID)) # n=275
#
#
#
# Create dummies for being the first observation per person--------------------
final.ds$firstobs =0

# First obs
for (subj in unique(final.ds$SUBJID)) {
  ds.subset = final.ds[final.ds$SUBJID== subj,]
  ds.subset$firstobs[which(ds.subset$time_index == min(ds.subset$time_index))]=1
  final.ds[final.ds$SUBJID==subj,]= ds.subset
  
}
table(final.ds$firstobs, useNA = "always")
#
#
#
# Create time dependent censoring based on end or end_cens- --------------------
final.ds$end<- final.ds$end/30.4375
final.ds$end.cens<- ifelse(final.ds$end>=48,48,final.ds$end)
summary(final.ds$end)
summary(final.ds$end.cens)
censoring0 <- with(final.ds, (end<time_index+1) & (end>= time_index) & (censor==1))
censoring1<-  with(final.ds, (end.cens<time_index+1) & (end.cens>= time_index) & (censor==1))
table(censoring0, useNA = "always")
table(censoring1, useNA = "always")
final.ds$censoringtd <- ifelse(censoring0,1,0)
final.ds$censoringtd_new <- ifelse(censoring1,1,0)
#
#
# Create time dependent last obs based on end or end_cens--------------------
final.ds$lastobs = 0
lastobs0 <- with(final.ds, (end<time_index+1) & (end>= time_index)) 
table(lastobs0, useNA = "always")
final.ds$lastobs <- ifelse(lastobs0,1,0)
na <- with(final.ds, (end<time_index))
final.ds$lastobs <- ifelse(na, NA, final.ds$lastobs)
table(final.ds$lastobs, useNA = "always")
#
lastobs1<- with(final.ds, (end.cens<time_index+1) & (end.cens>= time_index)) 
table(lastobs1, useNA = "always")
final.ds$lastobs_new <- ifelse(lastobs1,1,0)
na <- with(final.ds, (end.cens<time_index))
final.ds$lastobs_new <- ifelse(na, NA, final.ds$lastobs_new)
table(final.ds$lastobs_new, useNA = "always")
#
# Create time dependent variable for death  --------------------
# correct to delete??
summary(final.ds$deathtime/30.4375)
death0 <- with(final.ds, (deathtime/30.4375<time_index+1) & (deathtime/30.4375>= time_index) & (deathind==1))
table(death0, useNA = "always")
final.ds$deathtd <- ifelse(death0,1,0)
table(final.ds$deathtd)
na <- with(final.ds, (deathtime/30.4375<time_index) & (deathind==1))
final.ds$deathtd <- ifelse(na, NA, final.ds$deathtd)
table(final.ds$deathtd, useNA = "always")
#
#
#
# Create time dependent variable for switching --------------------
# divide ttxo by 30.4375
summary(final.ds$ttxo)
switchint <- with(final.ds, (ttxo/30.4375>= time_index) & (ttxo/30.4375 < time_index+1) & (xoind==1))
final.ds$xotd <- ifelse(switchint, 1,0)
table(switchint, useNA = "always")
na <- with(final.ds, (ttxo/30.4375<time_index) & (xoind==1))
final.ds$xotd <- ifelse(na, NA, final.ds$xotd)
table(final.ds$xotd, useNA = "always")
#
#
#
# Create time dependent outcome for trt discontinuation--------------------
# for analysis 3
summary(final.ds$ttdiscontrt1)# 2 IDs 
disconint <- with(final.ds, (ttdiscontrt1/30.4375>= time_index) & (ttdiscontrt1/30.4375 < time_index+1)& (discontrtind==1) )
final.ds$discontrttd <- ifelse(disconint, 1,0)
table(disconint, useNA = "always")
table(adsl.rand$discontrtind)
na <- with(final.ds, (ttdiscontrt1/30.4375<time_index) & (discontrtind==1))
final.ds$discontrttd <- ifelse(na, NA, final.ds$discontrttd)
table(final.ds$discontrttd, useNA = "always")# 199 discontinued 
#
#
#
# Create time dependent outcome for trt discontinuation in this interval--------------------
# for analysis 3
summary(final.ds$ttdiscontrt1ae)# 2 IDs 
disconintx <- with(final.ds, (ttdiscontrt1ae/30.4375>= time_index) & (ttdiscontrt1ae/30.4375 < time_index+1)& (discontrtindae==1) )
final.ds$discontrttdae <- ifelse(disconintx, 1,0)
table(disconintx, useNA = "always")
table(adsl.rand$discontrtindae)
na <- with(final.ds, (ttdiscontrt1ae/30.4375<time_index) & (discontrtindae==1))
final.ds$discontrttdae <- ifelse(na, NA, final.ds$discontrttdae)
table(final.ds$discontrttdae, useNA = "always")# 173 discontinued 
#
#
#
# Create time dependent outcome for progression/30.4375 --------------------
failure0 <- with(final.ds, (progtime/30.4375<time_index+1) & (progind==1))
final.ds$progtd <- ifelse(failure0,1,0)
table(final.ds$progtd, useNA = "always")
#
#
#
# Create time dependent outcome for icprogression/30.4375 --------------------
icfailure0 <- with(final.ds, (icprogtime/30.4375<time_index+1) & (icprogind==1))
final.ds$icprogprogtd <- ifelse(icfailure0,1,0)
table(final.ds$icprogprogtd, useNA = "always")
#
#
#
# Create time dependent outcome for recent progression/30.4375 --------------------
recentprogtd <- with(final.ds, (progtime/30.4375<time_index+1)& (progtime/30.4375>=time_index-10)& (progind==1))
final.ds$recent.progtd <- ifelse(recentprogtd,1,0)
final.ds$r.progtd<- with(final.ds, (progtime/30.4375<time_index+1)& (progtime/30.4375>=time_index-10)& (progind==1))
#
#
#
# Create time dependent outcome for recent progression/30.4375 --------------------
nowprogtd <- with(final.ds, (progtime/30.4375<time_index+1)& (progtime/30.4375>=time_index)& (progind==1))
final.ds$now.progtd <- ifelse(nowprogtd,1,0)
final.ds$n.progtd <- with(final.ds, (progtime/30.4375<time_index+1)& (progtime/30.4375>=time_index)& (progind==1))
table(final.ds$now.progtd)
table(final.ds$recent.progtd)
table(final.ds$n.progtd)
table(final.ds$r.progtd)
#
#
#
# Create time dependent outcome for lofu /30.4375 --------------------
fuint <- with(final.ds, (ttlofu/30.4375>= time_index) & (ttlofu/30.4375 < time_index+1) & (lofuind==1))
final.ds$lofutd <- ifelse(fuint, 1,0)
table(fuint, useNA = "always")
na <- with(final.ds, (ttlofu/30.4375<time_index) & (lofuind==1))
final.ds$lofutd <- ifelse(na, NA, final.ds$lofutd)
table(final.ds$lofutd,final.ds$plannedtrt, useNA = "always")# 18 and 18 # assume non informative lofu
#
#
length(unique(final.ds$SUBJID))#275
#
#
#
# Cleaning of final data set-------------------- 
# uncomment (671 & 672) if you want to censor at real end time of each person and comment (674 & 675)
# uncomment (674 & 675) if you want to censor at max 48 months and comment (671 & 672)

#final.gg <- final.ds[complete.cases(final.ds$lastobs), ]
#final.gg$deathtd<- ifelse(final.gg$censoringtd==1 & final.gg$deathtd==0,NA,final.gg$deathtd)

final.gg <- final.ds[complete.cases(final.ds$lastobs_new), ]
final.gg$deathtd<- ifelse(final.gg$censoringtd_new==1 & final.gg$deathtd==0,NA,final.gg$deathtd)


table(final.gg$deathtd,useNA = "always")
table(final.gg$lastobs_new, useNA = "always")
table(final.gg$xotd, useNA = "always")
table(final.gg$lofutd, useNA = "always")
table(final.gg$censoringtd_new, useNA = "always")
#
#
colnames(final.gg)[which(names(final.gg)=="trt.y")]<- "trttd0"
unique(final.gg$SUBJID)
#
#
#
final.g <- final.gg
#
# Rename col
colnames(final.g)[which(names(final.g)=="SUBJID")]<- "id"
colnames(final.g)[which(names(final.g)=="time_index")]<- "t0"
#
#
#
# check missing in trttd0
library(tidyr)
table(final.g$trttd0, useNA = "always") # 1939
# impute missing values in trt by fill, direction up or down per ID.
final.gf <- NA
for (subj in unique(final.g$id)) {
  ds.subset = final.g[final.g$id== subj,]
  ds.subset<- fill(ds.subset, trttd0,.direction='updown')
  final.gf <- rbind(final.gf, ds.subset)
  
}
table(final.gf$trttd0, useNA = "always") # 49 NA, delete one row with ID=NA
#
# Delete one row with NA as ID
final.gfo <- final.gf[!is.na(final.gf$id),] # 48 NAs are still there, planned trt was not taken  by 2 individuals
table(final.gfo$trttd0, useNA = "always")
#
# Impute trttd0 in two pts who never took their trt as their planned trt:
final.gfo$trttd0 <- ifelse(is.na(final.gfo$trttd0) & final.gfo$id=="337", 0,
                   ifelse(is.na(final.gfo$trttd0) & final.gfo$id=="291",1,final.gfo$trttd0 ))
table(final.gfo$trttd0, useNA = "always")
#
#
#Linear imputation of missing values in ecogvalue and tlsize
#install.packages("imputeTS")
library(imputeTS)
final.gf1 <- NA
for (subj in unique(final.gfo$id)) {
ds.subset = final.gfo[final.gfo$id== subj,]
if(sum(!is.na(ds.subset$ecogvalue)) >= 2){
ds.subset$ecogvalue<- na_interpolation(ds.subset$ecogvalue,option="linear")
if(sum(!is.na(ds.subset$tlsize)) >= 2){
  ds.subset$tlsize<- na_interpolation(ds.subset$tlsize,option="linear")
}}
final.gf1 <- rbind(final.gf1, ds.subset)
}
#
# Delete one row with NA as ID
final.gf1 <- final.gf1[!is.na(final.gf1$id),]
table(final.gf1$ecogvalue, useNA = "always")
summary(final.gf1$tlsize)
#
# Mean Imputation for remaining NAs
final.gf1$ecogvalue[is.na(final.gf1$ecogvalue)]<- mean(final.gf1$ecogvalue, na.rm = TRUE)
final.gf1$tlsize[is.na(final.gf1$tlsize)]<- mean(final.gf1$tlsize, na.rm = TRUE)
#
# Rounding 
final.gf1$ecogvalue <- round(final.gf1$ecogvalue, digits = 0)
final.gf1$tlsize <- round(final.gf1$tlsize, digits = 0)
summary(final.gf1$tlsize)
summary(final.gf1$ecogvalue)    
#
#
#
colnames(final.gf1)
sapply(final.gf1, class)
# final_ipcw--------------------
final_ipcw<- final.gf1 
#
save(final_ipcw, file = "final_ipcw.rda")
#
#
#
#
#