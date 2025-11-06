# Forest Plot of cHR for all methods -------------------------------------------

data_forest<- data.frame(
  Approach= c("Intention to treat","Exclude switchers","Censor at switching",
              "Treatment as TVC","IPCW","Parametric g-formula"),
  mean= c(0.82,0.70,1.03,1.15,0.70,0.63),
  lower=c(0.51,0.35,0.64,0.78,0.42,0.38),
  upper=c(1.22,1.17,1.74,1.77,1.20,0.97),
  cHR= c("0.82","0.70","1.03","1.15","0.70","0.63"),
  CI= c("0.51,1.22","0.35,1.17","0.64,1.74","0.78,1.77","0.42,1.20","0.38,0.97")
)

# Library(forestplot)
forest_all<- data_forest |>
  forestplot(labeltext= c(Approach,cHR,CI),
             #title= "Forest plot: Hazard ratio with 95% Confidence interval of Overall Survival investigated through various modeling approaches"
             clip= c(0.30,2.0),
             vertices=TRUE,
             xlog=TRUE,
             xlab= "cHR (95% CI)",
             boxsize=0.1,
             graph.pos=4,
             text_size=2,
             spacing=0,
             zero=1,
             txt_gp=fpTxtGp(cex=0.95), # size
             axes=gpar(cex=0.7))|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Approach= c("","Approach"),
                cHR= c("","cHR"),
                CI= c("","95% CI"))|>
  fp_set_zebra_style("#EFEFEF")
forest_all
#
#
#
# Forest Plot of RR for all methods -----------------------------------------------

data_forest<- data.frame(
  Approach= c("Intention to treat","Exclude switchers","Censor at switching",
              "Treatment as TVC","IPCW","Parametric g-formula"),
  mean= c(0.86,0.76,1.02,1.12,0.77,0.72),
  lower=c(0.59,0.43,0.69,0.82,0.52,0.50),
  upper=c(1.17,1.13,1.58,1.58,1.16,0.98),
  RR= c("0.86","0.76","1.02","1.12","0.77","0.72"),
  CI= c("0.59,1.17","0.43,1.13","0.69,1.58","0.82,1.58","0.52,1.16","0.50,0.98")
)

# Library(forestplot)
forest_all<- data_forest |>
  forestplot(labeltext= c(Approach,RR,CI),
             #title= "Forest plot: Risk ratio with 95% Confidence interval of Overall Survival investigated through various modeling approaches"
             clip= c(0.30,2.0),
             vertices=TRUE,
             xlog=TRUE,
             xlab= "RR (95% CI)",
             boxsize=0.1,
             graph.pos=4,
             text_size=2,
             spacing=0,
             zero=1,
             txt_gp=fpTxtGp(cex=0.95), # size
             axes=gpar(cex=0.7))|>
  fp_set_style(box="darkblue",
               line="black",
               summary=NULL)|>
  fp_add_header(Approach= c("","Approach"),
                RR= c("","RR"),
                CI= c("","95% CI"))|>
  fp_set_zebra_style("#EFEFEF")
forest_all
