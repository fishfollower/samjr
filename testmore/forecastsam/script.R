# res.EXP holds SAM's results: it is the output of this script with
# library(stockassessment) in place of library(samjr)
library(samjr)
cn<-read.ices("cn.dat")
cw<-read.ices("cw.dat")
dw<-read.ices("dw.dat")
lf<-read.ices("lf.dat")
lw<-read.ices("lw.dat")
mo<-read.ices("mo.dat")
nm<-read.ices("nm.dat")
pf<-read.ices("pf.dat")
pm<-read.ices("pm.dat")
sw<-read.ices("sw.dat")
surveys<-read.ices("survey.dat")

# same M in the last five years, as SAM and samjr time M differently in the forecast
for(y in 2011:2014) nm[as.character(y),]<-nm["2015",]

dat<-setup.sam.data(surveys=surveys,
                    residual.fleet=cn, 
                    prop.mature=mo, 
                    stock.mean.weight=sw, 
                    catch.mean.weight=cw, 
                    dis.mean.weight=dw, 
                    land.mean.weight=lw,
                    prop.f=pf, 
                    prop.m=pm, 
                    natural.mortality=nm, 
                    land.frac=lf)

conf<-defcon(dat)
conf$keyLogFsta[1,] <- c(0, 1, 2, 3, 4, 5)
conf$corFlag <- 2
conf$keyLogFpar <- matrix(
         c(-1, -1, -1, -1, -1, -1,
            0,  1,  2,  3,  4, -1,
            5,  6,  7,  8, -1, -1
           ), nrow=3, byrow=TRUE)
conf$keyVarF[1,] <- c(0, 1, 1, 1, 1, 1)
conf$keyVarObs <- matrix(
         c( 0,  1,  2,  2,  2,  2,
            3,  4,  4,  4,  4, -1,
            5,  6,  6,  6, -1, -1
           ), nrow=3, byrow=TRUE)
conf$noScaledYears <- 13
conf$keyScaledYears <- 1993:2005
conf$keyParScaledYA <- row(matrix(NA, nrow=13, ncol=6))-1
conf$fbarRange <- c(2,4)

par<-defpar(dat,conf)
fit<-sam.fit(dat,conf,par)

set.seed(123)
fc1<-forecast(fit, fscale=c(1,.8,.8,.8), nosim=100, splitLD=TRUE)
set.seed(123)
fc2<-forecast(fit, fscale=c(1,.6,.6,.6), nosim=100, splitLD=TRUE)
set.seed(123)
fc3<-forecast(fit, fscale=c(1,NA,NA,NA), fval=c(NA,.3,.3,.3), nosim=100, splitLD=TRUE)
set.seed(123)
fc4<-forecast(fit, fscale=c(1,NA,NA,NA), catchval=c(NA,45000,45000,45000), nosim=100, splitLD=TRUE)
set.seed(123)
fc5<-forecast(fit, fscale=c(1,NA,NA,NA), landval=c(NA,35000,35000,35000), nosim=100, splitLD=TRUE)
set.seed(123)
fc6<-forecast(fit, fscale=c(.8,NA,NA,NA), fval=c(NA,.3,NA,NA), catchval=c(NA,NA,45000,NA), landval=c(NA,NA,NA,35000), nosim=100, splitLD=TRUE)

# median, low and high of fbar, rec, ssb, catch and landings (3 digits)
cat("", file="res.out")
for(fc in list(fc1,fc2,fc3,fc4,fc5,fc6)){
  tab<-attr(fc,"tab")
  tab<-tab[,grep("^(fbar|rec|ssb|catch|Land):", colnames(tab))]
  colnames(tab)<-sub("median", "Estimate", colnames(tab)) # SAM's name for it
  cat("year", colnames(tab), "\n", file="res.out", append=TRUE)
  write.table(signif(tab,3), file="res.out", append=TRUE, col.names=FALSE, quote=FALSE)
  cat("\n", file="res.out", append=TRUE)
}
