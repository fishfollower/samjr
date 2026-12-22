# Forecast and process residuals when some ages have no F (keyLogFsta -1).
# res.EXP holds SAM's results: it is the output of this script with
# library(stockassessment) in place of library(samjr). The exception is the last
# line (procres, log(F)): SAM labels those ages 1-7, but the ages with F are 3-10
library(samjr)
cn<-read.ices("cn.dat")
cw<-read.ices("cw.dat")
dw<-read.ices("dw.dat")
lw<-read.ices("lw.dat")
mo<-read.ices("mo.dat")
nm<-read.ices("nm.dat")
pf<-read.ices("pf.dat")
pm<-read.ices("pm.dat")
sw<-read.ices("sw.dat")
lf<-read.ices("lf.dat")
surveys<-read.ices("survey.dat")

# same M in the last five years, as SAM and samjr time M differently in the forecast
for(y in 2012:2015) nm[as.character(y),]<-nm["2016",]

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
conf<-loadConf(dat,"model.cfg")
par<-defpar(dat,conf)
fit<-sam.fit(dat,conf,par)

write_fc<-function(name, fc){
  cat(name, "\n", file="res.out", append=TRUE)
  if(inherits(fc,"try-error")){
    cat("failed\n\n", file="res.out", append=TRUE)
    return(invisible())
  }
  tab<-attr(fc,"tab")
  tab<-tab[,grep("^(fbar|rec|ssb|catch|Land):", colnames(tab))]
  colnames(tab)<-sub("median", "Estimate", colnames(tab)) # SAM's name for it
  cat("year", colnames(tab), "\n", file="res.out", append=TRUE)
  write.table(signif(tab,3), file="res.out", append=TRUE, col.names=FALSE, quote=FALSE)
  cat("\n", file="res.out", append=TRUE)
}

cat("", file="res.out")
set.seed(123)
fc1<-try(forecast(fit, fscale=c(1,.8,.8,.8), nosim=100, splitLD=TRUE))
write_fc("fscale", fc1)
set.seed(123)
fc2<-try(forecast(fit, fscale=c(1,NA,NA,NA), fval=c(NA,.3,.3,.3), nosim=100, splitLD=TRUE))
write_fc("fval", fc2)
set.seed(123)
fc3<-try(forecast(fit, fscale=c(1,NA,NA,NA), catchval=c(NA,5000,5000,5000), nosim=100, splitLD=TRUE))
write_fc("catchval", fc3)
set.seed(123)
fc4<-try(forecast(fit, fscale=c(1,NA,NA,NA), landval=c(NA,5000,5000,5000), nosim=100, splitLD=TRUE))
write_fc("landval", fc4)
set.seed(123)
fc5<-try(forecast(fit, fscale=c(1,.8,.8,.8), processNoiseF=FALSE, nosim=100, splitLD=TRUE))
write_fc("no F process noise", fc5)
set.seed(123)
fc6<-try(forecast(fit, fscale=c(1,.8,.8,.8), deterministic=TRUE, nosim=100, splitLD=TRUE))
write_fc("deterministic", fc6)

# number of process residuals for log(N) (fleet 1) and log(F) (fleet 2) at each age
res<-procres(fit)
cat("procres\n", file="res.out", append=TRUE)
cat("fleet", conf$minAge:conf$maxAge, "\n", file="res.out", append=TRUE)
n<-table(res$fleet, factor(res$age, conf$minAge:conf$maxAge))
write.table(n, file="res.out", append=TRUE, col.names=FALSE, quote=FALSE)
