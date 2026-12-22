# SSB in the likelihood when some ages have no F (keyLogFsta -1) and part of F is
# before spawning. SSB enters via recruitment (Beverton-Holt, Ricker) and SSB index.
# res.EXP holds SAM's results: it is the output of this script with
# library(stockassessment) in place of library(samjr)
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

# ages 1 and 2 have no F; make age 2 count in SSB, and put half of F before spawning
mo[,"2"]<-0.5
pf0<-pf
pf[]<-0.5

setup<-function(surveys, pf){
  setup.sam.data(surveys=surveys,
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
}

write_fit<-function(name, fit){
  cat(name, "\n", file="res.out", append=TRUE)
  cat("nll", round(fit$opt$objective,3), "\n", file="res.out", append=TRUE)
  tab<-tail(cbind(ssbtable(fit),rectable(fit)),3)
  cat("year", paste0(rep(c("ssb:","rec:"),each=3), c("Estimate","Low","High")), "\n", file="res.out", append=TRUE)
  write.table(signif(tab,3), file="res.out", append=TRUE, col.names=FALSE, quote=FALSE)
  cat("\n", file="res.out", append=TRUE)
}

cat("", file="res.out")

# Beverton-Holt without F before spawning (here ages without F do not matter)
dat<-setup(surveys, pf0)
conf<-loadConf(dat,"model.cfg")
conf$stockRecruitmentModelCode<-2
fit1<-sam.fit(dat,conf,defpar(dat,conf))
write_fit("Beverton-Holt, propF 0", fit1)

# Beverton-Holt
dat<-setup(surveys, pf)
conf<-loadConf(dat,"model.cfg")
conf$stockRecruitmentModelCode<-2
fit2<-sam.fit(dat,conf,defpar(dat,conf))
write_fit("Beverton-Holt, propF 0.5", fit2)

# Ricker
conf$stockRecruitmentModelCode<-1
fit3<-sam.fit(dat,conf,defpar(dat,conf))
write_fit("Ricker, propF 0.5", fit3)

# SSB index (made up: mature biomass in the catch) and random walk recruitment
ssbidx<-cbind("-1"=rowSums(cn*cw*mo))
attr(ssbidx,"time")<-c(0,0)
dat<-setup(c(surveys, list(SSBindex=ssbidx)), pf)
conf<-defcon(dat)
conf$fbarRange<-c(4,8)
fit4<-sam.fit(dat,conf,defpar(dat,conf))
write_fit("SSB index, propF 0.5", fit4)
