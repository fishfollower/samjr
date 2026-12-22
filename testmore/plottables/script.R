# Tables and plots must find the right numbers. Results that should be the same
# are in the two columns:
#  - qtable, when one catchability is fixed by map at its estimate
#  - residplot (variance ratio), when the same residuals are sorted by fleet
# res.EXP has the ordinary results in both columns.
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


par<-fit$pl
par$missing<-NULL
map<-list(logQ=factor(c(NA,2:length(par$logQ))))
fitmap<-sam.fit(dat,conf,par,map=map)

res<-residuals(fit)
sorted<-res[order(res$fleet,res$year,res$age),]

out<-function(name, x, y){
  cat(name, "\nordinary other\n", file="res.out", append=TRUE)
  cat(sprintf("%.3f %.3f\n", x, y), file="res.out", append=TRUE, sep="")
  cat("\n", file="res.out", append=TRUE)
}

cat("", file="res.out")
out("qtable", na.omit(c(qtable(fit))), na.omit(c(qtable(fitmap))))
out("residplot", residplot(fit,resid=res,plot=FALSE)$meanvar, residplot(fit,resid=sorted,plot=FALSE)$meanvar)
