library(samjr)

# 
dat <- read.data.files(".")
conf <- loadConf(dat, "model.cfg")
par <- defpar(dat, conf)
fit0 <- sam.fit(dat, conf, par) # standard WG fit reproduced

# New version
conf = loadConf(dat, "conf.cfg")
par <- defpar(dat, conf)
fit1 <- sam.fit( dat, conf, par ) # standard WG fit reproduced

capture.output({print(round(partable(fit0),4)); print(round(partable(fit1),4))}, file="res.out")
