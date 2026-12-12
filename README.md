# samjr

A minimal, pure-R reimplementation of the
[State-space Assessment Model (SAM)](https://github.com/fishfollower/SAM)
built on top of [RTMB](https://kaskr.r-universe.dev/RTMB).
samjr trades C++ for readable R while keeping bit-identical fits to SAM
on every test case shipped with the package.

> **Status.** A small subset of SAM, with the canonical North Sea cod
> workflow as the reference example. All 31 testmore scripts pass: the
> fit-based cases are bit-identical to a SAM 0.12.0 reference, and the
> reference-point cases match SAM 0.12.0 within documented tolerances.

## Why samjr?

* **Readable.** The full state-space likelihood lives in
  [`samjr/R/likelihood.R`](samjr/R/likelihood.R) (~350 lines of base R).
* **Hackable.** Want to tweak the recruitment model, the F correlation,
  or add a new biology process? Edit one R file and reinstall. No
  recompilation, no TMB template gymnastics.
* **Faithful.** The default workflow (`read.ices` → `setup.sam.data` →
  `defcon` → `defpar` → `sam.fit`) and the standard tables (`ssbtable`,
  `fbartable`, `rectable`, `catchtable`, `tsbtable`, `ntable`, `faytable`,
  `caytable`, `qtable`, `partable`, `modeltable`) all match SAM to within
  `tolerance = 1e-4`. The reference-point catalogue (`referencepoints`,
  `hcr`) mirrors SAM's `stockassessment` and reproduces its published
  values within documented tolerances.
* **RTMB-native.** Random effects, Laplace approximation, OSA residuals,
  joint precision, automatic differentiation - all from RTMB.

## Installation

```r
# from a local clone:
install.packages(".", repos = NULL, type = "source")
# or:
remotes::install_github("fishfollower/samjr")
```

samjr depends on `RTMB` and uses base R for everything else (`Matrix`,
`methods`, `stats`, `utils`, `graphics`, `grDevices`, `parallel`).

## Quick start

The package ships with the North Sea cod (`nscod`) example baked in:

```r
library(samjr)
data(nscodData)
data(nscodConf)
par <- defpar(nscodData, nscodConf)
fit <- sam.fit(nscodData, nscodConf, par)

fit
#> samjr model: log likelihood is -145.5167  Convergence OK

opar <- par(mfrow = c(2, 2))
ssbplot(fit); fbarplot(fit); recplot(fit); catchplot(fit)
par(opar)

ssbtable(fit)        # Estimate / Low / High by year
fbartable(fit)
catchtable(fit)
partable(fit)        # parameter estimates with std. errors
modeltable(fit)      # one-line model summary (nll, npar, AIC)

res <- residuals(fit)  # OSA residuals via RTMB::oneStepPredict
plot(res)
```

To start from your own ICES `.dat` files instead:

```r
cn  <- read.ices("cn.dat");   cw  <- read.ices("cw.dat")
sw  <- read.ices("sw.dat");   nm  <- read.ices("nm.dat")
mo  <- read.ices("mo.dat");   pf  <- read.ices("pf.dat")
pm  <- read.ices("pm.dat")
surveys <- read.ices("survey.dat")

dat  <- setup.sam.data(surveys = surveys, residual.fleet = cn,
                       prop.mature = mo, stock.mean.weight = sw,
                       catch.mean.weight = cw, prop.f = pf, prop.m = pm,
                       natural.mortality = nm)
conf <- defcon(dat)
par  <- defpar(dat, conf)
fit  <- sam.fit(dat, conf, par)
```

A short stochastic forecast:

```r
set.seed(123)
fc <- forecast(fit, fscale = c(1, 1, 1, 1))
fc
```

Reference points and a harvest control rule:

```r
## per-recruit points work on any fit
rp <- referencepoints(fit, c("Max", "0.35SPR"), catchType = "landing")
rp$tables$F          # Estimate / Low / High per reference point
plot(rp, type = "ypr")

## SR-equilibrium points (Fmsy, Fcrash, ...) need a stock-recruit model
fit$conf$stockRecruitmentModelCode <- 2L     # Beverton-Holt
fitBH <- runwithout(fit)
referencepoints(fitBH, c("MSY", "Crash"))$tables$F
srplot(fitBH); addRecruitmentCurve(fitBH)    # overlay the fitted SR curve

## stochastic ICES advice rule projection
hh <- icesAdviceRule(fitBH, Fmsy = 0.22, MSYBtrigger = 150000,
                     Blim = 100000, nosim = 500, nYears = 15)
plot(hh)             # SSB / Fbar / Recruitment / Catch with rule lines
```

## The model

samjr is a state-space age-structured assessment model. Latent states
are log numbers-at-age $\log N_{a,y}$ and log fishing mortality
$\log F_{a,y}$; observations are catches-at-age and survey indices.

### Population dynamics

Numbers at age evolve as

```math
\log N_{a,y} =
\begin{cases}
  R(\mathrm{SSB}_{y-a}) + \varepsilon^{R}_y & a = a_{\min} \\
  \log N_{a-1,\, y-1} - F_{a-1,\, y-1} - M_{a-1,\, y-1} + \varepsilon^{S}_{a,y}
    & a_{\min} < a < A \\
  \log(N_{A-1,\,y-1}\,e^{-Z_{A-1,y-1}} + N_{A,\,y-1}\,e^{-Z_{A,y-1}}) + \varepsilon^{S}_{A,y}
    & a = A \quad (\text{plus group})
\end{cases}
```

with $Z_{a,y} = F_{a,y} + M_{a,y}$, and $a_{\min}$ the first modelled
age (set by `conf$minAge`, not necessarily 1). The recruitment function
$R(\cdot)$ is one of:

* `srmode = 0`: random walk, $R(\cdot) = \log N_{a_{\min},\,y-1}$;
* `srmode = 1`: Ricker, $R(S) = \alpha + \log S - e^{\beta} S$;
* `srmode = 2`: Beverton-Holt, $R(S) = \alpha + \log S - \log(1 + e^{\beta} S)$.

Process noise:

```math
\varepsilon^{R}_y \sim \mathcal{N}(0, \sigma_R^2),
\qquad
\varepsilon^{S}_{a,y} \sim \mathcal{N}(0, \sigma_S^2).
```

Fishing mortality is a multivariate random walk in log space,

```math
\log F_y \;\sim\; \mathcal{N}(\log F_{y-1},\, \Sigma_F),
\qquad
[\Sigma_F]_{ij} = \sigma_{F,i}\,\sigma_{F,j}\,\rho_{ij},
```

with three options for the correlation structure
$\rho_{ij}$ (`fcormode`):

* `0` independent: $\rho_{ij} = \mathbf{1}\{i = j\}$;
* `1` compound symmetry: $\rho_{ij} = \rho$;
* `2` AR(1): $\rho_{ij} = \rho^{|i-j|}$.

### Observations

Observation type is set per fleet via `fleetType` and modelled on the
log scale. Stacking the log observations for fleet $f$ in year $y$ into
a vector $\log \widetilde O_{f,y} \in \mathbb{R}^{n_{f,y}}$ (one entry
per sampled age), the observation model is

```math
\log \widetilde O_{f,y} \;\sim\; \mathcal{N}(\log O_{f,y},\, \Sigma_{f,y}),
```

where $\log O_{f,y} \in \mathbb{R}^{n_{f,y}}$ is the vector of predicted
log observations and $\Sigma_{f,y}$ is $n_{f,y} \times n_{f,y}$. The
scalar prediction at age $a$ is

```math
[\log O_{f,y}]_a =
\begin{cases}
  \log N_{a,y} + \log F_{a,y} - \log Z_{a,y} + \log(1 - e^{-Z_{a,y}})
    & \text{catch (type 0)} \\
  \log Q_{a,f} + \log N_{a,y} - \tau_f Z_{a,y}
    & \text{survey index (type 2)} \\
  \log Q_f + \log \mathrm{SSB}_y
    & \text{biomass index (type 3)} \\
  \log Q_{a,f} + \log \mathrm{MO}_{a,y} + \log N_{a,y} - \tau_f Z_{a,y}
    & \text{mature-fish index (type 4)}
\end{cases}
```

where $\tau_f$ is the survey sample time and $Q$ is the catchability.
Biomass indices (type 3) carry no age dimension, so $\log O_{f,y}$ and
$\Sigma_{f,y}$ collapse to scalars (i.e. $n_{f,y} = 1$).

The covariance factorises as $\Sigma_{f,y} = D_{f,y} R_{f,y} D_{f,y}$,
with correlation $R_{f,y}$ (independent, IGAR-distance, or unstructured
per fleet via `conf$obsCorStruct`) and a per-observation standard
deviation on the diagonal. The SD defaults to
$\exp([\texttt{logSdLogObs}]_{\texttt{keyVarObs}})$ but, as in SAM, can be
overridden per observation by a supplied weight (`conf$fixVarToWeight`,
from a `weight`/`cov`/`cov-weight` attribute), an extra-SD factor
(`conf$keyXtraSd`), or a prediction-variance link that grows the SD with
the prediction (`conf$predVarObsLink`). These modifiers only set the
diagonal, so they compose with any correlation structure.

### Spawning stock biomass and catch in weight

```math
\mathrm{SSB}_y = \sum_a N_{a,y}\, \mathrm{SW}_{a,y}\, \mathrm{MO}_{a,y}
\,e^{-\mathrm{PF}_{a,y} F_{a,y} - \mathrm{PM}_{a,y} M_{a,y}}
```

```math
\mathrm{Catch}_y = \sum_a N_{a,y}\,\mathrm{CW}_{a,y}\,
\frac{F_{a,y}}{Z_{a,y}}(1 - e^{-Z_{a,y}})
\qquad
\overline{F}_y = \frac{1}{|A_{\bar F}|} \sum_{a \in A_{\bar F}} F_{a,y}
```

### Optional GMRF biology processes

Stock weight $\mathrm{SW}$, catch weight $\mathrm{CW}$, maturity
$\mathrm{MO}$, and natural mortality $M$ can each be modelled as
year-by-age Gaussian Markov random fields rather than treated as
data. The latent matrix $X$ then has process precision

```math
Q = I - \phi_{\text{cohort}} W_c - \phi_{\text{within-year}} W_d
\quad (- \phi_{\text{between-year}} W_p),
```

with sparse band matrices $W_c, W_d, W_p$ encoding cohort, within-year,
and between-year neighbours. Observations on positive-valued biology
(SW, CW, M) are log-normal; maturity uses a beta likelihood with the
SAM "squash" trick so $0,1$ proportions stay strictly inside $(0,1)$.
Toggle each process with `conf$stockWeightModel`,
`conf$catchWeightModel`, `conf$matureModel`,
`conf$mortalityModel` (`0` = data, `1` or `2` = GMRF).

### Close-kin mark-recapture

Genotyped individuals can be compared pairwise and scored as kin. Given a
table of $(y_1,a_1)$ vs $(y_2,a_2)$ sampling cells with $n_{\text{comp}}$
comparisons each, samjr adds a Poisson pseudo-likelihood for the number of
parent-offspring (POP) and half-sibling (HSP) pairs found. Write
$fec_{a,y} = \mathrm{MO}_{a,y}\,\mathrm{SW}_{a,y}^{\psi}$ for per-capita
reproductive output and $\mathrm{TRO}_y = \sum_a N_{a,y}\,fec_{a,y}$ for the
total. For an adult observed at age $a_p$ in year $y_p$ and an offspring born
in year $b \le y_p$,

```math
P_{\mathrm{POP}} = \frac{2}{\mathrm{TRO}_b}\;
  \frac{\sum_{a'} N_{a',b}\; S(a', b \to y_p)\; fec_{a',b}}{N_{a_p, y_p}},
\qquad
S(a', b \to y_p) = \exp\Big(-\!\!\sum_{k=0}^{y_p-b-1}\!\! Z_{\min(A,\,a'+k),\, b+k}\Big)
```

where $a'$ runs over the ages at $b$ that land in the observed class at $y_p$.
Away from the plus group that is a single age and the expression collapses to
$2\,fec_{a_p-\mathrm{lag},\,b}/\mathrm{TRO}_b$; in the plus group the adult's
age at $b$ is only bounded below, so fecundity is averaged over the
possibilities. An offspring recorded in the plus group has an unknown birth
year as well: the expression is averaged over its candidate birth years with the
plus-group weights described below, and since a plus-group animal can be older
than an animal with an earlier recorded cohort, both animals of a pair are tried
as the parent. Left out, these two corrections bias pairs with a plus-group
offspring both up (the latest birth year, when the parent was oldest) and down
(the missing direction). For two animals born in $b_1 < b_2$,

```math
P_{\mathrm{HSP}} = \frac{4}{\mathrm{TRO}_{b_1}\mathrm{TRO}_{b_2}}
  \sum_a N_{a,b_1}\; fec_{a,b_1}\; fec_{\min(A,\,a+d),\,b_2}\;
  S(a, b_1 \to b_2), \qquad d = b_2-b_1 .
```

The plus group makes both birth years uncertain as well: an animal recorded at
`maxAge` is that age *or older*, so its birth year is only bounded above. Since
$b_1$ and $b_2$ enter $P_{\mathrm{HSP}}$ directly, such a pair is averaged over
the birth years its members could have had, weighted by the plus-group age
composition. That composition follows from the model's own accumulation rule -
each year the class gains those turning `maxAge` and keeps last year's
survivors - so the number in the plus group at $y$ born in $b$ is
$N_{A-1,y'-1}e^{-Z_{A-1,y'-1}}\exp(-\sum_{k=y'}^{y-1} Z_{A,k})$ with $y'$ the
year that cohort reached `maxAge`. Two settings control the cost. `conf$ckmrPlusExtra` (default 10) caps how far
back the average reaches at all, which matters on long series where the plus
group would otherwise nominally admit an animal as old as the series.
`conf$ckmrPlusNodes` (default 6) sets how many of those candidate birth years
are resolved one by one; the rest are lumped into a single node whose weight is
still summed exactly, so no mass is lost and only the birth year within the
lump is approximated. The weights fall off geometrically - on the mackerel
example the first six carry 99% of them - so this is close to free: six nodes
run 1.8 times faster than resolving all eleven and shift the objective by
0.0004%, against the 5.3 nll units the correction itself is worth.

The weights are normalised to sum to one within each sampling year.
Reconstructing the plus group by the survival recursion and dividing by
$N_{A,y}$ would only give a distribution if the class accumulated
deterministically, and SAM's $N$ carries process noise - on the mackerel fit
the reconstruction comes to 1.12 times $N_{A,y}$. Normalising also puts the
truncated tail back proportionally rather than discarding it.

Left uncorrected this term is biased: against an individual-based pedigree
simulation it recovers only about 75% of the half-sibling pairs involving a
plus-group animal, and about 99% with the correction in place. Note also that
the same-cohort configuration stays in the average for such pairs - they cannot
be recognised as same-cohort, so they cannot be excluded from the data either.

Both are implemented once, in `samjr/R/ckmr.R`, and shared by the likelihood
and by `simulateCKMR`. Every index they need (birth years, candidate parent-age
ranges, cumulative-$Z$ paths) depends only on the pair table and the model
dimensions, so it is precomputed outside the AD tape and the evaluation is
whole-vector gathers with a single recursion over the cohort lag.

```r
fit0 <- sam.fit(dat, conf, defpar(dat, conf))
fit0$conf$ckmrScale <- 1000            # numbers-at-age are in thousands

## simulate a study design, or build a real one with ckmrData()
ckmr <- simulateCKMR(fit0, years = 2010:2014, n = rep(20000, 5))

dat2 <- setup.sam.data(..., ckmr = ckmr)
conf$ckmrScale <- 1000; conf$usePOP <- 1; conf$useHSP <- 1
fit <- sam.fit(dat2, conf, defpar(dat2, conf))
ckmrtable(fit); ckmrplot(fit)
```

By default CKMR adds no estimated parameters: $\psi$ (`conf$ckmrPsi`) and the
abundance scale (`conf$ckmrScale`, the multiplier from model numbers to
individuals) are both fixed. Close-kin probabilities are inversely proportional
to absolute abundance, so `ckmrScale` must match the units of the catch data.
Setting `conf$ckmrEstimatePsi <- 1` estimates $\psi$ instead, as
$\exp(\texttt{logPsim1}) + 1$ so that $\psi > 1$; it is then `ADREPORT`ed with a
delta-method standard error. Note that the half-sibling likelihood can be
bimodal in $\psi$, so seed such a fit from the baseline assessment rather than
from `defpar` defaults (`testmore/babyM/script.R` shows the pattern).

The standard CKMR assumptions apply and are worth stating: sampling is lethal
(an adult cannot be the parent of an animal born after it was sampled); the sex
ratio is 50:50 with the same fecundity-at-age in both sexes, which is what makes
the factors 2 and 4 correct; cross-cohort full siblings are negligible, so the
half-sibling expression is really $E[\#\text{shared parents}]$; same-cohort
pairs carry no half-sibling information here and are dropped; survival between
birth years uses whole-year $Z$ sums, ignoring the `propF`/`propM` within-year
spawning offset; and the pairs are not independent, so this is a composite
likelihood and nominal standard errors on CKMR-informed quantities are
optimistic.

### Close-kin by length

Fecundity is really driven by length, not weight-at-age, and for a genotyped
fish it is length that gets measured - age is at best inferred. `samjr` carries
a parallel length-based formulation (`conf$usePOPL` / `conf$useHSPL`, data in
`data$ckmrl`, everything named `ckmrl*` alongside the age-based `ckmr*`),
following Bravington's *Length and Age in CKMR* (August 2025).

Length at age is log-normal about a von Bertalanffy mean, with the growth
parameters fixed in `conf` (`ckmrlLinf`, `ckmrlK`, `ckmrlT0`,
`ckmrlSdLogLength`). Fecundity is $\phi(\ell) = (\ell/\ell_{ref})^{\psi}$ -
note $\psi$ is a **length** exponent here, so with $W \propto \ell^3$ a weight
exponent of 1.5 in the age-based model corresponds to 4.5. For a pair observed
at $(\ell_p, y_p)$ and $(\ell_j, y_j)$,

```math
P_{\mathrm{POP}} = 2 \sum_{a_p, a_j} P[a_p|\ell_p,y_p]\, P[a_j|\ell_j,y_j]\,
  \frac{\mathrm{MO}_{a_p',b}\;\phi(\hat\ell)}{\mathrm{TRO}_b},
\qquad b = y_j - a_j
```

summed over both assignments of parent and offspring, where $a_p'$ is the
parent's age in year $b$ and $\hat\ell = \bar\ell_{a_p'}\,\ell_p/\bar\ell_{a_p}$
retrojects its length by holding its length-at-age quantile. The half-sibling
term sums the age-based expression over both animals' possible ages, with the
unobserved shared parent's length integrated out exactly. Because it keeps its
length-at-age quantile for life, the needed expectations are log-normal
moments with closed forms - `E[phi] = phibar * exp(psi^2 sd^2 / 2)` and, for
one fish at two ages, `E[phi_a phi_a'] = phibar_a phibar_a' * exp(2 psi^2
sd^2)` - so there is no quadrature and no accuracy parameter. This is exact
only while fecundity is a pure power of length and maturity is indexed by age;
see `lenCKMR.tex`.

$P[a|\ell,y]$ combines the length-at-age density with the **population** age
composition. Selection, by the fishery or by whoever picks fish for genotyping,
is taken to act on length and year rather than on age, so it cancels out of the
conditional distribution once the length is known and the sample proportions
match the population ones; using the catch at age would count selectivity
twice.

```r
conf$ckmrlLinf <- 120; conf$ckmrlK <- 0.30; conf$ckmrlSdLogLength <- 0.12
conf$ckmrlRefLength <- 100; conf$ckmrlPsi <- 4.5; conf$ckmrlScale <- 1000
ckl <- simulateCKMRL(fit0, years = 2010:2014, n = rep(20000, 5), nBin = 8)
dat <- setup.sam.data(..., ckmrl = ckl)
conf$usePOPL <- 1; conf$useHSPL <- 1
fit <- sam.fit(dat, conf, defpar(dat, conf))
ckmrltable(fit)
```

As with the age-based version `psi` is fixed by default and adds no estimated
parameter; `conf$ckmrlEstimatePsi <- 1` estimates it. Unlike the age-based
table, pairs from the *same* (year, length) cell are kept - two fish of equal
length in one year need not be the same age.

A fish in the plus group is `maxAge` or older, so it is longer, more fecund
and born earlier than `maxAge` alone implies. `conf$ckmrlPlusExtra` (default
10) spreads the plus group over that many true ages beyond `maxAge`, with
weights from the survival recursion, and length keeps growing along the von
Bertalanffy curve. Checked against the kinship projection equation, setting it
to 0 (plus-group fish taken as exactly `maxAge`) biased pairs involving large
fish by up to a factor of 50, while covering all true ages reproduced the
parent-offspring probabilities to rounding error. Choose it so that few
plus-group fish survive beyond it, roughly 7 divided by the plus-group
mortality for 0.1% accuracy.

### Estimation

Random effects are
$\log N$, $\log F$, plus the GMRF latent matrices and any imputed
missing observations. Fixed effects are the sd / correlation
parameters, $Q$, recruitment hyperparameters, and the GMRF means and
$\phi$'s. Estimation is the standard Laplace approximation provided by
RTMB:

```r
obj <- RTMB::MakeADFun(makeLikelihood(dat), parameters,
                       random = c("logN", "logF", ...))
opt <- nlminb(obj$par, obj$fn, obj$gr)
sdr <- RTMB::sdreport(obj)
```

`sam.fit` wraps that with sensible defaults (3 Newton steps,
parameter-name-aware bounds, and an `sdreport` with joint precision).

## Tables, plots, and forecasting

| function | what it returns |
| --- | --- |
| `ssbtable`, `fbartable`, `rectable`, `catchtable`, `tsbtable` | year x (Estimate, Low, High) |
| `ntable`, `faytable`, `caytable` | year x age, point estimates |
| `qtable` | catchabilities by fleet x age |
| `partable`, `modeltable` | parameter / model summaries |
| `modelDescription` | prose description of the fitted model |
| `ssbplot`, `fbarplot`, `recplot`, `catchplot`, `tsbplot` | summary plots |
| `selplot`, `srplot`, `fitplot`, `dataplot`, `parplot`, `sdplot`, `corplot` | diagnostic plots |
| `residuals` (and `plot`/`print` methods) | OSA residuals via `RTMB::oneStepPredict` |
| `procres` | joint-sample process residuals for $\log N$ and $\log F$ |
| `residplot` | p-value heatmaps (bias, variance, age/time correlation, mean-variance, normality) |
| `forecast` | short-term stochastic forecast |
| `ypr`, `yprtable`, `yprplot` | yield-per-recruit analysis |
| `referencepoints`, `deterministicReferencepoints` | deterministic reference points (`Fmsy`, `Fmax`, `F35%SPR`, `Fcrash`, ...) with delta-method CIs |
| `perRecruitClosure`, `perRecruitTable` | per-recruit / equilibrium evaluator |
| `srProperties`, `srEquilibriumR`, `srGradAt0`, `predictLogR`, `recPars` | stock-recruit model helpers |
| `parseRefpoint` | parse a reference-point spec (`"MSY"`, `"0.35SPR"`, `"F=0.2"`, ...) |
| `hcr`, `icesAdviceRule`, `hcrFun` | stochastic harvest control rule projections |
| `addRecruitmentCurve` | overlay the fitted SR curve (with CI) on `srplot` |
| `ckmrData`, `simulateCKMR` | build / simulate a close-kin mark-recapture pair table |
| `ckmrlData`, `simulateCKMRL`, `ckmrltable` | the same, by length rather than age |
| `ckmrtable`, `ckmrplot` | observed vs expected close-kin pair counts |
| `retro`, `runwithout`, `leaveout`, `mohn` | retrospective and leave-one-out tools |
| `jit` | jitter starting values, refit |
| `simulate`, `simstudy` | simulate from the fitted model / parametric bootstrap |
| `c.sam` | combine multiple `sam` fits into a `samset` |
| `coef`, `logLik`, `nobs`, `AIC`, `summary` | standard S3 methods on a `sam` fit |
| `read.ices`, `read.surveys`, `read.data.files` | read ICES / SAM input files |
| `write.ices`, `write.surveys`, `write.data.files` | inverse writers |
| `loadConf`, `saveConf` | round-trip a `conf` list to / from disk |
| `getFleet`, `reduce` | extract a fleet / subset a dataset |

`forecast.sam` projects forward year by year with the same survival
recursion as the fitted model: each cohort carries over as
$N_{a,y} = N_{a-1,\,y-1}\,e^{-Z_{a-1,\,y-1}}$ (with the oldest age
accumulating as a plus group), where $Z_{a,y} = F_{a,y} + M_{a,y}$. The
fitted joint precision is used to draw initial state perturbations,
recruitment is resampled from `rec.years`, and biology can be either
averaged over `ave.years` or sampled from the GMRF process models.

`referencepoints` locates deterministic reference points on a biology
and selectivity averaged over chosen years: per-recruit points such as
`Fmax` and `F35%SPR` on any fit, plus SR-equilibrium points such as
`Fmsy`, `F0.2B0`, and (for compensatory Beverton-Holt) `Fcrash` once
the fit carries a Ricker or Beverton-Holt recruitment. Confidence
intervals are propagated by the delta method over the joint precision.
`hcr` and `icesAdviceRule` run year-by-year stochastic projections
under a trapezoidal $\bar F$-vs-SSB harvest control rule. Both mirror
the reference-point catalogue of SAM's `stockassessment` package
(Albertsen & Trijoulet, 2020).

## Repository layout

```
samjr/
  samjr/             # the R package
    R/               # source (see R/likelihood.R for the model,
                     #          R/ckmr.R for close-kin mark-recapture)
    data/            # nscodData, nscodConf, nscodParameters
    man/             # roxygen-generated .Rd files
    tools/           # build-nscod-data.R
  testmore/          # 29 end-to-end test cases (script.R + res.EXP)
  Makefile           # see `make help`
```

## Development

```sh
make doc        # regenerate man/*.Rd and NAMESPACE from roxygen
make install    # doc + R CMD INSTALL
make build      # doc + R CMD build (produces samjr_*.tar.gz)
make check      # build + R CMD check --as-cran
make data       # rebuild data/nscod*.rda from testmore/nscod
make testmore   # run every testmore/<dir>/script.R; pass = bit-identical
```

`make -j N testmore` runs the testmore suite in parallel. Each test is
self-contained (no shared state), so parallel speedup is essentially
linear in cores.

## Acknowledgements

samjr exists because of the work that went into
[SAM](https://github.com/fishfollower/SAM) and
[RTMB](https://kaskr.r-universe.dev/RTMB) - this package is a small
pure-R restatement of the SAM model on top of RTMB and owes everything
to those projects.

## License

GPL-2.
