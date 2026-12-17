# samjr

<img src="img/samjrlogo2.webp" align="right" width="140" alt="samjr badge">

A minimal, pure-R reimplementation of the
[State-space Assessment Model (SAM)](https://github.com/fishfollower/SAM)
built on top of [RTMB](https://kaskr.r-universe.dev/RTMB).
samjr trades C++ for readable R while keeping bit-identical fits to SAM
on every test case shipped with the package.

> **Status.** A small subset of SAM, with the canonical North Sea cod
> workflow as the reference example. All 34 testmore scripts pass,
> covering fits, tables, residuals, forecasts, reference points and
> harvest control rules; see [`testmore/STATUS.md`](testmore/STATUS.md).

## Why samjr?

* **Readable.** The full state-space likelihood lives in
  [`samjr/R/likelihood.R`](samjr/R/likelihood.R) (under 500 lines of base R).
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
remotes::install_github("fishfollower/samjr/samjr")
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
* `srmode = 2`: Beverton-Holt, $R(S) = \alpha + \log S - \log(1 + e^{\beta} S)$;
* `srmode = 62`: AR(1), $R(\cdot) = \mu + \rho(\log N_{a_{\min},\,y-1} - \mu)$, with the
  first year drawn from the stationary distribution;
* `srmode = 102`: AR(1) with a covariate in the mean,
  $`R(\cdot) = (1 - \rho)(\mu + \alpha\,\mathrm{wsc}_{y-1}) + \rho \log N_{a_{\min},\,y-1}`$,
  where `wsc` is read from an optional `wsc.dat` (or `setup.sam.data(wsc = )`);
* `srmode = 3`: dsem, log-recruitment modelled jointly with covariate time
  series (see [Recruitment as a dsem](#recruitment-as-a-dsem));
* a user-supplied function: `sam.fit(..., logSRfun = function(S, pv) ...,
  logSRinit = )` sets $R(S)$ = `logSRfun(S, pv)` and overrides `srmode`.
  The parameter vector `pv` is estimated, with its length set by
  `logSRinit`; `logSRfun` must use AD-compatible operations only.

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

### Recruitment as a dsem

With `srmode = 3` (`conf$stockRecruitmentModelCode <- 3`), log-recruitment
is modelled jointly with covariate time series as a dynamic structural
equation model (dsem). The years-by-variables matrix $X$ holds the
covariates and, in column `logN1`, the log-recruitment
$\log N_{a_{\min},y}$. Its distribution is the GMRF

```math
\mathrm{vec}(X) \sim \mathcal{N}\left(\mathrm{vec}(\mathbf{1}\mu^\top),\; Q^{-1}\right),
\qquad
Q = (I - P)^\top (G^\top G)^{-1} (I - P),
```

where $P$ holds the one-headed path coefficients (simultaneous or
lagged) and $G$ the two-headed paths (standard deviations). The paths
are given in dsem arrow notation in `conf$dsem_specification`, one per
line as `from -> to, lag, parameter, start`. A parameter of `NA` fixes
the coefficient at `start`, and a variance is added for every variable
that has none. The `dsim` test case uses a random walk in
log-recruitment plus an estimated effect of a covariate in the same
year:

```r
conf$stockRecruitmentModelCode <- 3
conf$dsem_specification <- "
  logN1 -> logN1, 1, NA, 1
  WSCt.1_JanDec_ERA5 -> logN1, 0, slope
"
```

In a `.cfg` file the same specification is a quoted string under
`$dsem_specification` (see `testmore/dsim/conf.cfg`). The covariates come
from `dsem_timeseries.csv` (read by `read.data.files`) or the
`dsem_timeseries` argument of `setup.sam.data`: a data frame with a `Year` column
and one column per covariate, matched to the model years. Variable names
must match the column names as `read.csv` makes them
(`WSCt-1_JanDec_ERA5` becomes `WSCt.1_JanDec_ERA5`).

Observed covariate values are fixed; missing values (`x_tj`) and the
means $\mu$ (`mu_j`) are random effects, and the path coefficients
(`beta_z`) are fixed effects. The recruitment variance comes from the
dsem, so `defpar` maps off $\sigma_R$ (`logSdLogN[1]`). With
`forecast(fit, ..., useRproc = TRUE)`, future recruitment is drawn from
the fitted dsem given the covariates in `dsemFuture` (default: the fit's
own series), and missing future covariate values are simulated.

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
$`\exp([\texttt{logSdLogObs}]_{\texttt{keyVarObs}})`$ but, as in SAM, can be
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

### Estimation

Random effects are
$\log N$, $\log F$, plus the GMRF latent matrices, any imputed
missing observations and, with dsem recruitment, the missing covariate
values and the dsem means. Fixed effects are the sd / correlation
parameters, $Q$, recruitment hyperparameters (including the dsem path
coefficients), and the GMRF means and $\phi$'s. Estimation is the standard Laplace approximation provided by
RTMB:

```r
dat <- samjr:::toJrDat(data, conf)
obj <- RTMB::MakeADFun(samjr:::makeJrLikelihood(dat, conf), parameters,
                       random = c("logN", "logF", ...))
opt <- nlminb(obj$par, obj$fn, obj$gr)
sdr <- RTMB::sdreport(obj)
```

`sam.fit` wraps that with sensible defaults (3 Newton steps,
parameter-name-aware bounds, and an `sdreport` with joint precision).

### Simulation and consistency checks

```r
simulate(fit, nsim = 10)                       # conditional: states fixed, new observations
simulate(fit, nsim = 10, conditional = FALSE)  # full: logF, logN and observations
simstudy(fit, nsim = 10)                       # refit to conditional simulations

chk <- consistency(fit, n = 200)               # RTMB::checkConsistency on the fit
summary(chk)                                   # joint / marginal p-values and bias
```

The conditional simulation holds every latent state at its estimate and
redraws only the observations. The full simulation draws $\log F$ and
$\log N$ from the process equations above and then the observations
given those states. The initial states $\log N_{\cdot,1}$ and
$\log F_1$ have flat priors and are held at their estimates, except
under AR(1) recruitment (`srmode` 62 and 102), where the first
recruitment is drawn from the stationary distribution. Missing
observations are simulated like the others. With `full.data = FALSE`
the raw RTMB output is returned, including the simulated $\log N$ and
$\log F$.

`consistency` runs `RTMB::checkConsistency` on the fit using the full
simulation. A small joint p-value means the simulation does not match
the likelihood; the marginal p-value and the estimated bias assess the
Laplace approximation. Full simulation, and therefore `consistency`, is
not available with the GMRF biology processes, dsem recruitment
(`srmode = 3`) or tag fleets.

## Tables, plots, and forecasting

| function | what it returns |
| --- | --- |
| `ssbtable`, `fbartable`, `rectable`, `catchtable`, `tsbtable` | year x (Estimate, Low, High) |
| `ntable`, `faytable`, `caytable` | year x age, point estimates |
| `qtable` | catchabilities by fleet x age |
| `partable`, `modeltable` | parameter / model summaries |
| `tableit`, `plotit` | table / plot any ADREPORT quantity (e.g. `"logssb"`) with Estimate, Low, High |
| `modelDescription` | prose description of the fitted model |
| `ssbplot`, `fbarplot`, `recplot`, `catchplot`, `tsbplot` | summary plots |
| `selplot`, `srplot`, `fitplot`, `dataplot`, `parplot`, `sdplot`, `corplot` | diagnostic plots |
| `predstdplot` | observation SD against prediction for fleets with a prediction-variance link (`conf$predVarObsLink`) |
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
| `retro`, `runwithout`, `leaveout`, `mohn` | retrospective and leave-one-out tools |
| `jit` | jitter starting values, refit |
| `simulate`, `simstudy` | conditional or full (`conditional = FALSE`) simulation from the fitted model / parametric bootstrap |
| `consistency` | Laplace-approximation consistency check via `RTMB::checkConsistency` |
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
recruitment is resampled from `rec.years` (or, with `useRproc = TRUE`,
simulated from the fitted recruitment process for `srmode` 0, 1, 2,
3 (dsem), 62 and 102; Ricker and Beverton-Holt use the simulated SSB
`minAge` years earlier), and biology can be either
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
    R/               # source (see R/likelihood.R for the model)
    data/            # nscodData, nscodConf, nscodParameters
    man/             # roxygen-generated .Rd files
    tools/           # build-nscod-data.R
  testmore/          # 34 end-to-end test cases (script.R + res.EXP)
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
make readme     # rebuild README.pdf from README.md (pandoc + xelatex)
```

`make -j N testmore` runs the testmore suite in parallel. Each test is
self-contained (no shared state), so parallel speedup is essentially
linear in cores.

## Acknowledgements

samjr exists because of the work that went into
[SAM](https://github.com/fishfollower/SAM) and
[RTMB](https://kaskr.r-universe.dev/RTMB) - this package is a small
pure-R restatement of the SAM model on top of RTMB and owes everything
to those projects. The dsem recruitment code
([`samjr/R/dsem.R`](samjr/R/dsem.R)) is adapted from the
[dsem](https://CRAN.R-project.org/package=dsem) package.

## License

GPL-2.
