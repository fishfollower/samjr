# samjr testmore status

Each subdirectory has a `script.R`, most of them derived from a
corresponding SAM `testmore` example with `library(stockassessment)`
swapped for `library(samjr)`. The script runs the example, writes
`res.out`, and the test passes if `res.out` matches `res.EXP`
byte-for-byte.

Run all scripts and tally results with:

```
./run-all.sh
```

or, in parallel:

```
make -j N testmore
```

from the repository root.

## Current status: all 34 pass

As of 2026-11-21 (`make testmore`).

### Fits, tables, residuals and forecasts

`nscod`, `nscodFidx`, `nscodsw`, `nscodcovar`, `nscodXtraSd`,
`nscodMatIdx`, `nscodplusgroup`, `nsher`, `bfte2014`, `codIN3Ben`,
`jit`, `mack`, `neaHaddockPredVar`, `newtable`, `nscodbiopro`,
`nscodswcwmofor`, `parallel`, `procres`, `reduced`, `residplot`,
`residuals`, `whbrecpred`.

`nscodMatIdx` adds a mature-fish index (fleet type 4). `nscodplusgroup`
fits with the plus group switched off for one fleet
(`conf$maxAgePlusGroup <- c(1, 1, 0)`).

`newtable` compares samjr's tables against a snapshot of SAM
(`stockassessment 0.12.0`) tables saved as `newtable/tabSAM.rds`. The
test no longer needs SAM installed at run time; regenerate the snapshot
with `tools/build-tabSAM.R` or by running `extractTables(fitSAM)`
inside an interactive SAM session.

`nscodbiopro` and `nscodswcwmofor` use a samjr-generated `res.EXP`
rather than SAM's reference output. samjr's forecast uses the standard
year-y-1 survival convention `Z[y-1] = F[y-1] + M[y-1]` (consistent
with samjr's and SAM's own likelihoods), whereas SAM's `forecast.R`
mixes `Z = F[y-1] + nm[y]`. The discrepancy surfaces only when the
forecast horizon falls outside the natMor data range and uses
`ave.nm`.

`whbrecpred` (blue whiting) is samjr-only: it fits recruitment codes 0,
62 and 102 (wsc scaled by 1e6), peels 10 years with `retro`, predicts
recruitment one and two years ahead from each peel with `forecast(...,
useRproc = TRUE)`, and writes the RMSE of log(predicted / full run) per
code and horizon. Runs in about 65s. `plotscript.R` (not part of the
test) overrides `srCodes`, `nPeel` and `resFile` before sourcing
`script.R` to run codes 0, 1, 2, 62 and 102 with 15 peels, writes the
RMSEs to `recpred.out` and plots both horizons to `recpred.pdf` (about
150s).

### Reference points and harvest control rules

`cis`, `crash_ext`, `msy`, `perrecruit`, `xspr_xb0` and `yprparity`
compare `referencepoints` / `deterministicReferencepoints` estimates
with SAM 0.12.0 output; `cis` checks the confidence intervals within a
tolerance. `hcr` checks the trapezoidal rule against exact algebraic
answers, and `hcr_plots` checks that the HCR plot methods run without
error.

`hcrsam` compares `hcrFun` with SAM's rule function (`C_hcrR`) on a grid
of SSB values for four rule settings, including `Forigin > 0`. SAM's
values come from the snapshot `hcrSAM.rds`; rebuild it with
`make testmore/hcrsam/hcrSAM.rds` (needs stockassessment). Only the rule
is compared, because SAM 0.12.0's `hcr()` projection stops with
"Forecast type not implemented".

`forecastsam` compares `forecast()` with SAM's for `fscale`, `fval`,
`catchval`, `landval` and a mix of them (nscod, 100 simulations, same
random draws). `res.EXP` is SAM's own output (stockassessment 0.12.1):
the same script run with `library(stockassessment)`. M is set equal in
2011-2015, because the two packages time M differently (see above).

`forecastnoF` does the same for a stock where ages 1 and 2 have no F
(`keyLogFsta` -1, data from `codIN3Ben`), including forecasts without F
process noise and deterministic ones, and checks the ages of the `procres`
residuals. The log(F) line of `procres` in `res.EXP` is not SAM's, as SAM
labels those ages 1-7 instead of 3-10.

`forecastmap` checks that a forecast uses the `map` of the fit: with
stock weights as a process and one parameter fixed at its estimate, a
13 year forecast must equal the one from the ordinary fit. Data from
`nscodbiopro`. `res.EXP` has the ordinary fit in both columns.

`ssbnoF` compares fits with SAM's when ages 1 and 2 have no F and half
of F is before spawning (`propF` 0.5), so SSB in the likelihood must use
F = 0 at those ages: Beverton-Holt, Ricker and an SSB index, plus a
Beverton-Holt fit with `propF` 0. Data from `codIN3Ben` with maturity at
age 2 set to 0.5 and a made-up index. `res.EXP` is SAM's output.

`hcrcheck` checks the `hcr()` projection with recruitment noise switched
off: at constant F it settles at the per-recruit SPR and YPR (nscod
random-walk fit) and at the Ricker and Beverton-Holt equilibria (NEA
saithe, data from `customsr`), and each year's Fbar equals
`hcrFun(SSB)` under the rule.

### Tables and plots

`plottables` checks that `qtable` is right when one catchability is fixed
by `map`, and that `residplot` gives the same when the residuals are
sorted differently. Data from `nscod`. `res.EXP` has the ordinary
results in both columns.

### Custom recruitment

`customsr` checks that a user-supplied `logSRfun` / `logSRinit`
reproduces the built-in Ricker and Beverton-Holt fits (NEA saithe,
1960-2020): same nll and same SR parameters at convergence.

`customsrdown` checks that the custom function is also used after the
fit: `recPars`, `retro`, `leaveout`, `jit`, `simstudy`, Fmsy and `hcr`
must give the same for a custom Beverton-Holt as for the built-in one.
MSY must stop for a function that depends on year or has depensation,
and `hcr` for the first of these. Data from `customsr`. `res.EXP` has the built-in
results in both columns.

`dsim` fits the same data twice: with random-walk recruitment
(`model.cfg`) and with dsem recruitment (`conf.cfg`,
`stockRecruitmentModelCode` 3), where `$dsem_specification` gives
log-recruitment a random walk plus an estimated slope on the
`WSCt-1_JanDec_ERA5` covariate from `dsem_timeseries.csv`. It writes
both parameter tables.
