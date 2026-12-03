# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

Discontinuity.jl (module `Discontinuity`): three Stata packages from the same group of authors, in native Julia. The user's brief, given on 30 November 2026, in their words: "can you start working on a rdrobust + rddensity + binsreg combined package in native Julia?"

- rdrobust 11.1.1 (Calonico, Cattaneo, Farrell and Titiunik): `rdrobust`, `rdbwselect`, `rdplot`.
- rddensity 3.0 (Cattaneo, Jansson and Ma), with lpdensity 3.0.1: `rddensity`, `rdbwdensity`, `rdplotdensity`, `lpdensity`, `lpbwdensity`.
- binsreg 2.2 (Cattaneo, Crump, Farrell and Feng): `binsreg`, `binsregselect`, `binstest`, `binspwc`, with `absorb()` (reghdfe 6.13.1's estimator), `binsqreg`, `binsglm`, `binslogit`, `binsprobit`. Not yet: binstest and binspwc with `estmethod` other than least squares (qreg, logit, probit, glm), whose fits now exist in qreg.jl and glm.jl; logitopt, probitopt, glmopt and qregopt.

Where things stand (1 December 2026): all three components are redesigned for Julia (below). Each was first ported line by line from Stata's code (rddensity and binsreg by agents); the ports are frozen in `test/reference/` and the redesign is tested against them on random data as well as against Stata. On 1 December 2026 the user asked for git, a README, absorb(), binsqreg and binsglm ("yes please do these"): all are in. absorb() was written by the lead; binsqreg and the GLM commands were built by two agents in git worktrees (branches binsqreg and binsglm-port, merged into main), designed for Julia from the start (no line-by-line port, so no reference module). The repository is on git, branch `main`, local only (no remote).

## Decisions

Settled by the user on 30 November 2026:

- The licence is GPL-3, as the upstream packages' (R, Python and Stata alike). The code derives from theirs, which a GPL licence allows and an MIT one would not; the user's other packages are MIT. Keep the GPL notice in each component's entry file.
- The name is Discontinuity.jl. It is free in the General registry; RegressionDiscontinuity.jl (nignatiadis) and Binscatters.jl (matthieugomez) are registered and are other packages.
- Stata decides the reference numbers ("Stata first"). The latest Stata versions are installed (below) and the fixtures come from them; R is used only where Stata gives no answer.
- After the first, line-by-line port of rdrobust, the user asked for a design that suits Julia: "why would we rewrite the stata code line-by-line? would it not make more sense to rearchitect it in a way that takes advantage of Julia's strengths?", and then "No start working on this directly - 1e-8 is fine". So Stata's numbers are the contract, to a relative 1e-8 with an absolute floor scaled to each spec; the architecture is free. A line-by-line port is kept in `test/reference/` and the redesign is tested against it on random data.

Still open. Claude chose these while building and the user has not seen them; do not treat them as settled:

- Function names are the Stata commands'. Each takes a table and column names, `rdrobust(table, :y, :x; kw...)`, and plain vectors, `rdrobust(y, x; kw...)`; `rdrobust(table, [:y1, :y2], :x)` fits several outcomes on one layout.
- Keywords are Stata's option names. A choice is a symbol (`kernel = :triangular`, `bwselect = :mserd`, `vce = :hc1`, `masspoints = :adjust`), an on/off option a Bool, a bandwidth a number or a `(left, right)` tuple, and a cluster or a set of covariates a column name (or a vector or matrix with the vector method): `vce = :cr1, cluster = :cl`, `covs = [:z1, :z2]`. Kernels are also types (`Triangular()`, ...), and a user may add one.
- Results are structs whose fields carry what Stata leaves in `e()`, under the same names where Julia allows, with StatsAPI methods where they mean something and a `show` method that prints Stata's table. binsreg's interface choices are listed under its heading below.

When the user settles one, record it here with its date.

## Layout

```
src/Discontinuity.jl      module, imports, includes; each component exports its own names
src/common.jl             DiscontinuityError, columns, missing values, Stata's percentile and variance,
                          kernel weights for vectors, Mata's cholinv / pinv, quadcross
src/rdrobust/             rdrobust, rdbwselect, rdplot (entry file rdrobust.jl)
src/rddensity/            rddensity, rdbwdensity, rdplotdensity, lpdensity, lpbwdensity (entry rddensity.jl)
src/binsreg/              binsreg, binsregselect, binstest, binspwc, binsqreg, binsglm, binslogit, binsprobit
                          (entry binsreg.jl)
src/precompile.jl         the precompile workload, a block per component
ext/                      DiscontinuityChartsExt: Charts.chart(::RDPlot)
test/runtests.jl          helpers (readtable, readfixture, fixturematrix, selected); includes the files below
test/rdrobust.jl          rdrobust, rdbwselect and rdplot against Stata; input, errors, printing, several outcomes
test/reference.jl         each redesign against its frozen port in test/reference/ on random data: RDReference
                          (rdrobust, rdbwselect), RDPlotReference, DensityReference, BinsregReference
test/rddensity.jl, test/binsreg.jl, test/absorb.jl (binsreg's absorb(); reuses binsreg.jl's helpers),
test/binsqreg.jl (qreg, bsqreg and binsqreg; reuses binsreg.jl's helpers),
test/binsglm.jl (logit, probit, glm and binsglm, binslogit, binsprobit; reuses binsreg.jl's helpers)
test/stata/common.do      `fit "spec" command ...` and `plotfit`: run a command, write its e() to the fixture file
test/stata/<component>.do the fixtures of one component, written to test/fixtures/<component>.csv
test/stata/make_sample.jl, make_rddensity_sample.jl and make_binsglm_sample.jl write the made-up samples
test/neighbours/          an environment with Charts.jl and Wrangle.jl ([sources], Julia 1.11 or later)
benchmark/                make_data.jl, stata_bench.do, bench.jl: Julia against Stata on made-up data
                          (rdrobust, rdbwselect, rdplot, rddensity, binsregselect, binsreg)
README.md                 for users: what the package is, quick start, how it is checked, speed
upstream/                 the four upstream repositories (R, Python, Stata, Mata sources); ignored by git
```

The shared sample (1,500 rows) has a continuous running variable `x` on (-1, 1) with cutoff 0, `xd` (the same rounded to 51 mass points), outcomes `y`, `yd` (on `xd`) and `yf` (fuzzy, with treatment `t`), covariates `z1`, `z2`, `z3`, 60 clusters `cl`, weights `w` and three groups `g`, with a few missing values in `y`, `z1` and `cl`. `rddensity_sample.csv` has a density that jumps at 50, missing values and heaping.

Test-selection words: each testset is guarded by `selected("word")`, and `Pkg.test(test_args = [...])` matches the word, not the testset's title. The words are `rdrobust`, `rdbwselect`, `rdplot`, `reference`, `rddensity`, `binsreg`, `absorb`, `binsqreg` and `binsglm`.

## Conventions

- Design for Julia; Stata's output is the contract. The rdrobust redesign is the model: data laid out once (sorted by distance from the cutoff), one pass per fit, nothing copied per window, types for kernels and variance estimators, independent work on threads only where results cannot depend on the split. Before redesigning a port, freeze it in `test/reference/` and add a random-design testset to `test/reference.jl`.
- Fixtures are Stata's own numbers: each `test/stata/<component>.do` loads `common.do`, reads the sample with `import delimited ..., asdouble`, and calls `fit` once per specification. `fit` writes every e() scalar and matrix element with `%24.17g` (Stata's `export delimited` keeps 12 significant digits for small numbers, too few).
- Tests compare to a relative 1e-8 with an absolute floor of 1e-8 times the spec's scale (`close_to` in `test/rdrobust.jl`). Simulated quantities (uniform bands, binstest and binspwc p-values) are compared loosely, saying so. Where Stata loses precision, compare with 256-bit arithmetic instead, as `test/rddensity.jl` does.
- Where Stata's number is evidently wrong, compute the correct one, test both numbers and list the case below (the rule the user gave Omnibus.jl on 29 November 2026).
- Use nothing newer than Julia 1.10. Errors are `DiscontinuityError`s (`fail(msg)`); warnings Stata prints go through `@warn`.
- Docs and comments use British spelling and plain sentences.
- Stata's batch logs print the licence holder and serial number in their header. Delete a log after reading it; `.gitignore` leaves `*.log` out.

## rdrobust, rdbwselect, rdplot

The redesign (30 November 2026), in `src/rdrobust/`:

- `design.jl`: `RDDesign` holds each `Side` of the cutoff with its rows ordered by distance from the cutoff, nearest first (one sort serves both sides), so a bandwidth's window is the first n(h) rows, found by bisection (`window`). Ties, distinct-value counts and cluster codes are computed once. Kernels (`RDKernel`) and variance estimators (`NearestNeighbour`, `Heteroskedastic`, `Clustered`) are types. `bothsides` runs the two sides on two tasks when Julia has threads and the sample has 200,000 rows or more (below that the tasks cost more than they save).
- `fit.jl`: a fit is one pass of moments Σ w r^k and Σ w r^k D with r = (x - c)/h; the Gram matrix is a Hankel slice, so all pilot fits at the first bandwidth share one pass. The bias-corrected coefficients have a closed form, β_p - (h/b)^(p+1) G_p⁻¹ L β_q[p+1], so they need no pass. The meat of each variance is summed row by row (Hankel moments, or scores and moments by cluster for CR1 to CR3), never through a matrix of rows. The scaled basis makes Stata's standardisation of x and y unnecessary: the selectors do not depend on units (Stata's own runs with and without `stdvars` agree to 1e-12), so `stdvars` is accepted and ignored.
- `bandwidth.jl`: the selection, with a `Pilot` per side that caches the fits at the first bandwidth and the nearest-neighbour residuals by window.
- `estimate.jl` (`rdrobust`, `rdrobust_design`), `outcomes.jl` (several outcomes on one layout, on threads), `select.jl` (`rdbwselect`), `show.jl`, `options.jl`, `numerics.jl`.
- `plot.jl` (`rdplot`, redesigned the same day): the sides are the two ranges of the rows sorted by x. The polynomial fit sums moments in one pass in powers of (x - c)/h. The numbers of bins come from moments in powers of (x - c)/range on each side (`binnumbers`), so they do not change with the level of x, and the order drops from 4 to 3 or 2 only when a side has too few distinct values. Under `STATA_RAW_POWERS[] = true` they come from powers of x itself, as Stata fits them, and whether Mata's cholinv fails on that matrix decides when the order drops. Their terms are one pass over neighbouring rows. Distinct values and bins are counted on the sorted rows. The port before the redesign is `test/reference/RDPlotReference.jl`.

Tests: 117 Stata specifications (67 rdrobust, 11 rdbwselect, 28 rdplot, 4,049 numbers plus rdplot's bins), 192 random specifications against the line-by-line port (2,797 numbers) and 100 random rdplot specifications against its port (501 checks), all within 1e-8. Most agree with Stata to 2e-10.

What matching Stata took (found in the line-by-line port, still true):

- Stata has no negative zero. A column holding -0.0 and 0.0 had one more distinct value in Julia, which moved the mass-point pilot bandwidth by 0.4%. `floats` adds 0.0 to every value it reads.
- Mata's `rangen(a, b, n)` steps by (b - a)/(n - 1) and sets the last point to b exactly.
- Mata's `cholinv` returns missing when a diagonal element of the Cholesky factor is at most 1e-13 trace/n; `pinv` and `rank` treat singular values up to epsilon * rows * max as zero.
- Mata's `quadcross` sums in quad precision. The line-by-line port needed double-double sums to stay within 1e-9; the redesign's scaled basis is better conditioned and stays within 1e-8 with plain sums (largest gap 2.5e-7 on an estimate of 0.004 whose standard error is 1.7).

Where the port parts from Stata on purpose (each tested with Stata's number beside it):

- rdplot keeps two things in float variables, Stata's default type: the edges of quantile-spaced bins (`pctile`) and the covariate-adjusted fitted values (`predict`). An observation on an edge can fall in the bin below, and the bins' standard errors carry an error of about 1e-7. The port keeps both in double precision; `Discontinuity.STATA_FLOATS[] = true` reproduces Stata, and the tests use it.
- In the default display of a fuzzy design, Stata prints the first stage's conventional interval under "Robust Inference"; `show` prints the robust one. Stored results are unaffected.
- Stata orders covariates alphabetically (`ds, alpha`); the port keeps the user's order. rdplot reads its covariates from the list before collinear ones are removed (rdplot.ado, line 341); the port uses the reduced list.
- rdplot fits the bin-count polynomial in (x − c)/range by default, so the counts do not change with the level of x; Stata's raw powers are behind `Discontinuity.STATA_RAW_POWERS[] = true`. The two differ where the level of x is large relative to its spread.

Speed (Julia 1.12, best of five, a busy machine): on a million rows rdrobust takes 0.12 to 0.15 s against 0.56 s for the line-by-line port, and allocates 140 MB against 1.3 GB. Twenty outcomes on 200,000 rows take 0.52 s one by one and 0.10 s together on four threads. rdplot takes 0.08 to 0.10 s and 105 MB against 0.27 to 0.38 s and 1.1 GB, and with a covariate 0.09 s against 2.2 s. After precompiling, `using Discontinuity` takes 0.4 to 0.5 s and a first rdrobust, rdplot or rddensity 0.02 s; a first binscatter command takes 0.01 to 0.10 s, binsreg with a band 0.04 s (3 December 2026). With nearest-neighbour residuals on a million rows and 50 mass points, rdrobust takes 0.13 s.

## rddensity, rdbwdensity, rdplotdensity, lpdensity, lpbwdensity

Ported line by line and then redesigned on 30 November 2026 (`src/rddensity/`); the port is frozen in `test/reference/rddensity/` (module `DensityReference`), which the tests also run in 256-bit arithmetic. One line of it has changed since: `mata_rangen` (`test/reference/rddensity/mata.jl`) now ends exactly at b, as Mata's `rangen` does (accepted by the user on 3 December 2026). 159 Stata specifications (11 of them error cases); 14,778 numbers within 5.6e-10 (Stata's own rounding), and 2,009 numbers on random designs within 1e-8 of the port. Not covered: Stata's graph styling (Plots attributes do it), `genvars` (a table replaces it), lpdensity's `rgrid`, `rindex`, `separator` and `precision`, and if/in. Binomial tests, which Stata prints but does not store, are an `RDDensityBinomial` in the result. Uniform bands draw from Julia's RNG; their critical values are compared to 3%.

The redesign:

- `sample.jl`: `DensitySample` holds the running variable sorted and centred, so the rows within (hl, hr) are one range of positions (`window`, by bisection); runs of equal values are found by comparing neighbours. `lpdensity.jl` has the same for lpdensity, `LPSample` (sorted, with Fn, the scaled weights and running sums of wn^2).
- `basis.jl`, `fit.jl`: a fit sums the Gram matrix over the window's runs in Jacobi polynomials (orthogonal under the kernel's weight on one side, or on both), not in powers of x: at order 9 (rdbwdensity's bias fit at p = 7) the Gram matrix of powers has a condition number of 1e13, the Jacobi one under 100, and plain sums give every coefficient within 1e-11 of 256-bit arithmetic (scaled powers lose four digits). Monomial coefficients come from the exact expansion of each polynomial (rational arithmetic, at load). The restricted model is one polynomial plus |r|. A design that does not determine the coefficients falls back to Stata's columns and `invsym` (no fixture reaches it). Fits go up to order 19 (`MAXTERMS`); above that, an error rather than Stata's meaningless numbers.
- The jackknife is one backward pass with running sums of the scores (a run of equal values in closed form). lpdensity's influence functions are constant below and above each window, so standard errors and the covariances of a uniform band come from the windows and the running sums of wn^2, with no n-by-grid matrix.

Speed (one thread, a million rows): rddensity 0.03 s and 35 MB against 0.40 s and 950 MB for the port; restricted p = 3, 0.07 s against 0.49 s; lpdensity at 19 points 0.15 s and 160 MB against 1.5 s and 13 GB; rdplotdensity 0.11 s against 1.3 s.

Where Stata is evidently wrong (computed correctly here, both numbers tested):

1. rddensity_fv inverts X'WX of raw powers with `invsym()`, and its jackknife runs one running sum through all columns. Stata is off by up to 8e-7 at p(4) q(6) and at rdbwdensity p(5), by 2e-9 at h(0.03), and wrong in the first digit at p(7) (h_l 0.809 against an exact 0.587). The redesign (Jacobi basis, a sum per score) matches 256-bit arithmetic to 1.6e-10 (the port, by QR, to 2.3e-10) and Stata wherever Stata is accurate (every spec with p <= 3). 168 numbers are tested against 256-bit arithmetic instead of Stata.
2. Restricted model with p(1): the bias of the sum of the densities is zero in exact arithmetic. With the Epanechnikov kernel Mata gets exactly 0, divides by it to a missing value, and regularisation then picks h = 0.041; with the other kernels the rounding residue gives the range. R and the port give the range in every case.
3. lpbwdensity with `nostdvar`: lpdensity_bwIROT() standardises its arguments in place (Mata passes by reference), so bwMSE and bwIMSE run on standardised data and return bandwidths in mixed units (2.60 against 0.75). The port's choice does not depend on the scale.
4. Stata's optimize() stops on an absolute bound, g H⁻¹ g' < 1e-5, while the criteria are of order 1e-4 (1e-7 for v = 0), so Stata's bandwidths miss the minimum by up to 1.5e-4, or 3.3% for distribution functions. The port finds the minimum; tests check its criterion is lower and compare everything else at Stata's bandwidths.

Ported as Stata has them: `a+b+c-min()-max()` parsed as (a+b)+((c-min)-max), local macros' 16 digits, rdbwdensity's hard-coded nlocalmin and nuniquemin for preliminary bandwidths, se_q = 0 when q == p, and the plot's cap of q at 7.

## binsreg, binsregselect, binstest, binspwc

Ported line by line by an agent and then redesigned on 30 November 2026 (`src/binsreg/`); the port is frozen in `test/reference/binsreg/` (module `BinsregReference`). 182 Stata specifications; 24,632 deterministic numbers within 1e-9 (the largest gap, 9.1e-10, is Stata's error against 256-bit arithmetic); bin ids, counts and knot flags exact. Critical values agree within 2% and p-values within 0.02 with 20,000 draws a side. 174 random specifications agree with the port within 1e-8 (439 checks; simulated p-values within one draw).

The redesign keeps the port's option logic, which follows the ado-files, and replaces its arithmetic. A row of a B-spline basis has p + 1 values that are not zero, in adjacent columns that depend on the row's bin (`spline!` in `splines.jl`, the arithmetic of binsreg_spdes step by step). `LocalDesign` (`design.jl`) holds those values and the dense columns (controls, powers, a constant) row by row, and `regress` reproduces Stata's `regress` (weights, OLS, HC1 to HC3, clusters, invsym's omitted columns) from sums of (p + 1 + controls)^2 a row, never the n-by-k basis. Clusters whose rows are adjacent (the DPI selector's clusters of equal x) are summed in place. Bins are ranges of the sorted rows. At 200,000 rows a fit with a band takes 0.04 s and 73 MB against 0.25 s and 1.2 GB; 60 bins with HC3, 0.03 s against 0.13 s and 1.1 GB.

Interface choices (open): `weights = :w` with `weighttype = :aweight` (default), `:fweight` or `:pweight`; `vce = :cluster` with `cluster = :cl`; `dots`, `line`, `ci`, `cb` take `(p, s)`, true or false; `dotsgrid` and `cigrid` take `:mean`, n or `(:mean, n)`; `at = :mean`, `:median`, 0, a vector or a NamedTuple; `simsseed` or `rng`. A cluster column asks for cluster-robust inference, as in rdrobust. `at` given as a number sets every control. With vectors, `w` is a vector, a matrix or a vector of vectors. NaN and ±Inf are missing values.

Where Stata is evidently wrong (both numbers tested):

1. binsregselect `binspos(es)`: e(knot) steps by 1/J from xmin, so the knots end at xmin + 1 rather than xmax.
2. binsreg and binspwc with `by()` and `pselect()` but no `samebinsby` choose each group's degree on the whole sample; R uses the group, and so does the port.
3. binspwc's two-sided `lp()` statistic drops abs(); with lp(3) one pair's statistic is missing and its p-value 0. The port uses |t| and exposes the t-statistics.
4. With `binsmethod(rot)` and `pselect()`, no pair has a DPI number of bins, so Mata's random tie-break picks the pair whose DPI terms Stata reports; the port takes the first.
5. binsregselect's fast ROT path ignores `norotnorm`; the port honours it.
6. With absorb() and deriv > 0, binsreg's band critical value and binsregselect's DPI variance include reghdfe's constant in the standard error of a derivative, which does not involve it (binsreg's own CI and plotmat, binstest and binspwc leave it out). The port leaves it out; `Discontinuity.STATA_HDFE_CONSTANT[] = true` reproduces Stata, and test/absorb.jl tests both.
7. binstest (and the other ado-files) answer several invalid option combinations with `di as error` and a bare `exit`, which returns code 0: a do-file sees success and e() still holds the previous command's results. The port raises an error.
8. binsreg never resets its few-observation flags between by-groups (no spec triggers it; untested). In the few-observations mode Stata leaves CI_x empty; the port uses the dot positions. Mata's sort() breaks ties at random. With `randcut` and weights Stata misaligns the weights. Stata crashes ("expression too long") when dfcheck forces about 1,500 mass-point bins.
9. A binstest or binspwc test with no point of sampling error (a NaN statistic or an empty grid) has a NaN p-value; Mata compares with its missing value and reports 0 or 1.

absorb() (1 December 2026, `src/binsreg/hdfe.jl`): binsreg runs reghdfe 6.13.1 in place of regress, and `hdfe_regress` follows reghdfe's rules, read from its Mata: observations alone in a level of any absorbed variable are dropped, repeatedly (with frequency weights, a level whose weights sum to one); the variables are partialled out with the normalised regression weights (exactly for one absorbed variable, by conjugate gradients for several, as below, where reghdfe's alternating projections stop at 1e-8); a regressor whose partialled-out sum of squares is at most 1e-9 of its raw one is dropped as collinear with the effects; `_cons` is added back by the regression-through-means formula with the extended inverse; the meat adds the means back to the regressors; and the absorbed degrees of freedom are the levels less those nested in the cluster variable (all), one for every variable after the first (the first too when one is nested) and the mobility groups of each pair. Several absorbed variables are partialled out by conjugate gradients (two: on the Laplacian of the smaller variable's levels, preconditioned; more: on reghdfe's symmetric sweep) to 1e-14 of each column's norm. The spline basis sums to one, so reghdfe drops one of its columns; predictions do not depend on which. The partialled-out regressors are a dense matrix (the one remaining n-by-k matrix in binsreg); at 200,000 rows and 60 columns a fit with a confidence interval takes 0.12 s and 200 MB, against 0.03 s and 23 MB without absorb(). 32 Stata specifications (test/stata/binsreg_absorb.do), 1,334 checks within 1e-9 (two absorbed variables within 1e-6, reghdfe's tolerance). Absorbed variables do not mark the sample out (binsreg.ado leaves them to reghdfe). vce hc2 and hc3 fail, as in reghdfe; pweights with vce ols become robust. Two absorbed variables (worker and firm, 100,000 rows, 20 bins, dots and a CI) take 0.17 s.

Ported as Stata has them: numbers passed through macros keep 16 digits (12 below 1e-5), and binspwc rounds the support ends to 7 digits with strofreal. Stata's macro text is the value rounded to 19 significant digits and then half up to 16 (0 of 30,000 differ). binsreg_irecode compares the single inner knot of two bins, and the knot starting each run of 248, at full precision.

A grid point whose standard error is zero (or not finite) is left out of every simulation and statistic: a band's critical value, and binstest's and binspwc's statistics and p-values. Mata's t there is x/0, a missing value, and colmax, colmin, max, min and mean() pass over it (mean() drops the row), as checked in Stata 19 on 3 December 2026. binstest and binspwc on a bin of zeros match Stata's statistics to 1e-14; on the g1 sample the band's critical values agree within 0.5% at 50,000 draws. `simulate` (`splines.jl`) takes the draws even when no point remains, with chunks set by the whole grid's rows, as Mata does, so later groups draw what they would have. This holds for binsreg, binsqreg and binsglm, which share `critical_value`.

## binsqreg

Added on 1 December 2026 (`src/binsreg/qreg.jl`, `src/binsreg/binsqreg.jl`; tests in `test/binsqreg.jl`, fixtures from `test/stata/binsqreg.do`). binsqreg.ado is binsreg.ado with quantile regressions in place of `regress`: the same option logic, bins and bin selection (binsregselect, least squares), and fits by `qreg` (or `bsqreg` for vce(boot)) with a constant. The spline basis sums to one, so qreg drops its last column and the fit ends with `_cons`; binsqreg_plotmat adds the constant to the level. `binsqreg_data` copies binsreg_data's option logic and has its own fits: `qspline_fit` (bin quantiles of y for dots or a line of degree 0 without controls, else qreg), `qplotmat` (binsqreg_plotmat), `qpolyfit`, the few-observations dummies, and the band's critical value with the constant column.

The solver (`qreg.jl`) never builds the n-by-k basis. An interior point method (Mehrotra's predictor-corrector on the dual of the linear programme, Portnoy and Koenker's Frisch-Newton) needs only X'ΘX, summed row by row over the `LocalDesign`; from its end point the k rows with the smallest residuals (independent rows picked by Gram-Schmidt) give a vertex, and simplex steps (a line search over the residuals' zeros) reach an optimal vertex, whose coefficients solve X_B b = y_B, the number Stata's simplex reports when the solution is unique. The search runs on the least-squares residuals. Its tolerances are in units of their mean absolute value, so the fit does not depend on the scale or level of y. Ties are broken as an infinitesimal perturbation (lexicographic, cannot cycle). Outcomes beyond fences 1e4 IQR out are held at the fences for the start. A reduced problem without an optimal vertex is solved again on all rows; a whole problem without one is an error. Columns are kept as `_rmcoll` keeps them, the constant first, with a pivot tolerance of 1e-9: rounding leaves the redundant spline column up to 3e-13 of its sum of squares with sampling weights, above invsym's 1e-13. `qreg_fit` returns e(b), e(V), e(sum_adev), e(N), the sparsity and both bandwidths, and whether the solution is unique.

The variance follows qreg.ado's GetVCE exactly: `vce = :iid` or `:robust`; the density from fitted values at tau -/+ h (two more fits), from residuals (iid only; percentiles of the residuals without the basis rows, a frequency weight there less one) or from a kernel (eight kernels, bandwidth min(sd, IQR / 1.34) (Phi^-1(tau + h) - Phi^-1(tau - h))); h by Hall and Sheather, Bofinger or Chamberlain at level 95 with n the rows or the sum of frequency weights; sampling weights enter as importance weights, with w^2 in X'X; quantiles and alpha pass through macros. `vce = :bootstrap` is bsqreg: `reps` samples of rows with replacement (frequency weights in the same solver), redrawn when a column drops out, divisor reps - 1.

Interface (open): binsreg's keywords plus `quantile` (default 0.5), `vce` (`:robust` the default, `:iid`, `:bootstrap` with `reps = 20`, or `:cluster`, which binsqreg replaces by robust with a warning while its clusters still count towards the effective sample size), `denmethod` (`:fitted`, `:residual`, `:kernel`), `kernel`, `bwidth`. Weights are `:pweight` (the default `weighttype`) or `:fweight`; analytic weights fail, as in Stata. The result is a `Binsqreg` (Binsreg's fields with `quantile` and `vce`, groups as `BinsregGroup`s), with a show method and a plot recipe like binsreg's. binsqreg has no absorb(): binsqreg.ado does not parse it (the absorb() macros in its selection calls are dead code copied from binsreg.ado), so the keyword is rejected. Not ported: `qregopt()` (wlsiter and iterate change only Stata's path to the vertex), `precision()`, `usegtools()`, plot styling.

Tests: 70 Stata specifications, 25 of qreg and bsqreg (every variance, bandwidth and kernel, both weights, mass points, dummies, a binary outcome) and 45 of binsqreg; 2,118 tests and 13,621 numbers within 1e-9, the largest gap 3.7e-12 (the solver's coefficients and variances within 8.4e-13). The bootstraps (1,000 samples a side) agree within 15% on standard errors, the critical values within 2%. Where the solution is not unique (a bin of dummies whose size times the quantile is a whole number, with or without controls; a discrete outcome), Stata's `_qreg` reports a vertex that depends on the order of the rows and on its weighted least-squares start, and the port may report another: the tests check that Stata's levels attain the port's minimum and, for bins of dummies, where the fits at tau -/+ h are unique, that the variances agree. The fits at tau ± h need not be unique for a discrete outcome either, so the qreg spec on a binary outcome (qr_binary) compares the minimum only. qreg's e(q_v) and e(sum_rdev) are not computed (Stata's q_v is the floor(tau (n + 1))-th value without weights, not a quantile regression; binsqreg does not use them). At 200,000 rows a fit with 20 bins and a CI (three linear programmes) takes 0.07 s on one thread, and on a 0-to-6 outcome at 100,000 rows 0.18 s (3 December 2026). A closure that captured a reassigned variable (`level` in `qr_coef`) boxed it and made this 0.11 s; test/binsqreg.jl checks the solver for boxes.

Where Stata is evidently wrong (both numbers tested):

1. binsqreg.ado computes vce(ols) for bin selection when vce(iid) is given, but passes vce(iid) on to binsregselect, whose `regress` rejects it (r(198)) whenever the DPI selector does not cluster on mass points (masspoints(off) or noadjust). The port selects with vce(ols), and with vce(robust) for vce(robust, ...) suboptions and vce(boot) (where Stata's regress would run its own bootstrap). Tested against binsregselect with vce(ols) and binsqreg at its number of bins.
2. With weights, or on data it did not sort (masspoints(off) without binspos(qs)), binsqreg_fit takes the bin quantiles of y from `collapse (p#)` with # = round(100 quantile): quantile(0.333) gives the 33rd percentile. The port uses the quantile itself.
3. The band's critical value of a derivative keeps qreg's constant in the standard error, which a derivative does not involve (as binsreg with absorb(), item 6 above). The port leaves it out; `STATA_HDFE_CONSTANT[] = true` reproduces Stata (0.6% on the critical value in the test).
4. As in binsreg (items 2, 7 and 8 above): with by() and pselect() each group's degree comes from the whole sample (the port uses the group), several errors (weights with vce(boot)) end in a bare `exit` with code 0, and the few-observation flags are never reset between groups.

## binsglm, binslogit, binsprobit

Added on 1 December 2026 (`src/binsreg/glm.jl`; tests in `test/binsglm.jl`, fixtures from `test/stata/binsglm.do` on `test/fixtures/binsglm_sample.csv`, which `test/stata/make_binsglm_sample.jl` writes: 1,500 rows with a binary outcome `yb` (and `ybd` on the mass points `xd`), counts `yc`, a gamma outcome `yg` and a normal one `yn`, controls, clusters, both kinds of weights, groups and missing values). The three ado-files are binsreg.ado with `glm`, `logit` or `probit` (all `nocon`) in place of `regress`; bins are still selected by binsregselect's least squares. They run through binsreg_data itself: `binsreg_data(d, model)` takes a `BinsModel`, `LeastSquares()` for binsreg or a `GLMModel` (family, link, and whether to apply the inverse link), and dispatches on it the fits (`spline_fit`, `fewobs_fit`, `polyfit`), the plotted values (`plotmat`) and the variance estimators (`model_vce`, `select_vce`, `absorbs`). With `nolink` the plotted values are binsreg's plotmat.

- The fit (`glmfit`) is maximum likelihood by Newton's method with the observed information (as glm's Newton-Raphson), the expected one where the observed is not positive definite, halving steps that raise the deviance, from glm's start (one IRLS step from (y + mean)/2), until two steps in a row move no coefficient by more than 1e-10 of its size. Each step is a pass over the `LocalDesign`, the score and information summed row by row; the n-by-k basis is never built. At 200,000 rows binslogit with bin selection, a CI and a band takes 0.24 s and 130 MB; 60 bins of degree 2 with clusters 0.30 s; a Poisson fit with a line, CI and polynomial 0.23 s.
- Variances as Stata computes them: OIM (times the Pearson dispersion for the gaussian, gamma and inverse Gaussian families), robust with N/(N - 1), cluster with G/(G - 1), OPG (glm's times (N - 1)/N, because its _robust2 multiplies the outer product by N/(N - 1); logit's and probit's ml does not). Frequency weights count as rows; rows with a missing cluster are left out of the fit, as the estimators mark them out; columns collinear with earlier ones are omitted as `_rmcoll` omits them.
- Families gaussian, binomial (denominator one), poisson, gamma, igaussian and nbinomial with a given alpha; links identity, log, logit, probit, cloglog, loglog, logc, reciprocal, power a and opower a, mapped as glm maps them (power 0 is log, power -1 reciprocal, opower 0 logit), with glm's canonical defaults; nbinomial without a link fails, as in binsglm.ado. logit and probit read any nonzero outcome as one.
- The plotted values follow binsglm_plotmat: the inverse link of the index with the controls at their `at` values, for `deriv = 1` its derivative times the slope (`deriv > 1` only with `nolink`), and delta-method standard errors from binsreg_linkinv1 and binsreg_linkinv2. The band's critical value is binsreg's, simulated on the index.

Interface (open): `binsglm(table, y, x; family = :gaussian, link = nothing, nolink = false, kw...)` with `family = (:nbinomial, k)` and `link = (:power, a)` or `(:opower, a)`; `binslogit` and `binsprobit` take the same without `family` and `link`; each also takes vectors. Otherwise binsreg's keywords, with `weighttype` `:pweight` (the default) or `:fweight` (analytic weights fail, as the ado-files' syntax rejects them) and `vce` `:robust` (the default), `:cluster`, `:oim` or `:opg` (the last two not with sampling weights). The result is a `Binsglm`: Binsreg's fields plus `cmd`, `family`, `link`, `power`, `alpha`, glm's titles `familyt` and `linkt`, and `nolink`. Its show prints Stata's title ("Binscatter plot, logit model", or glm's family and link) above binsreg's table; show.jl's table and plot recipe take any `Binscatter` (Binsreg or Binsglm). These commands have no absorb(): their ado-files do not parse it (the absorb() macros in their binsregselect calls are dead code copied from binsreg.ado), so the keyword is rejected. Not ported: `logitopt()`, `probitopt()` and `glmopt()` (ml's tolerances; the port converges fully), glm's other variance estimators (eim, hac, jackknife, bootstrap, unbiased), `nbinomial ml`, offsets and exposure (binsglm.ado rejects them), `precision()`, `usegtools()`, plot styling.

Tests: 199 Stata specifications: 57 of logit, probit and glm on their own on a cubic design (e(b) and e(V); each glm twice, by ml as binsglm runs it and by IRLS to convergence), 74 binscatter specs as Stata runs them (37 binslogit, 10 binsprobit, 27 binsglm), 63 of these again converged (logit and probit with tolerances of 1e-14, glm by IRLS; for glm only with canonical links, since IRLS reports the expected information) and 5 error cases. 6,258 tests. Converged, Stata agrees within 1e-9 (24,134 numbers, the largest gap 3.9e-10; one probit spec, pr_by_t, within 4e-9 because Stata's probit stops short of a bin's exact share even at 1e-14, tested at 1e-8 and against the share). As Stata runs them it does not: ml's default tolerances leave logit and probit fitted probabilities up to 2e-5 from the optimum, and glm's ml gradient stalls near 1e-7 whatever the tolerances (4e-7 after the last iteration in eng_pois_robust), leaving coefficients up to 2e-6 off. Those numbers (7,812) are compared at 1e-4 of the larger of the value and one (largest gap 1.6e-5), each fit's score is checked to be zero to 1e-10 of its scale, and degrees, bins, counts and IMSE terms (from binsregselect) to 1e-9. Simulated critical values within 2%.

Where Stata is evidently wrong (both numbers tested):

1. With vce(oim) or vce(opg) the ado-files compute vce(ols) for bin selection (local `vce_select`) but pass vce(oim) on to binsregselect, whose `regress` rejects it (r(198)) whenever the DPI selector does not cluster on mass points (masspoints(off) or noadjust). The port selects with vce(ols); tested against binsregselect with vce(ols) and Stata's fits at that number of bins (lg_oim_massoff, gl_gauss_massoff), as binsqreg's item 1.
2. glm's ml with an estimated dispersion (gaussian with a non-identity link, gamma, inverse Gaussian) and vce(oim) scales the variance by the Pearson dispersion of the previous iterate (glim_lf reads `$SGLM_ph` before updating it), so e(V) depends on the optimiser's path and is up to 1.4e-4 from the variance at the estimates, which glm's IRLS, e(phi) and the port use.
3. glm with the odds-power link does not reach the optimum: at its ml estimates its own e(gradient) is 0.01, and its ml and IRLS fits both have a larger deviance than the port's, whose score is zero (coefficients 4e-4 apart; fitted probabilities in gl_bin_opower within 1e-3).
4. As in binsreg (items 4, 7 and 8): Mata's sort() breaks ties at random when the degree is selected (lg_pselect: p = 0 and p = 1 tie for nbins(10); Stata took p = 1, the port the first; Stata's numbers follow with that pair forced), and `deriv(2)` without `nolink` ends in a bare `exit` with code 0 and no results (the port raises an error).
5. A spline column whose outcomes are all 0 (or all 1 for a binary outcome) has no finite estimate. Stata drops it and plots the inverse link of 0 (0.5 for logit) with interval [0.5, 0.5]; a Poisson bin of zeros gives 3e-8. The port reports the limit (0 or 1; ∓Inf with nolink) with a NaN interval and band, fits the other columns on the remaining rows, and warns. Tested in "binsglm limits and starts" (no fixture). A GLM fit that stops short of an optimum is an error.

## Commands

```sh
julia --project=. -e 'import Pkg; Pkg.instantiate()'                                  # install dependencies
julia -t 4 --project=. -e 'import Pkg; Pkg.test(julia_args = `-t 4`)'                # whole suite, about 4 minutes (3 December 2026; 2 on 1.10)
julia --project=. -e 'import Pkg; Pkg.test(test_args = ["rdrobust", "reference"])'    # testsets by their selection word
julia +1.10 --project=. -e 'import Pkg; Pkg.test()'                                   # the oldest supported Julia
julia --project=. test/stata/make_sample.jl                                           # rewrite the shared sample
cd test/stata && stata-mp -b do rdrobust.do && rm rdrobust.log                        # rdrobust's fixtures (6 s)
cd test/stata && stata-mp -b do rddensity.do && rm rddensity.log                      # rddensity's (25 s)
cd test/stata && stata-mp -b do binsreg.do && rm binsreg.log                          # binsreg's
cd test/stata && stata-mp -b do binsqreg.do && rm binsqreg.log                        # binsqreg's and qreg's (50 s)
julia --project=. test/stata/make_binsglm_sample.jl                                   # rewrite binsglm's sample
cd test/stata && stata-mp -b do binsglm.do && rm binsglm.log                          # binsglm's, logit's and glm's (55 s)
julia --project=test/neighbours -e 'import Pkg; Pkg.instantiate()'                    # once: Wrangle and Charts from ../Data and ../Charts
julia --project=test/neighbours test/neighbours/runtests.jl                           # with Wrangle pipelines and Charts
cd benchmark && julia --project=.. make_data.jl 100000                                # a made-up sample for the benchmark
cd benchmark && stata-mp -b do stata_bench.do 100000 && rm stata_bench.log            # Stata's times and estimates on it
cd benchmark && julia --project=.. bench.jl 100000                                    # Julia's, checked against Stata's
```

## Environment

- Julia 1.12.5 (the default) and 1.10.12 through juliaup. Stata 19 MP as `stata-mp`, R 4.5 as `Rscript`.
- Installed into Stata on 30 November 2026 from the authors' GitHub repositories (`net install ..., from(https://raw.githubusercontent.com/<org>/<pkg>/master/stata) replace`): rdrobust 11.1.1, rddensity 3.0, lpdensity 3.0.1, binsreg 2.2, in `~/Library/Application Support/Stata/ado/plus`. Mata's functions ship compiled (`.mlib`); their sources are the `*_functions.do` / `*_fun.do` files in `upstream/<pkg>/stata/`.
- `upstream/` holds copies of the repositories as cloned on 30 November 2026: rdpackages/rdrobust at ddf48c4, rdpackages/rddensity at 7148853, nppackages/lpdensity at c02aba7, nppackages/binsreg at 44fb044.
- The `code-review-graph` MCP server is disabled for this project (in `.claude/settings.local.json`). Ignore `~/CLAUDE.md`'s instruction to use it.

## Neighbouring packages

The user's other Julia packages live beside this folder, in `../` (`~/Documents/Julia/`): BJS.jl (`../BJS.jl`, the Borusyak, Jaravel and Spiess imputation estimator checked against Stata) is the model for layout, fixtures and the result type; Omnibus.jl (`../Survey`) and Wrangle.jl (`../Data`) have CLAUDE.md files that record the user's conventions and what cost factors of ten in speed. Charts.jl (`../Charts`) is a weak dependency, as in BJS.jl.
