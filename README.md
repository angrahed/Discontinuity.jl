<p align="center">
  <img src="docs/src/assets/logo.svg" width="160" alt="Discontinuity.jl logo: binned means on either side of a cutoff, a curve fitted on each side, and the jump between them at the cutoff">
</p>

# Discontinuity.jl

Regression-discontinuity estimation, manipulation tests and binned scatter regressions in
Julia: the Stata packages rdrobust, rddensity and binsreg of Cattaneo and co-authors, rewritten
for Julia. Every command returns Stata's numbers. The test suite checks more than 40,000 of them
against Stata's own output, to a relative 1e-8 or better. On 100,000 observations the commands run
between 3 and 86 times faster than Stata, except binsqreg, which is about as fast as Stata.

| Stata package | Commands |
| --- | --- |
| rdrobust 11.1.1 | `rdrobust`, `rdbwselect`, `rdplot` |
| rddensity 3.0, lpdensity 3.0.1 | `rddensity`, `rdbwdensity`, `rdplotdensity`, `lpdensity`, `lpbwdensity` |
| binsreg 2.2 | `binsreg`, `binsregselect`, `binstest`, `binspwc`, with `absorb()` as reghdfe 6.13.1 estimates it; `binsqreg` (quantile regression, with qreg's and bsqreg's variances); `binsglm`, `binslogit`, `binsprobit` |

Each function has the name of its Stata command, and each keyword the name of the Stata option.
Results are structs whose fields carry what Stata leaves in `e()`, under the same names.

## Installation

The package is not registered. With a clone of the repository:

```julia
pkg> dev path/to/Discontinuity.jl
```

It needs Julia 1.10 or later; the tests pass on 1.10 and 1.12.

## Quick start

Every command takes a Tables.jl table (a `DataFrame`, or a `NamedTuple` of vectors) and column
names, or plain vectors. Rows with a missing value are dropped, as Stata drops them.

```julia
using Discontinuity, Random

rng = Xoshiro(1)
n = 2_000
score = 2 .* rand(rng, n) .- 1                  # running variable, cutoff at 0
age = 30 .+ 10 .* randn(rng, n)
votes = 0.4 .+ 0.3 .* score .+ 0.08 .* (score .>= 0) .+ 0.002 .* age .+ 0.1 .* randn(rng, n)
region = rand(rng, 1:12, n)
won = Float64.(votes .> 0.5)
data = (; votes, score, age, region, won)

rdrobust(data, :votes, :score)
```

```
Sharp RD estimates using local polynomial regression.

      Cutoff c = 0 │ Left of c   Right of c           Number of obs =       2000
───────────────────┼──────────────────────            BW type       =      mserd
     Number of obs │       987        1013            Kernel        = Triangular
Eff. Number of obs │       305         314            VCE method    =         NN
    Order est. (p) │         1           1
    Order bias (q) │         2           2
       BW est. (h) │     0.316       0.316
       BW bias (b) │     0.469       0.469
         rho (h/b) │     0.673       0.673

Outcome: votes. Running variable: score.
───────────────────┬────────────────────────────────────────────────────────────
                   │ Point      │ Robust Inference
                   │ Estimate   │   z-stat    P>|z|    [95% Conf. Interval]
───────────────────┼────────────────────────────────────────────────────────────
         RD Effect │ 0.07629771 │   3.2980    0.001  0.03127377 0.12289692
───────────────────┴────────────────────────────────────────────────────────────
```

Options follow Stata's: `rdrobust(data, :votes, :score; covs = :age, vce = :hc1, bwselect =
:msetwo)`, or `fuzzy = :treated`, `cluster = :region` with `vce = :cr1`, `kernel = :uniform`, a
bandwidth `h = 0.2` or `h = (0.2, 0.3)`. `coef`, `stderror` and `confint` give the
conventional, bias-corrected and robust estimates. `rdrobust(data, [:y1, :y2, :y3], :score)`
fits several outcomes on one layout of the data, in parallel when Julia has threads.

The plot, the manipulation test and the binscatter:

```julia
pl = rdplot(data, :votes, :score)       # pl.bins and pl.curve hold the plot's data
d = rddensity(data, :score)             # with binomial tests in d.binomial
b = binsreg(data, :votes, :score; w = :age, absorb = :region, line = (3, 3), ci = (3, 3), cb = (3, 3))
q = binsqreg(data, :votes, :score; quantile = 0.9, ci = true)
l = binslogit(data, :won, :score; ci = true)            # won: a 0/1 outcome
```

`b.dots`, `b.line`, `b.ci` and `b.cb` are tables (named tuples of vectors) with the data Stata's
`savedata()` writes. With Plots.jl loaded, `plot(pl)`, `plot(d)` and `plot(b)` draw Stata's
figures; with Charts.jl, `Charts.chart(pl)` does.

## How it is checked

The reference numbers are Stata's own. Each component has a do-file in `test/stata/` that runs
the Stata commands over 30 to 180 specifications and writes every stored result to 17
significant digits; the Julia tests compare them with what the package computes. Deterministic
results agree to a relative 1e-8 at worst and mostly to 1e-9. Uniform bands and simulated
p-values draw from Julia's random numbers, so they are compared within simulation error.

Each component was first ported line by line from Stata's code, then rewritten for Julia: the
data are sorted once, each fit is one pass over the rows within its bandwidth or bin, and no
command builds the observation-by-coefficient matrices the Stata code builds. The line-by-line
ports are kept in `test/reference/`, and the tests compare the rewritten code with them on random
data the Stata fixtures do not cover.

Where Stata's number is wrong, the package computes the right one and the tests check both; the
cases are listed in `CLAUDE.md`. The main ones:

- rddensity inverts the moment matrix of raw powers of x. At high orders this loses digits: at
  `p = 7` Stata's bandwidth is 0.809 where the exact one is 0.587. The package works in
  orthogonal polynomials and matches 256-bit arithmetic to 2e-10.
- lpbwdensity with `stdvar = false` returns bandwidths in mixed units, because a Mata function
  standardises its caller's data in place.
- With `absorb()` and a derivative, binsreg's band and binsregselect's variance include the
  constant reghdfe adds, which a derivative does not involve.
- In several invalid option combinations binsreg's commands print an error and return success;
  the package raises an error.

## Speed

Times on 100,000 observations, Julia's the median of 15 runs and Stata's (19 MP) the fastest of
three, on a laptop (Apple silicon) running other jobs. `benchmark/` has the scripts.

| Command | Stata | Julia | Ratio |
| --- | ---: | ---: | ---: |
| `rdrobust` | 0.61 s | 0.009 s | 68 |
| `rdrobust`, covariates | 0.80 s | 0.010 s | 80 |
| `rdbwselect`, all selectors | 1.16 s | 0.014 s | 86 |
| `rdplot` | 0.18 s | 0.007 s | 27 |
| `rddensity` | 0.16 s | 0.004 s | 47 |
| `binsregselect`, full sample | 0.44 s | 0.053 s | 8 |
| `binsreg`, line and CI, full sample | 0.51 s | 0.072 s | 7 |
| `binslogit`, CI, full sample | 0.43 s | 0.17 s | 3 |
| `binsqreg`, CI, full sample | 0.50 s | 0.41 s | 1.2 |

binsqreg spends its time in the three quantile regressions of each robust variance (at the
quantile and either side of it), each an interior-point solve over all observations.
On a million observations `rdrobust` takes about 0.15 s and `rddensity` 0.03 s.

## Licence and citation

GPL-3, as the packages it is derived from. If you use it, cite the papers
behind the methods:

- Calonico, S., M. D. Cattaneo and R. Titiunik (2014). "Robust Nonparametric Confidence
  Intervals for Regression-Discontinuity Designs." *Econometrica* 82(6): 2295–2326.
- Calonico, S., M. D. Cattaneo and R. Titiunik (2015). "Optimal Data-Driven Regression
  Discontinuity Plots." *Journal of the American Statistical Association* 110(512): 1753–1769.
- Cattaneo, M. D., M. Jansson and X. Ma (2020). "Simple Local Polynomial Density Estimators."
  *Journal of the American Statistical Association* 115(531): 1449–1455.
- Cattaneo, M. D., R. K. Crump, M. H. Farrell and Y. Feng (2024). "On Binscatter." *American
  Economic Review* 114(5): 1488–1514.
