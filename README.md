# fPortfolioOpt

**Financial portfolio optimization in modern Fortran.** A translation of the Python package
[PyPortfolioOpt](https://github.com/PyPortfolio/PyPortfolioOpt) by Robert Andrew Martin, packaged
for the [Fortran Package Manager](https://fpm.fortran-lang.org). It covers:

- expected returns
- risk models
- mean-variance optimization
- semivariance, CVaR and CDaR
- the Critical Line Algorithm
- Hierarchical Risk Parity
- Black-Litterman
- discrete allocation
- plots

It needs no Python and no LAPACK. PyPortfolioOpt hands its problems to cvxpy; here they are
formulated as quadratic and linear programs and solved by:

- [daqp-fortran](https://github.com/jacobwilliams/daqp-fortran) for small dense problems
- an interior-point method of this package for the large sparse ones (CVaR, CDaR, semivariance)

```
fpm build
fpm test
fpm run --example xreadme      # the examples of PyPortfolioOpt's README
fpm run --example xexamples    # a tour: risk parity, Black-Litterman, HRP, CLA, CVaR, plots
```

To use it from another fpm project:

```toml
[dependencies]
fPortfolioOpt = { git = "https://github.com/<owner>/fPortfolioOpt" }   # or a path
```

## Example

```fortran
use portfolioopt
character(len=label_len), allocatable :: dates(:), tickers(:)
real(kind=dp), allocatable :: prices(:, :), mu(:), s(:, :)
real(kind=dp) :: perf(3)
type(efficient_frontier) :: ef
type(discrete_allocation) :: da

call read_csv_table('data/stock_prices.csv', dates, tickers, prices)  ! NaN for missing prices
mu = mean_historical_return(prices)
s = sample_cov(prices)
ef = efficient_frontier(mu, s, tickers)          ! weight bounds (0, 1) by default
call ef%max_sharpe()
call ef%print_weights()                          ! cleaned weights
perf = ef%portfolio_performance(verbose=.true.)  ! return, volatility, Sharpe ratio

da = discrete_allocation(ef%clean_weights(), get_latest_prices(prices), tickers, &
   total_portfolio_value=10000.0_dp)
call da%greedy_portfolio()                       ! da%allocation(:), da%leftover
```

```
Expected annual return: 29.9%
Annual volatility: 21.8%
Sharpe Ratio: 1.38
```

These are the numbers of PyPortfolioOpt's README, and so is the allocation: MA 19, PFE 57, FB 12,
BABA 4, AAPL 4, GOOG 1, SBUX 2, BBY 2, with $17.46 left.

## Correspondence with PyPortfolioOpt

| PyPortfolioOpt | fPortfolioOpt (module) |
|---|---|
| `expected_returns.mean_historical_return`, `ema_historical_return`, `capm_return`, `return_model`, `returns_from_prices`, `prices_from_returns` | same names (`pfo_expected_returns`) |
| `risk_models.sample_cov`, `semicovariance`, `exp_cov`, `min_cov_determinant`, `cov_to_corr`, `corr_to_cov`, `fix_nonpositive_semidefinite`, `risk_matrix` | same names (`pfo_risk_models`) |
| `CovarianceShrinkage(...).shrunk_covariance`, `ledoit_wolf`, `oracle_approximating` | `type(covariance_shrinkage)`, `call cs%init(prices)` |
| `objective_functions.*` | same names, evaluated at numeric weights (`pfo_objective_functions`) |
| `ef.add_objective(objective_functions.L2_reg, gamma=g)` | `call ef%add_l2_reg(g)` |
| `ef.add_objective(transaction_cost, w_prev=w0, k=k)` | `call ef%add_transaction_cost(w0, k)` |
| `ef.add_objective(ex_ante_tracking_error, ...)` | `call ef%add_ex_ante_tracking_error(cov, benchmark_weights)` |
| `ef.add_objective(ex_post_tracking_error, ...)` | `call ef%add_ex_post_tracking_error(returns, benchmark_returns)` |
| any quadratic objective | `call ef%add_quadratic_objective(p, q, c)`: w'Pw + q'w + c |
| `ef.add_constraint(lambda w: ...)` (linear) | `call ef%add_constraint(a, lo=..., hi=...)`: lo <= a'w <= hi |
| `ef.add_sector_constraints(mapper, lower, upper)` | same, with the sector of each asset and arrays of sectors and bounds |
| `weight_bounds=(-1, 1)` or a list of pairs | `lower=-1.0_dp, upper=1.0_dp` or `lower_bounds=[...], upper_bounds=[...]` |
| `EfficientFrontier`: `min_volatility`, `max_sharpe`, `max_quadratic_utility`, `efficient_risk`, `efficient_return`, `_max_return` | `type(efficient_frontier)`: same names, `max_return` |
| `convex_objective(f)`, `nonconvex_objective(f)` | a type extending `custom_objective` with a `value` (and optionally `gradient`) procedure, minimised by SLSQP |
| `EfficientSemivariance`, `EfficientCVaR`, `EfficientCDaR` | `efficient_semivariance`, `efficient_cvar`, `efficient_cdar` (`min_semivariance`, `min_cvar`, `min_cdar`, ...) |
| `CLA` | `type(cla)`: `max_sharpe`, `min_volatility`, `efficient_frontier` |
| `HRPOpt` | `type(hrp_opt)`: `optimize(linkage_method)`; `linkage` reproduces `scipy.cluster.hierarchy.linkage` |
| `BlackLittermanModel`, `market_implied_prior_returns`, `market_implied_risk_aversion` | `black_litterman_model(...)`: `bl_returns`, `bl_cov`, `bl_weights` |
| `DiscreteAllocation`: `greedy_portfolio`, `lp_portfolio`, `get_latest_prices` | `type(discrete_allocation)`, allocations as integer arrays aligned with the tickers |
| `plotting.plot_efficient_frontier`, `plot_covariance`, `plot_weights`, `plot_dendrogram` | same names: gnuplot scripts and data files (`run=.true.` calls gnuplot) |

Some conventions follow from Fortran:

- **Prices and labels.** Prices are arrays `prices(T, n)` with NaN for missing values. Tickers
  are character arrays.
- **Errors.** Where Python raises an exception, the procedures take an optional `stat`
  argument (0 on success, a `pfo_*_error` code otherwise) and `errmsg`. Without `stat`, the
  program stops with the message.
- **Warnings.** Warnings go to stderr; `call set_warnings(.false.)` silences them.
- **Optimizer state.** Optimizers are created by functions named after their types, for
  example `ef = efficient_frontier(mu, s, tickers)`. Each optimization method builds its
  problem from the bounds, constraints and objectives added so far, so an object can be
  optimized several times.
- **NaN handling.** pandas behaviour is reproduced:
  - `DataFrame.cov` and `corr` use pairwise-complete observations.
  - `ewm(span).mean()` follows pandas' recursion for missing values.
  - `pct_change` and `dropna(how="all")` are reproduced.
- **CAPM with a market index.** Market prices must have the same rows as the asset prices.
  `align_to_labels` does the left join on dates.

## Where the results differ from PyPortfolioOpt, and why

The tests (`test/`) compare against `test/reference.txt`, which `tools/make_reference.py`
writes by running PyPortfolioOpt on the files in `data/`. Agreement is as follows:

- **Exact computations** (expected returns, risk models, shrinkage, HRP for all seven linkage
  methods, Black-Litterman, the greedy allocation) agree to about 1e-14.
- **Mean-variance optimizations** agree to between 1e-15 and 1e-6, which is cvxpy's tolerance.

The differences are deliberate:

- **`efficient_risk`** has the quadratic constraint w'Sw <= target², which is not a QP. It is
  solved through its Lagrangian, max mu'w - lambda w'Sw, with lambda found by bisection; the
  results agree with cvxpy to about 1e-6. The semivariance version works the same way.
- **CVaR and CDaR performance.** `portfolio_performance` computes the CVaR (CDaR) of the
  portfolio exactly. PyPortfolioOpt reports the value of the LP's expression, which can be
  larger when the constraint has slack.
- **Semivariance.** cvxpy solves this QP with OSQP to about 1e-4, and the objective is flat
  around the optimum. The weights differ in the third decimal, while the semideviation here
  is lower or equal.
- **`nonconvex_objective`** uses SLSQP with a tight tolerance. For deviation risk parity the
  objective reaches 1e-12, where scipy stops at 1e-6.
- **CLA.** One correction to the original code: when a weight reaches a bound, the next
  turning point is computed with that weight at its bound. The Python code produces a
  turning point whose weights do not sum to one, then purges it. Its frontier on the test data
  therefore repeats one turning point and misses another. The test checks every frontier
  point against `efficient_return`.
- **`lp_portfolio`** is solved exactly by branch and bound, where PyPortfolioOpt uses ECOS_BB.
  The objective here is never higher.
- **`min_cov_determinant`** (deprecated in PyPortfolioOpt) implements FastMCD with Fortran's
  random numbers. Its results differ from scikit-learn's, and only its properties are tested.

## Solvers

`pfo_qp` builds problems `min 0.5 x'Hx + f'x` with bounds and two-sided linear rows. With
`method = "auto"`, problems with fewer than `ipm_threshold` (200) variables go to daqp, and
larger ones to `pfo_ipm`.

**daqp** is an exact dual active-set solver. It handles semidefinite QPs and LPs through a
proximal-point loop.

**`pfo_ipm`** is a Mehrotra predictor-corrector interior-point method:

- Its Newton systems eliminate the many sparse columns first (u, z and the slacks of CVaR and
  CDaR).
- The rows with few sparse entries form a matrix that is reordered by reverse Cuthill-McKee
  and factored by a banded Cholesky: diagonal for CVaR, bandwidth 2 for CDaR.
- The dense columns (the weights), together with the dense rows, form a small system.

Each iteration costs O(T n²). The CDaR problems of the tests (1,800 variables) take 0.4 s,
against about 20 s for daqp's proximal loop.

## Code reused, with thanks

- [daqp-fortran](https://github.com/jacobwilliams/daqp-fortran), MIT license, Copyright (c) 2026
  Jacob Williams; Copyright (c) 2022 Daniel Arnström (DAQP). An fpm dependency.
- [slsqp](https://github.com/jacobwilliams/slsqp), BSD-3-Clause license, Copyright (c) 2016-2025
  Jacob Williams. An fpm dependency, used for `convex_objective` and `nonconvex_objective`.

Both were found through the optimization section of
[Fortran code on GitHub](https://beliavsky.github.io/Fortran-code-on-GitHub/). The other QP codes
listed there are GPL-licensed (Quadprog, quadprog) or unlicensed (osqp-fortran,
fast_critical_line_algorithm), so they were not used.

The data files in `data/` are PyPortfolioOpt's test resources.

## License

MIT, as PyPortfolioOpt. See LICENSE.
