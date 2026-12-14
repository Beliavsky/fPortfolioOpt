"""Generate test/reference.txt: values computed by PyPortfolioOpt on the files in data/.

Usage:  python tools/make_reference.py PATH_TO_PyPortfolioOpt [output]

Each output line is "name n v1 ... vn" (matrices are written row by row).
The Fortran tests in test/ compare against these values.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

src = sys.argv[1] if len(sys.argv) > 1 else "../PyPortfolioOpt"
sys.path.insert(0, os.path.abspath(src))
warnings.filterwarnings("ignore")

import scipy.cluster.hierarchy as sch  # noqa: E402

if not hasattr(sch, "_LINKAGE_METHODS"):  # removed in recent scipy, still used by pypfopt
    sch._LINKAGE_METHODS = {m: i for i, m in enumerate(
        ["single", "complete", "average", "centroid", "median", "ward", "weighted"])}

from pypfopt import (  # noqa: E402
    expected_returns, risk_models, objective_functions, EfficientFrontier,
    EfficientSemivariance, EfficientCVaR, EfficientCDaR, CLA, HRPOpt,
    BlackLittermanModel, black_litterman, DiscreteAllocation)
from pypfopt.discrete_allocation import get_latest_prices  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, "..", "data")
out_name = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "..", "test", "reference.txt")
lines = []


def put(name, x):
    a = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
    lines.append(name + " " + str(a.size) + " " + " ".join(repr(float(v)) for v in a))


df = pd.read_csv(os.path.join(data, "stock_prices.csv"), parse_dates=True, index_col="date")
spy = pd.read_csv(os.path.join(data, "spy_prices.csv"), parse_dates=True, index_col="date")
tickers = list(df.columns)
mcaps = {"GOOG": 927e9, "AAPL": 1.19e12, "FB": 574e9, "BABA": 533e9, "AMZN": 867e9,
         "GE": 96e9, "AMD": 43e9, "WMT": 339e9, "BAC": 301e9, "GM": 51e9, "T": 61e9,
         "UAA": 78e9, "SHLD": 0, "XOM": 295e9, "RRC": 1e9, "BBY": 22e9, "MA": 288e9,
         "PFE": 212e9, "JPM": 422e9, "SBUX": 102e9}

# ---------------------------------------------------------------- expected returns
rets = expected_returns.returns_from_prices(df)
put("returns_shape", rets.shape)
put("returns_first_row", rets.iloc[0].values)
put("returns_last_row", rets.iloc[-1].values)
put("mhr", expected_returns.mean_historical_return(df))
put("mhr_arith", expected_returns.mean_historical_return(df, compounding=False))
put("mhr_log", expected_returns.mean_historical_return(df, log_returns=True))
put("mhr_weekly", expected_returns.mean_historical_return(df, frequency=52))
put("ema", expected_returns.ema_historical_return(df))
put("ema_span100_arith", expected_returns.ema_historical_return(df, span=100, compounding=False))
put("capm", expected_returns.capm_return(df))
put("capm_arith", expected_returns.capm_return(df, compounding=False))
put("capm_spy", expected_returns.capm_return(df, market_prices=spy, compounding=True,
                                             risk_free_rate=0.02))
put("capm_spy_arith", expected_returns.capm_return(df, market_prices=spy, compounding=False,
                                                   risk_free_rate=0.02))
p = expected_returns.prices_from_returns(rets.dropna())
put("prices_from_returns_last", p.iloc[-1].values)

# ---------------------------------------------------------------- risk models
S = risk_models.sample_cov(df)
put("sample_cov", S.values)
put("sample_cov_log", risk_models.sample_cov(df, log_returns=True).values)
put("semicov", risk_models.semicovariance(df).values)
put("semicov_b0", risk_models.semicovariance(df, benchmark=0).values)
put("exp_cov", risk_models.exp_cov(df).values)
put("exp_cov_span60", risk_models.exp_cov(df, span=60).values)
cs = risk_models.CovarianceShrinkage(df)
put("shrunk_02", cs.shrunk_covariance(0.2).values)
put("lw_cv", cs.ledoit_wolf().values); put("lw_cv_delta", cs.delta)
put("lw_sf", cs.ledoit_wolf("single_factor").values); put("lw_sf_delta", cs.delta)
put("lw_cc", cs.ledoit_wolf("constant_correlation").values); put("lw_cc_delta", cs.delta)
put("oas", cs.oracle_approximating().values); put("oas_delta", cs.delta)
put("corr", risk_models.cov_to_corr(S).values)
# a non-PSD matrix
bad = np.array([[1.0, 0.9, -0.6], [0.9, 1.0, 0.9], [-0.6, 0.9, 1.0]])
put("bad_matrix", bad)
put("fix_spectral", risk_models.fix_nonpositive_semidefinite(bad, "spectral"))
put("fix_diag", risk_models.fix_nonpositive_semidefinite(bad, "diag"))

# ---------------------------------------------------------------- efficient frontier
mu = expected_returns.mean_historical_return(df)


def ef_(**kw):
    return EfficientFrontier(mu, S, **kw)


def record(name, opt, rf=None):
    put(name + "_w", opt.weights)
    if rf is None:
        put(name + "_perf", opt.portfolio_performance())
    else:
        put(name + "_perf", opt.portfolio_performance(risk_free_rate=rf))


ef = ef_(); ef.min_volatility(); record("ef_minvol", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.min_volatility(); record("ef_minvol_short", ef)
ef = ef_(); ef.add_objective(objective_functions.L2_reg, gamma=1); ef.min_volatility()
record("ef_minvol_l2", ef)
w_prev = np.ones(20) / 20
ef = ef_(); ef.add_objective(objective_functions.transaction_cost, w_prev=w_prev, k=0.01)
ef.min_volatility(); record("ef_minvol_tc", ef)
ef = ef_(); ef.add_objective(objective_functions.transaction_cost, w_prev=w_prev, k=0.001)
ef.add_objective(objective_functions.L2_reg, gamma=0.05); ef.min_volatility()
record("ef_minvol_tc_l2", ef)
sector_mapper = {"GOOG": "tech", "AAPL": "tech", "FB": "tech", "AMZN": "tech", "BABA": "tech",
                 "GE": "utility", "AMD": "tech", "WMT": "retail", "BAC": "fig", "GM": "auto",
                 "T": "auto", "UAA": "airline", "SHLD": "retail", "XOM": "energy", "RRC": "energy",
                 "BBY": "retail", "MA": "fig", "PFE": "pharma", "JPM": "fig", "SBUX": "retail"}
sector_upper = {"tech": 0.2, "utility": 0.1, "retail": 0.2, "fig": 0.4, "airline": 0.05,
                "energy": 0.2}
sector_lower = {"utility": 0.01, "fig": 0.02, "airline": 0.01}
ef = ef_(); ef.add_sector_constraints(sector_mapper, sector_lower, sector_upper)
ef.min_volatility(); record("ef_minvol_sector", ef)
ef = ef_(); ef.add_constraint(lambda w: w[0] >= 0.2); ef.add_constraint(lambda w: w[2] == 0.15)
ef.add_constraint(lambda w: w[3] + w[4] <= 0.10); ef.min_volatility()
record("ef_minvol_custom_cons", ef)
ef = ef_(); ef.max_sharpe(risk_free_rate=0.02); record("ef_maxsharpe", ef, 0.02)
ef = ef_(weight_bounds=(-1, 1)); ef.max_sharpe(risk_free_rate=0.02)
record("ef_maxsharpe_short", ef, 0.02)
ef = ef_(); ef.add_objective(objective_functions.L2_reg, gamma=1); ef.max_sharpe()
record("ef_maxsharpe_l2", ef, 0.0)
ef = ef_(weight_bounds=(0.01, 0.13)); ef.max_sharpe(); record("ef_maxsharpe_bounds", ef, 0.0)
ef = ef_(); ef.add_sector_constraints(sector_mapper, sector_lower, sector_upper)
ef.max_sharpe(); record("ef_maxsharpe_sector", ef, 0.0)
ef = ef_(); ef.add_constraint(lambda w: w[1] - 2 * w[0] == 0); ef.max_sharpe()
record("ef_maxsharpe_pair", ef, 0.0)
ef = ef_(); ef.max_quadratic_utility(risk_aversion=2); record("ef_mqu", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.max_quadratic_utility(); record("ef_mqu_short", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.max_quadratic_utility(market_neutral=True)
record("ef_mqu_mn", ef)
ef = ef_(); ef.add_objective(objective_functions.L2_reg, gamma=2)
ef.max_quadratic_utility(risk_aversion=5); record("ef_mqu_l2", ef)
ef = ef_(); ef.efficient_risk(0.19); record("ef_risk", ef)
ef = ef_(); ef.efficient_risk(1.0); record("ef_risk_limit", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.efficient_risk(0.19); record("ef_risk_short", ef)
ef = ef_(); ef.add_objective(objective_functions.L2_reg, gamma=1); ef.efficient_risk(0.19)
record("ef_risk_l2", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.efficient_risk(0.21, market_neutral=True)
record("ef_risk_mn", ef)
ef = ef_(); ef.add_sector_constraints(sector_mapper, sector_lower, sector_upper)
ef.efficient_risk(0.19); record("ef_risk_sector", ef)
ef = ef_(); ef.efficient_return(0.25); record("ef_return", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.efficient_return(0.25); record("ef_return_short", ef)
ef = ef_(weight_bounds=(-1, 1)); ef.efficient_return(0.25, market_neutral=True)
record("ef_return_mn", ef)
ef = ef_(); ef.add_objective(objective_functions.L2_reg, gamma=1); ef.efficient_return(0.25)
record("ef_return_l2", ef)
ef = ef_(); put("ef_max_return", ef._max_return())
ef = EfficientFrontier(None, S); ef.min_volatility(); put("ef_minvol_norets_w", ef.weights)
# other risk models
ef = EfficientFrontier(mu, risk_models.semicovariance(df)); ef.max_sharpe()
record("ef_maxsharpe_semicov", ef, 0.0)
ef = EfficientFrontier(mu, cs.ledoit_wolf()); ef.add_objective(objective_functions.L2_reg)
ef.min_volatility(); record("ef_minvol_lw_l2", ef)
ef = EfficientFrontier(mu, risk_models.exp_cov(df)); ef.max_sharpe()
record("ef_maxsharpe_expcov", ef, 0.0)
# tracking error, as a convex custom objective
bench = np.ones(20) / 20
ef = ef_(); ef.convex_objective(objective_functions.ex_ante_tracking_error, cov_matrix=S,
                                benchmark_weights=bench)
record("ef_te_exante", ef)
hist = rets.dropna().values[-500:]
bret = hist.mean(axis=1) * 1.1
ef = ef_(); ef.convex_objective(objective_functions.ex_post_tracking_error,
                                historic_returns=hist, benchmark_returns=bret)
record("ef_te_expost", ef)
import cvxpy as cp  # noqa: E402


def logarithmic_barrier(w, cov_matrix, k=0.1):
    log_sum = cp.sum(cp.log(w))
    var = cp.quad_form(w, cov_matrix)
    return var - k * log_sum


ef = ef_(); ef.convex_objective(logarithmic_barrier, cov_matrix=S)
record("ef_logbarrier", ef)


def kelly_objective(w, e_returns, cov_matrix, k=3):
    variance = cp.quad_form(w, cov_matrix)
    objective = variance * 0.5 * k - w @ e_returns
    return objective


ef = ef_(); ef.convex_objective(kelly_objective, e_returns=mu.values, cov_matrix=S.values)
record("ef_kelly", ef)


def deviation_risk_parity(w, cov_matrix):
    diff = w * np.dot(cov_matrix, w) - (w * np.dot(cov_matrix, w)).reshape(-1, 1)
    return (diff**2).sum().sum()


ef = ef_(); ef.nonconvex_objective(deviation_risk_parity, ef.cov_matrix)
record("ef_drp", ef)


def neg_sharpe(w, mu_, cov):
    return -(w @ mu_) / np.sqrt(np.dot(w, np.dot(cov, w)))


ef = ef_(); ef.nonconvex_objective(neg_sharpe, objective_args=(ef.expected_returns,
                                                              ef.cov_matrix))
record("ef_nc_sharpe", ef)

# ---------------------------------------------------------------- semivariance, CVaR, CDaR
dfa = df.dropna(axis=0, how="any")
mua = expected_returns.mean_historical_return(dfa)
ra = expected_returns.returns_from_prices(dfa)
put("dfa_shape", dfa.shape)
put("mua", mua)
es = EfficientSemivariance(mua, ra); es.min_semivariance(); record("es_min", es)
es = EfficientSemivariance(mua, ra, weight_bounds=(-1, 1)); es.min_semivariance()
record("es_min_short", es)
es = EfficientSemivariance(mua, ra); es.max_quadratic_utility(risk_aversion=1)
record("es_mqu", es)
es = EfficientSemivariance(mua, ra); es.efficient_risk(0.2); record("es_risk", es)
es = EfficientSemivariance(mua, ra); es.efficient_return(0.3); record("es_return", es)
es = EfficientSemivariance(mua, ra, weight_bounds=(-1, 1))
es.efficient_return(0.3, market_neutral=True); record("es_return_mn", es)
es = EfficientSemivariance(mua, ra, benchmark=0.0001); es.min_semivariance()
record("es_min_b", es)
ec = EfficientCVaR(mua, ra); ec.min_cvar(); record("ecvar_min", ec)
ec = EfficientCVaR(mua, ra, beta=0.9, weight_bounds=(-1, 1)); ec.min_cvar()
record("ecvar_min_short", ec)
ec = EfficientCVaR(mua, ra); ec.efficient_return(0.3); record("ecvar_return", ec)
ec = EfficientCVaR(mua, ra); ec.efficient_risk(0.04); record("ecvar_risk", ec)
ec = EfficientCVaR(mua, ra, weight_bounds=(-1, 1)); ec.efficient_risk(0.04, market_neutral=True)
record("ecvar_risk_mn", ec)
ed = EfficientCDaR(mua, ra); ed.min_cdar(); record("ecdar_min", ed)
ed = EfficientCDaR(mua, ra); ed.efficient_return(0.3); record("ecdar_return", ed)
ed = EfficientCDaR(mua, ra); ed.efficient_risk(0.12); record("ecdar_risk", ed)
ed = EfficientCDaR(mua, ra, beta=0.9, weight_bounds=(-1, 1)); ed.min_cdar(market_neutral=False)
record("ecdar_min_short", ed)

# ---------------------------------------------------------------- CLA
cla = CLA(mu, S); cla.max_sharpe(); record("cla_maxsharpe", cla)
cla = CLA(mu, S); cla.min_volatility(); record("cla_minvol", cla)
put("cla_nturning", len(cla.w))
m_, s_, _ = cla.efficient_frontier(points=100)
put("cla_frontier_mu", m_); put("cla_frontier_sigma", s_)
cla = CLA(mu, S, weight_bounds=(-1, 1)); cla.max_sharpe(); record("cla_maxsharpe_short", cla)
cla = CLA(mu, S, weight_bounds=(0.01, 0.13)); cla.min_volatility()
record("cla_minvol_bounds", cla)

# ---------------------------------------------------------------- HRP
hrp = HRPOpt(rets); hrp.optimize(); record("hrp", hrp)
for method in ["complete", "average", "ward", "weighted", "centroid", "median"]:
    hrp = HRPOpt(rets); hrp.optimize(linkage_method=method); put("hrp_" + method + "_w", hrp.weights)
cov_big = pd.read_csv(os.path.join(data, "cov_matrix.csv"), index_col=0)
hrp = HRPOpt(cov_matrix=cov_big); hrp.optimize()
put("hrp_cov_w", hrp.weights); put("hrp_cov_perf", hrp.portfolio_performance()[1])
hrp = HRPOpt(rets); hrp.optimize()
put("hrp_order", np.array(sch.to_tree(hrp.clusters, rd=False).pre_order()))
put("hrp_linkage", hrp.clusters)

# ---------------------------------------------------------------- Black-Litterman
spy_s = spy.squeeze("columns")
delta = black_litterman.market_implied_risk_aversion(spy_s, risk_free_rate=0.02)
put("bl_delta", delta)
prior = black_litterman.market_implied_prior_returns(mcaps, delta, S, risk_free_rate=0.02)
put("bl_prior", prior.values)
viewdict = {"GOOG": 0.40, "AAPL": -0.30, "FB": 0.30, "BABA": 0}
bl = BlackLittermanModel(S, pi=prior, absolute_views=viewdict)
put("bl_rets", bl.bl_returns().values)
put("bl_cov", bl.bl_cov().values)
bl.bl_weights(delta); put("bl_w", bl.weights)
put("bl_perf", bl.portfolio_performance())
bl = BlackLittermanModel(S, pi="market", market_caps=mcaps, risk_aversion=delta,
                         absolute_views=viewdict, risk_free_rate=0.02)
put("bl_mkt_rets", bl.bl_returns().values)
bl = BlackLittermanModel(S, pi=prior, absolute_views=viewdict, omega="idzorek",
                         view_confidences=[0.6, 0.2, 0.9, 0.5])
put("bl_idz_omega", np.diag(bl.omega)); put("bl_idz_rets", bl.bl_returns().values)
P = np.zeros((2, 20)); P[0, 0] = 1; P[0, 1] = -1; P[1, 4] = 0.5; P[1, 5] = 0.5
Q = np.array([0.05, 0.1])
bl = BlackLittermanModel(S, pi="equal", Q=Q, P=P, tau=0.1)
put("bl_rel_rets", bl.bl_returns().values); put("bl_rel_cov", bl.bl_cov().values)
ema_prior = expected_returns.ema_historical_return(df)
Slw = risk_models.CovarianceShrinkage(df).ledoit_wolf()
bl = BlackLittermanModel(Slw, pi=ema_prior, Q=pd.Series(0.1, index=Slw.columns))
put("bl_allviews_rets", bl.bl_returns().values)

# ---------------------------------------------------------------- discrete allocation
latest = get_latest_prices(df)
put("latest_prices", latest.values)
ef = ef_(); w = ef.max_sharpe(risk_free_rate=0.02)
da = DiscreteAllocation(w, latest, short_ratio=0.3)
alloc, left = da.greedy_portfolio()
put("da_greedy_alloc", [alloc.get(t, 0) for t in tickers]); put("da_greedy_left", left)
put("da_greedy_rmse", da._allocation_rmse_error(verbose=False))
da = DiscreteAllocation(w, latest, short_ratio=0.3)
alloc, left = da.lp_portfolio(solver="ECOS_BB")
put("da_lp_alloc", [alloc.get(t, 0) for t in tickers]); put("da_lp_left", left)
ef = ef_(weight_bounds=(-1, 1)); w = ef.max_sharpe(risk_free_rate=0.02)
put("da_short_weights", [w[t] for t in tickers])
da = DiscreteAllocation(w, latest, short_ratio=0.3)
alloc, left = da.greedy_portfolio()
put("da_greedy_short_alloc", [alloc.get(t, 0) for t in tickers]); put("da_greedy_short_left", left)
da = DiscreteAllocation(w, latest, total_portfolio_value=50000, short_ratio=0.5)
alloc, left = da.greedy_portfolio(reinvest=True)
put("da_greedy_reinvest_alloc", [alloc.get(t, 0) for t in tickers])
put("da_greedy_reinvest_left", left)
da = DiscreteAllocation(w, latest, short_ratio=0.3)
alloc, left = da.lp_portfolio(solver="ECOS_BB")
put("da_lp_short_alloc", [alloc.get(t, 0) for t in tickers]); put("da_lp_short_left", left)

with open(out_name, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", len(lines), "values to", out_name)
