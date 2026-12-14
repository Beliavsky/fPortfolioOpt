!> fPortfolioOpt: financial portfolio optimization in modern Fortran.
!>
!> A translation of PyPortfolioOpt (https://github.com/PyPortfolio/PyPortfolioOpt,
!> MIT license, Copyright (c) 2018 Robert Andrew Martin). This module re-exports
!> the public interface of all the modules: `use portfolioopt` is enough.
module portfolioopt
use pfo_kinds, only: dp, ticker_len, nan, is_nan, set_warnings, pfo_ok, pfo_value_error, &
   pfo_type_error, pfo_optimization_error, pfo_instantiation_error, pfo_not_implemented, &
   pfo_io_error
use pfo_io, only: read_csv_table, write_csv_table, read_csv_series, align_to_labels, label_len
use pfo_stats, only: pairwise_cov, pairwise_corr, drop_all_nan_rows, drop_any_nan_rows, &
   cvar_of_losses
use pfo_expected_returns, only: returns_from_prices, prices_from_returns, return_model, &
   mean_historical_return, ema_historical_return, capm_return
use pfo_risk_models, only: fix_nonpositive_semidefinite, risk_matrix, sample_cov, semicovariance, &
   exp_cov, min_cov_determinant, cov_to_corr, corr_to_cov, covariance_shrinkage
use pfo_objective_functions, only: portfolio_variance, portfolio_return, sharpe_ratio, l2_reg, &
   quadratic_utility, transaction_cost, ex_ante_tracking_error, ex_post_tracking_error
use pfo_qp, only: qp_problem, ipm_threshold
use pfo_base, only: base_optimizer, base_convex_optimizer, portfolio_performance, &
   custom_objective, custom_constraints, ticker_index
use pfo_efficient_frontier, only: efficient_frontier
use pfo_efficient_semivariance, only: efficient_semivariance
use pfo_efficient_cvar, only: efficient_cvar
use pfo_efficient_cdar, only: efficient_cdar, drawdowns
use pfo_cla, only: cla
use pfo_hierarchical_portfolio, only: hrp_opt, linkage, quasi_diagonal_order
use pfo_black_litterman, only: black_litterman_model, market_implied_prior_returns, &
   market_implied_risk_aversion
use pfo_discrete_allocation, only: discrete_allocation, get_latest_prices
use pfo_plotting, only: plot_efficient_frontier, efficient_frontier_curve, plot_covariance, &
   plot_weights, plot_dendrogram
implicit none
public
end module portfolioopt
