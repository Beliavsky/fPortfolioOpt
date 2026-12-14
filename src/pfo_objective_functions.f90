!> Objective functions evaluated at given weights: a translation of
!> pypfopt.objective_functions for numeric weights.
!>
!> Inside the optimizers the same objectives are added to a quadratic program as
!> terms (see pfo_base: add_l2_reg, add_transaction_cost, ...), which takes the
!> place of the cvxpy expressions built by these functions in PyPortfolioOpt.
module pfo_objective_functions
use pfo_kinds, only: dp
implicit none
private
public :: portfolio_variance, portfolio_return, sharpe_ratio, l2_reg, quadratic_utility, &
   transaction_cost, ex_ante_tracking_error, ex_post_tracking_error

contains

!> w' cov w
pure real(kind=dp) function portfolio_variance(w, cov_matrix)
real(kind=dp), intent(in) :: w(:), cov_matrix(:, :)
portfolio_variance = dot_product(w, matmul(cov_matrix, w))
end function portfolio_variance

!> w' mu, negated by default (as an objective to minimise)
pure real(kind=dp) function portfolio_return(w, expected_returns, negative)
real(kind=dp), intent(in) :: w(:), expected_returns(:)
logical, intent(in), optional :: negative
portfolio_return = dot_product(w, expected_returns)
if (present(negative)) then
   if (.not. negative) return
end if
portfolio_return = -portfolio_return
end function portfolio_return

!> (w' mu - rf)/sqrt(w' cov w), negated by default
pure real(kind=dp) function sharpe_ratio(w, expected_returns, cov_matrix, risk_free_rate, negative)
real(kind=dp), intent(in) :: w(:), expected_returns(:), cov_matrix(:, :)
real(kind=dp), intent(in), optional :: risk_free_rate
logical, intent(in), optional :: negative
real(kind=dp) :: rf
rf = 0.0_dp
if (present(risk_free_rate)) rf = risk_free_rate
sharpe_ratio = (dot_product(w, expected_returns) - rf)/sqrt(portfolio_variance(w, cov_matrix))
if (present(negative)) then
   if (.not. negative) return
end if
sharpe_ratio = -sharpe_ratio
end function sharpe_ratio

!> gamma * sum(w**2)
pure real(kind=dp) function l2_reg(w, gamma)
real(kind=dp), intent(in) :: w(:)
real(kind=dp), intent(in), optional :: gamma
l2_reg = sum(w**2)
if (present(gamma)) l2_reg = gamma*l2_reg
end function l2_reg

!> w' mu - 0.5 * risk_aversion * w' cov w, negated by default
pure real(kind=dp) function quadratic_utility(w, expected_returns, cov_matrix, risk_aversion, &
   negative)
real(kind=dp), intent(in) :: w(:), expected_returns(:), cov_matrix(:, :), risk_aversion
logical, intent(in), optional :: negative
quadratic_utility = dot_product(w, expected_returns) &
   - 0.5_dp*risk_aversion*portfolio_variance(w, cov_matrix)
if (present(negative)) then
   if (.not. negative) return
end if
quadratic_utility = -quadratic_utility
end function quadratic_utility

!> k * sum(|w - w_prev|), with k = 0.001 by default
pure real(kind=dp) function transaction_cost(w, w_prev, k)
real(kind=dp), intent(in) :: w(:), w_prev(:)
real(kind=dp), intent(in), optional :: k
transaction_cost = sum(abs(w - w_prev))
if (present(k)) then
   transaction_cost = k*transaction_cost
else
   transaction_cost = 0.001_dp*transaction_cost
end if
end function transaction_cost

!> (w - b)' cov (w - b)
pure real(kind=dp) function ex_ante_tracking_error(w, cov_matrix, benchmark_weights)
real(kind=dp), intent(in) :: w(:), cov_matrix(:, :), benchmark_weights(:)
ex_ante_tracking_error = portfolio_variance(w - benchmark_weights, cov_matrix)
end function ex_ante_tracking_error

!> sum of squared deviations from their mean of the active returns R w - r_b
pure real(kind=dp) function ex_post_tracking_error(w, historic_returns, benchmark_returns)
real(kind=dp), intent(in) :: w(:), historic_returns(:, :), benchmark_returns(:)
real(kind=dp) :: x(size(benchmark_returns))
x = matmul(historic_returns, w) - benchmark_returns
ex_post_tracking_error = sum((x - sum(x)/size(x))**2)
end function ex_post_tracking_error

end module pfo_objective_functions
