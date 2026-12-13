"""Tests for the delta hedging simulator in src/hedging.py."""
import numpy as np
import pytest

from black_scholes import call_delta, call_price
from gbm import simulate_gbm
from hedging import delta_hedge_pnl

S0, K, T, r, sigma = 100.0, 100.0, 1.0, 0.05, 0.20
n_paths = 20_000


def test_one_rebalance_by_hand():
    """With one hedge held to T: P&L = (C - delta S0) e^(rT) + delta S_T - payoff."""
    pnl = delta_hedge_pnl(S0, K, T, r, sigma, r, 1, 1000, seed=3)
    S_T = simulate_gbm(S0, T, r, sigma, 1, 1000, seed=3)[:, -1]
    d = call_delta(S0, K, T, r, sigma)
    by_hand = (call_price(S0, K, T, r, sigma) - d * S0) * np.exp(r * T) + d * S_T - np.maximum(S_T - K, 0)
    assert pnl == pytest.approx(by_hand, abs=1e-10)


@pytest.mark.parametrize("mu", [0.05, 0.15])
def test_mean_pnl_is_zero(mu):
    """Mean P&L is 0 within 4 standard errors (for mu != r there is a bias, but it shrinks like 1/N)."""
    pnl = delta_hedge_pnl(S0, K, T, r, sigma, mu, 252, n_paths, seed=42)
    se = pnl.std() / np.sqrt(n_paths)
    assert pnl.mean() == pytest.approx(0.0, abs=4 * se)


# N = 1: exact value (integral over the log-normal S_T)
@pytest.mark.parametrize("n, sd", [(1, 5.95), (12, 1.94), (52, 0.94), (252, 0.44)])
def test_pnl_std_reference_values(n, sd):
    """Standard deviation of the P&L matches the reference values."""
    pnl = delta_hedge_pnl(S0, K, T, r, sigma, r, n, n_paths, seed=42)
    assert pnl.std() == pytest.approx(sd, rel=0.05)


def test_std_falls_like_one_over_sqrt_n():
    """sd(52) / sd(252) = sqrt(252 / 52)."""
    sd52 = delta_hedge_pnl(S0, K, T, r, sigma, r, 52, n_paths, seed=42).std()
    sd252 = delta_hedge_pnl(S0, K, T, r, sigma, r, 252, n_paths, seed=42).std()
    assert sd52 / sd252 == pytest.approx(np.sqrt(252 / 52), rel=0.1)


def test_drift_bias_one_rebalance():
    """mu = 15% and a single hedge: the mean P&L is not 0, it is the exact value -0.9755."""
    pnl = delta_hedge_pnl(S0, K, T, r, sigma, 0.15, 1, n_paths, seed=42)
    se = pnl.std() / np.sqrt(n_paths)
    assert pnl.mean() == pytest.approx(-0.9755, abs=4 * se)  # exact: closed form with drift mu


def test_two_rebalances_by_hand():
    """With N = 2 the rebalancing loop runs once: every step is checked by hand."""
    pnl = delta_hedge_pnl(S0, K, T, r, sigma, r, 2, 1000, seed=3)
    paths = simulate_gbm(S0, T, r, sigma, 2, 1000, seed=3)
    S1, S2 = paths[:, 1], paths[:, 2]
    dt = T / 2

    # t = 0: sell the call, buy delta_0 shares, the rest goes to the bank
    d0 = call_delta(S0, K, T, r, sigma)
    bank = call_price(S0, K, T, r, sigma) - d0 * S0

    # t = T/2: the bank grows one step, then move to delta_1 shares (self-financing)
    d1 = call_delta(S1, K, T - dt, r, sigma)
    bank = bank * np.exp(r * dt) - (d1 - d0) * S1

    # t = T: the bank grows one more step, sell the shares, pay the payoff
    by_hand = bank * np.exp(r * dt) + d1 * S2 - np.maximum(S2 - K, 0)

    assert pnl == pytest.approx(by_hand, abs=1e-10)