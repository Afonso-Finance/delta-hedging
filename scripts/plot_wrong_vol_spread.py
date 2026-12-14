"""Plot the P&L spread against N when hedging at 20% implied volatility and the realized one differs."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent  # the delta-hedging folder
sys.path.insert(0, str(ROOT / "src"))

from black_scholes import gamma
from gbm import simulate_gbm
from hedging import delta_hedge_pnl

S0, K, T, r = 100.0, 100.0, 1.0, 0.05
sigma_implied = 0.20
Ns = [4, 12, 26, 52, 126, 252, 1008]  # 1008 = 4 hedges a day
cases = [(0.15, "#00b894", "realized 15%"),
         (0.20, "#257de0", "realized 20% (= implied)"),
         (0.25, "#f47230", "realized 25%")]
ink = "#191919"

fig, ax = plt.subplots(figsize=(7, 4))
for sigma_real, color, label in cases:
    sds = [delta_hedge_pnl(S0, K, T, r, sigma_real, r, n, 20_000, seed=42, sigma_hedge=sigma_implied).std()
           for n in Ns]
    print(f"realized {sigma_real:.0%}: std of P&L for N = {Ns}: {np.round(sds, 2)}")
    ax.loglog(Ns, sds, "o-", color=color, linewidth=1.5)
    ax.text(Ns[-1] * 1.2, sds[-1], label, va="center", fontsize=9, color=ink)

ax.set_xticks(Ns, labels=[str(n) for n in Ns])
ax.set_yticks([0.25, 0.5, 1, 2, 4], labels=["0.25", "0.5", "1", "2", "4"])
ax.minorticks_off()
ax.set_xlabel("Rebalances N")
ax.set_ylabel("Standard deviation of P&L")
ax.set_title("With the wrong vol the spread stops falling (20 000 paths)", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures" / "wrong_vol_spread.png", dpi=150)

# Direct check at N = 1008: on each path, the gamma term (the sum inside the expectation
# of the wrong-volatility formula) against the P&L. Same seed, so simulate_gbm gives the same paths.
N, dt = Ns[-1], T / Ns[-1]
for sigma_real in (0.15, 0.25):
    pnl = delta_hedge_pnl(S0, K, T, r, sigma_real, r, N, 20_000, seed=42, sigma_hedge=sigma_implied)
    paths = simulate_gbm(S0, T, r, sigma_real, N, 20_000, seed=42)
    gamma_sum = np.zeros(20_000)
    for k in range(N):
        t = k * dt
        gamma_sum += np.exp(r * (T - t)) * gamma(paths[:, k], K, T - t, r, sigma_implied) * paths[:, k] ** 2 * dt
    gamma_term = 0.5 * (sigma_implied**2 - sigma_real**2) * gamma_sum
    print(f"realized {sigma_real:.0%}, N = {N}: std of P&L {pnl.std():.2f}, "
          f"gamma term mean {gamma_term.mean():+.2f} and std {gamma_term.std():.2f}, "
          f"correlation with the P&L {np.corrcoef(pnl, gamma_term)[0, 1]:.2f}, "
          f"std of the rest {(pnl - gamma_term).std():.2f}")

plt.show()