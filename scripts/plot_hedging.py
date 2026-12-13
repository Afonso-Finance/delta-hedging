"""Plot the P&L of a delta-hedged short call and its spread against N."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent  # the delta-hedging folder
sys.path.insert(0, str(ROOT / "src"))

from hedging import delta_hedge_pnl

S0, K, T, r, sigma = 100.0, 100.0, 1.0, 0.05, 0.20
Ns = [4, 12, 26, 52, 126, 252]
sds = [delta_hedge_pnl(S0, K, T, r, sigma, r, n, 20_000, seed=42).std() for n in Ns]
slope = np.polyfit(np.log(Ns[1:]), np.log(sds[1:]), 1)[0]  # std ~ N^slope, N = 12 to 252
print(f"Fitted exponent (N = 12 to 252): {slope:.3f}")
pnl12 = delta_hedge_pnl(S0, K, T, r, sigma, r, 12, 20_000, seed=42)
pnl252 = delta_hedge_pnl(S0, K, T, r, sigma, r, 252, 20_000, seed=42)

blue, orange, ink = "#257de0", "#f47230", "#191919"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))

bins = np.linspace(-6, 6, 121)
ax1.hist(pnl12, bins=bins, color=orange, alpha=0.5)
ax1.hist(pnl252, bins=bins, color=blue, alpha=0.5)
ax1.text(2.3, 420, "N = 12 (monthly)", color=ink)
ax1.text(0.8, 1900, "N = 252 (daily)", color=ink)
ax1.set_xlabel("Final P&L")
ax1.set_ylabel("Number of paths")
ax1.set_title("P&L of a delta-hedged short call (20 000 paths)", fontsize=10)

ax2.loglog(Ns, sds, "o-", color=blue, linewidth=1.5)
ax2.loglog(Ns, sds[0] * np.sqrt(Ns[0] / np.array(Ns)), "--", color=ink, linewidth=1)
ax2.text(126, 0.9 * sds[0] * np.sqrt(Ns[0] / 126), "1/√N  ", ha="right", va="top", color=ink)
ax2.set_xticks(Ns, labels=[str(n) for n in Ns])
ax2.set_yticks([0.5, 1, 2, 3], labels=["0.5", "1", "2", "3"])
ax2.minorticks_off()
ax2.set_xlabel("Rebalances N")
ax2.set_ylabel("Standard deviation of P&L")
ax2.set_title("The spread falls like 1/√N", fontsize=10)

for ax in (ax1, ax2):
    ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
(ROOT / "figures").mkdir(exist_ok=True)
fig.savefig(ROOT / "figures" / "hedging_pnl.png", dpi=150)
plt.show()