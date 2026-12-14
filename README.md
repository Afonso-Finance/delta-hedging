# Delta hedging simulator

This Python project does two things: it shows how option pricing with a discrete binomial tree converges to the Black-Scholes solution, and simulates (by Monte Carlo) the P&L of discrete delta hedging over many GBM price paths. Showing, in particular, how the P&L changes when the implied volatility differs from the realized one.

In short, the simulated delta hedging works in agreement with Black-Scholes theory. The standard deviation of the hedging P&L goes down from 6.0 with a single hedge to 0.43 with daily rebalancing (for large N it falls like 1/sqrt(N)) and its mean is zero since μ = r. If the hedging volatility is wrong, the mean P&L moves as the difference between the two option prices, grown with interest until maturity (+1.95 per call for a realized volatility of 15% instead of the implied 20%, and -1.97 if it is 25%). The P&L spread also stops falling like 1/sqrt(N): even with 4 hedges a day it stays at 0.68 and 0.88 (against 0.22 with the right volatility), because gamma depends on the path.

Unless stated otherwise, all results use S0 = K = 100, r = 5%, σ = 20% and T = 1 year.

This is my first quant finance project, and thus was made for me to practice and to better understand the core concepts.

## How to run

```bash
git clone https://github.com/Afonso-Finance/delta-hedging.git
cd delta-hedging
python -m venv .venv
.venv\Scripts\activate          # Windows
pip install -r requirements.txt
pytest -v
python scripts/plot_crr_convergence.py
python scripts/plot_gbm_paths.py
python scripts/plot_hedging.py
python scripts/plot_wrong_vol.py
python scripts/plot_wrong_vol_spread.py
```

## Results

### Binomial tree converges to Black-Scholes

![CRR tree price against the number of steps](figures/crr_convergence.png)


The Cox-Ross-Rubinstein model is used for the binomial tree (using risk-neutral probabilities). In this model, in each node the stock can go up by a factor u=exp(σ sqrt(Δt)) or down by d=1/u.
As seen in the picture, the CRR tree price zig-zags around the price given by Black-Scholes (10.4506).  Since S0=K, odd N land above the BS price and even N below (because the strike price equals one of the final nodes only for even N). The error shrinks like 1/N: -0.197 at N = 10, -0.020 at N = 100 and -0.002 at N = 1000.

### GBM paths (sanity check)

![Sample GBM paths and the distribution of ln S(T)](figures/gbm_paths.png)

Left: 20 daily paths (drift μ = 5%). Right: the histogram of ln S(T) for 100 000 paths, with the theoretical distribution N(4.635, 0.2^2) on top. They agree with each other: the simulated mean and variance are 4.6354 and 0.0398, and the theory gives 4.6352 and 0.0400. The mean is 4.635 and not 4.655 because of the Itô correction (-σ^2/2).

### Delta hedging: the P&L spread falls like 1/sqrt(N)

![Delta hedging P&L and its standard deviation against N](figures/hedging_pnl.png)

A call is sold at the Black-Scholes price and delta-hedged N times until reaching maturity, over 20 000 paths with μ = r (and implied vol = realized vol). 

The left panel shows the P&L histograms for monthly and daily rebalancing, and the right panel shows how the standard deviation changes with N (on log-log axes, next to a 1/sqrt(N) line). With μ = r the mean P&L is zero for every N (this holds for any self-financing strategy). Therefore what the hedge controls is the spread. With a different drift there is a bias that shrinks like 1/N: for μ = 15% and a single hedge it is -0.98 (an exact value, which the simulation matches), and with daily rebalances it is about the same size as the Monte Carlo error.

| Rebalances N  | Std of P&L | Std x sqrt(N) |
|--------------------------|-------------------|----------------|
| 1 (hedge once)|      6.00       |    6.00     |
| 12 (monthly)    |      1.94       |    6.73     |
| 52 (weekly)      |      0.95       |    6.87     |
| 252 (daily)        |      0.43       |    6.85     |

(Each standard deviation has a Monte Carlo error of about 1%, so 6.85 and 6.87 are the same within noise.)

For large N the spread follows the 1/sqrt(N) law: half the risk corresponds to 4x the rebalances. A fit for N = 12 to 252 gives an exponent of -0.49 (printed by `scripts/plot_hedging.py`).

So, when the volatility is right discrete delta hedging has no bias when μ = r, and otherwise has only a bias that shrinks like 1/N. The only risk left comes from rebalancing at discrete times. That risk falls like 1/sqrt(N): std ~ 6.9/sqrt(N) for S0 = K = 100, σ = 20% and T = 1 (no transaction costs).

### Hedging with the wrong volatility

![P&L when hedging at 20% implied volatility](figures/wrong_vol_pnl.png)

For each of the 3 pairs (implied volatility, realized volatility) = (20%, 15%), (20%, 20%) and (20%, 25%), 20 000 paths are simulated (with the realized volatility) and on each path the call is sold and hedged daily (with the implied volatility). This gives 3 sets of 20 000 P&Ls each, which are plotted as histograms in the figure.

The 3 sets of paths use the same random shocks (they come from common random numbers): they have the same ups and downs, only scaled by a different volatility. Therefore the differences between the histograms are only due to the different volatilities.

The average P&L for each pair is calculated via sample-mean Monte Carlo, using the 20 000 paths.

The results: the mean P&L is +1.95 +/- 0.005 at 15% realized volatility, 0.00 +/- 0.003 at 20% and -1.97 +/- 0.007 at 25% (+/- one Monte Carlo standard error, std/sqrt(20 000)). With μ = r this matches the price difference (C(σ_imp) - C(σ_real)) exp(rT), which is +1.95 and -1.98. This mean does not depend on the hedge (any self-financing strategy gives the same average): what hedging at the implied volatility changes is the spread.

Another thing the figure shows is that the histograms get wider when the volatility is wrong (std 0.74 at 15% and 0.99 at 25%, against 0.43 at 20%). There are two effects: the ordinary discrete-hedging noise (which grows with the realized volatility) and the vol mismatch itself. For the latter, each day adds on average (1/2)ΓS^2(σ_imp^2 - σ_real^2)Δt, and Γ depends on the path: the ones that stay near the strike pick up much more of this than paths that move away from it. The final P&L thus depends on where the path went. This second effect comes from hedging with the implied volatility: if the hedge used the realized volatility instead (assuming it was known), the P&L (C(σ_imp) - C(σ_real)) exp(rT) would be locked in, and only the ordinary discrete-hedging noise would be left.

![P&L spread against N when hedging at 20% implied volatility](figures/wrong_vol_spread.png)

To separate the two effects, the figure above repeats the hedge for more rebalances, up to N = 1008 (4 hedges a day). With the right volatility the spread keeps falling like 1/sqrt(N): 4x the rebalances halve it, from 0.43 to 0.22. With the wrong one it stops at a floor: it only goes from 0.74 to 0.68 at 15% and from 0.99 to 0.88 at 25%. This floor is the path-dependent gamma part, and it does not go away even with continuous hedging.

This can be checked directly: at N = 1008 the script also computes, on each path, the gamma term (the sum inside the expectation of the wrong-volatility formula, see Method). Its standard deviation is 0.65 at 15% and 0.83 at 25% (out of 0.68 and 0.88), and its correlation with the P&L of each path is 0.98 and 0.93. What is left (0.14 and 0.32) is the discrete-hedging noise, which keeps falling with N. The mean of the gamma term is +1.96 and -1.98, close to the price difference, so the same formula gives both the mean and the spread.

We conclude that, on average, the option seller who delta hedges profits if σ_imp > σ_real and loses if σ_imp < σ_real: loosely speaking, the trade is a bet on volatility and not on the direction of the stock (this is one of the big takeaways).

## Method

**Black-Scholes** (`src/black_scholes.py`). The Black-Scholes formulas for European calls and puts (no dividends), and the Greeks Δ = N(d1) and Γ (the ones needed for hedging).

**Binomial tree** (`src/binomial.py`). CRR tree with u = exp(σ sqrt(Δt)), d = 1/u and risk-neutral probability q = (exp(rΔt) - d)/(u - d). The price is computed twice: by backward induction and by the closed-form binomial sum of the discounted payoffs (as a check).

**GBM paths** (`src/gbm.py`). The paths use the exact log-normal step (and thus there is no discretization error):

```math
S(t+\Delta t) = S(t)\exp\left(\left(\mu - \tfrac{1}{2}\sigma^2\right)\Delta t + \sigma\sqrt{\Delta t}\,Z\right), \qquad Z \sim N(0,1)
```

**Delta hedging** (`src/hedging.py`). At t = 0 the call is sold at the Black-Scholes price. Δ shares are bought  and the rest of the cash goes to a bank account with interest rate r. At each rebalancing date the bank grows by one step of interest and the number of shares is moved to a new Δ in a self-financing way. At maturity the shares are sold and the call's payoff is paid. In one step the hedge makes an error of

```math
\text{P\&L}_{\text{step}} \approx \tfrac{1}{2}\,\Gamma\left(\sigma^2 S^2 \Delta t - (\Delta S)^2\right)
```

whose standard deviation is proportional to Δt. Adding N roughly independent errors gives sqrt(N) Δt, which is proportional to 1/sqrt(N).

**Wrong volatility.** The paths use the realized volatility, but the selling price and every Δ use the implied one. Then the expected P&L is

```math
\mathbb{E}[\text{P\&L}] \approx \mathbb{E}\left[\sum_k \tfrac{1}{2}\,\Gamma_k S_k^2 \left(\sigma_{\text{imp}}^2 - \sigma_{\text{real}}^2\right) e^{r(T-t_k)}\,\Delta t\right]
```

with Γ calculated with the implied volatility.

## Tests

The tests use pytest (24 test functions, 40 cases in total since some run with different parameters). The idea is always to compare the code with something I already know the answer to:

- Black-Scholes: the call and put prices, and Δ and Γ compared with finite differences.
- Binomial tree: a two-step tree done by hand, put-call parity, and the two pricing methods giving the same price.
- GBM: the mean and variance of ln S(t), and E[S(T)] = S0 exp(μT).
- Delta hedging: one and two rebalances checked by hand on every path, zero mean P&L for μ = r, the bias for μ = 15% with a single hedge (compared with its exact value, -0.98), and the std of the P&L falling like 1/sqrt(N) (for N = 1 it is compared with the exact value, 5.95).
- Wrong volatility: the mean P&L compared with both formulas above.

The tests with random numbers use fixed seeds and a tolerance of 4 standard errors (the std ones use 5% and 10% instead).

## Next steps

The project uses the usual textbook setting: the stock follows GBM, constante volatilities, and no T-costs. Real markets break all three (and that is where hedging gets hard):

- Trading costs: every rebalance costs money. Hedging more often lowers the risk but raises the costs, so there is a balance to be done.
- Stochastic volatility: in real markets volatility goes up and down, and in a stochastic way.
- Sudden price jumps: a hedge cannot react to a jump in time, so jumps can cause large losses.
- Hedging with my own volatility forecast instead of the market's implied volatility, and comparing how risky each choice is.
- Delta-gamma hedging:  should make the hedging error fall much faster as N grows.