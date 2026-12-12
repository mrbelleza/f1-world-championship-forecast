# Probabilistic Forecasting & Bayesian Updating for the 2027 FIA Formula 1 World Championship

A vectorized Monte Carlo simulation engine built in **R** to estimate championship win probabilities across the 2027 Formula 1 season (22 drivers, 11 constructors, 24 Grands Prix, and 10 Sprint races).

---

## Business Problem & Motivation

In high-stakes sports, sponsorship valuation, predictive markets, and strategic resource allocation, point predictions ("who will win?") are insufficient. Decision-makers need **full probability distributions** that quantify tail risks, systemic constructor dependencies, and how uncertainty evolves as new performance data arrives.

This project frames the 2027 F1 World Championship as a **sequential probabilistic forecasting problem**:
1. **Pre-Season Baseline:** Estimating initial driver and constructor strength from empirical 2026 telemetry and race outcomes while accounting for late-season development trajectories and off-season R&D uncertainty.
2. **In-Season Bayesian Updating:** Locking in realized race points after each Grand Prix and updating posterior pace and reliability distributions across the remaining calendar.

---

## Methodology & Statistical Architecture

The simulation runs **100,000 vectorized full-season trajectories** using 3D array operations in R (`[Drivers × Races × Simulations]`), incorporating five core modeling components:

### 1. Exponentially Weighted Pace Estimation
Under evolving technical regulations, full-season averages introduce lag bias. Clean green-flag lap times (excluding pit in/out laps, safety cars, and inaccurate telemetry via FastF1) are normalized per race (`100 = fastest car`) and aggregated using exponential decay ($\lambda = 0.12$, corresponding to a ~5.8-race half-life / one quarterly upgrade cycle), weighting late-2026 competitiveness ~3.5x higher than early-season rounds.

### 2. Variance Decomposition (Constructor + Driver Effects)
Teammates share chassis aerodynamics, power units, and pit-wall execution. Treating drivers as statistically independent underestimates systemic risk (e.g., double DNFs or track-specific car deficits). Race performance is decomposed into shared and individual shocks:

$$\text{Perf}_{i, r, s} = \text{Pace}_{i, r} + u_{\text{team}[i], r, s} + e_{i, r, s}$$

where $\rho = 0.50$ attributes 50% of race-to-race variance to constructor-level shocks ($u$) and 50% to individual driver execution ($e$), preserving total empirical variance while enabling realistic constructor surges and midfield podiums.

### 3. Bayesian Shrinkage & Beta-Binomial Reliability
* **Small-Sample Regularization:** Drivers entering 2027 with limited 2026 race starts (e.g., rookies or late-season seat changes like Rafael Câmara at Haas) are shrunk toward their constructor's baseline pace and variance (`w = min(1, n_gps / 12)`).
* **Smoothed DNF Rates:** Empirical retirement rates from 2026 are regularized via a Beta-Binomial prior (accounting for `"Lapped"` classifications) and split into 20% constructor-wide mechanical failures and 80% driver/incident retirements.

### 4. Off-Season Development Uncertainty
To avoid overfitting 2027 to the final round of 2026, each simulation draws a team-level winter R&D shock ($\sigma = 0.25$), capturing scenarios where rival constructors close the performance gap over the winter break.

### 5. Sequential In-Season Updating
After each completed round $t$, realized GP and Sprint points are locked in, off-season uncertainty decays proportionally to remaining races, and empirical 2027 pace/reliability evidence updates the pre-season prior (`weight = n_obs / (n_obs + 6)`).

---

## Pre-Season 2027 Baseline Results (100,000 Simulations)

Based on empirical 2026 telemetry and official 2027 grid/calendar rules (24 GPs, 10 Sprints, no fastest-lap bonus point):

| Rank | Driver | Code | Constructor | Base Pace | DNF % | Titles (100k) | Title Prob. | Avg. Points | Avg. Wins |
| :--- | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | Andrea Kimi Antonelli | ANT | Mercedes | 99.80 | 5.8% | 57,615 | **57.62%** | 305.5 | 3.28 |
| 2 | Max Verstappen | VER | Red Bull | 99.56 | 15.5% | 13,740 | **13.74%** | 244.7 | 2.38 |
| 3 | Charles Leclerc | LEC | Ferrari | 99.54 | 12.3% | 13,606 | **13.61%** | 249.1 | 2.32 |
| 4 | Lewis Hamilton | HAM | Ferrari | 99.28 | 5.8% | 7,142 | **7.14%** | 233.7 | 2.17 |
| 5 | Lando Norris | NOR | McLaren | 99.22 | 15.5% | 3,443 | **3.44%** | 205.7 | 1.90 |
| 6 | George Russell | RUS | Mercedes | 99.39 | 12.3% | 2,096 | **2.10%** | 226.3 | 1.72 |
| 7 | Oscar Piastri | PIA | McLaren | 99.12 | 12.3% | 2,096 | **2.10%** | 196.8 | 1.48 |
| 8 | Isack Hadjar | HAD | Red Bull | 98.81 | 10.0% | 153 | **0.15%** | 164.2 | 0.98 |
| 9 | Pierre Gasly | GAS | Alpine | 97.94 | 9.0% | 80 | **0.08%** | 129.1 | 1.46 |

---

## Repository Structure

```text
f1-2027-monte-carlo/
├── README.md                   # Business framing, methodology, and baseline results
├── data/
│   └── prior_grid_2027.rds     # Processed 2026 empirical priors ready for simulation
├── R/
│   ├── 01_build_prior_2026.R   # FastF1/Jolpica extraction & weighted parameter estimation
│   ├── 02_sim_preseason.R      # Vectorized pre-season Monte Carlo engine (100k runs)
│   └── 03_update_season.R      # Sequential Bayesian updating after each 2027 round
└── output/
    └── historico_odds_2027.csv # Time-series tracking of title probabilities across 2027