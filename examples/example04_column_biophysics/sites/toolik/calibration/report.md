# Fast calibration: toolik

## Validation

**Passed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| le | 3.98 | 3.55 | -11% |
| h | 1.59 | 1.58 | -0% |
| gpp | 6.67 | 2.79 | -58% |
| ustar | 0.44 | 0.44 | +0% |

RMSE in units of each target's sigma. Cost: default 8293.6, calibrated 3307.28.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | sd ratio alone | note | prior source |
|---|---|---|---|---|---|---|---|---|---|---|
| vcmax25_pft1+2+3 | trait | plant_type | 0.5053 | 0.4742-0.5388 | 1.127 | -1.22 | 0.09 | 0.08 |  | the PFTs' priors combined: PFT 1: Toolik-ecotype Eriophorum vaginatum (Schedlbau |
| stomatal_g0_pft4 | trait | plant_type | 0.09535 | 0.05636-0.09963 | 0.05 | +1.00 | 0.93 | 0.92 | near its upper bound, pushed by gpp | none measured: an effective key, its prior as wide as the range |
| kappa | observation | observation | 0.8478 | 0.8093-0.8884 | 1 | -3.14 | 0.87 | 0.76 |  | the gap between the provider's night-time and daytime partitionings (RECO agains |

sd ratio: the posterior's sd over the prior's; alone: with every other key held at its MAP. A key informed alone but not with the others free trades with them: [fit].groups can join its PFTs' copies.

leaf_angle_mean_pft1+2+3: one factor on PFTs 1, 2, 3 (their base values plus the MAP): PFT 1 63.24 -> 63.24, PFT 2 57.3 -> 57.3, PFT 3 57.3 -> 57.3

vcmax25_pft1+2+3: one factor on PFTs 1, 2, 3 (their base values times the MAP): PFT 1 68.9 -> 34.82, PFT 2 61.7 -> 31.18, PFT 3 78 -> 39.42

Fixed at their priors: leaf_angle_mean_pft1+2+3 (uninformed: posterior/prior sd ratio 0.96 >= 0.9)

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| le | 1.07 | 2.66 | 0.872 | 65 |
| h | 1.07 | 1.86 | 1.521 | 452 |
| gpp | 1.16 | 3.00 | 0.965 | 504 |
| ustar | 0.20 | 1.00 | 1.003 | 767 |

le, model/tower by local hour: too few rows in every hour
le, by light: SW quartile 1 0.96, SW quartile 2 1.05, SW quartile 3 0.79, SW quartile 4 0.80

h, model/tower by local hour: 2 h 1.01, 3 h 1.12, 4 h 0.93, 5 h 0.63, 6 h 3.67, 7 h 1.52, 8 h 1.41, 9 h 1.25, 10 h 1.30, 11 h 1.39, 12 h 1.34, 13 h 1.31, 14 h 1.42, 15 h 1.53, 16 h 1.46, 17 h 1.48, 18 h 2.05, 19 h 13.70, 20 h -1.22, 21 h 0.35, 22 h 0.78
h, by light: SW quartile 1 0.60, SW quartile 2 3.17, SW quartile 3 1.44, SW quartile 4 1.27

gpp, model/tower by local hour: 3 h 1.03, 4 h 1.10, 5 h 0.96, 6 h 0.99, 7 h 0.92, 8 h 0.84, 9 h 0.80, 10 h 0.82, 11 h 0.81, 12 h 0.86, 13 h 0.93, 14 h 0.87, 15 h 1.02, 16 h 1.06, 17 h 1.11, 18 h 1.25, 19 h 1.46, 20 h 1.45, 21 h 1.57, 22 h 1.41, 23 h 1.30
gpp, by light: SW quartile 1 1.56, SW quartile 2 1.11, SW quartile 3 0.87, SW quartile 4 0.85

ustar, model/tower by local hour: 1 h 1.05, 2 h 1.10, 3 h 1.25, 4 h 1.14, 5 h 1.14, 6 h 0.97, 7 h 0.95, 8 h 0.88, 9 h 0.94, 10 h 0.94, 11 h 1.03, 12 h 1.03, 13 h 1.03, 14 h 1.03, 15 h 1.04, 16 h 0.93, 17 h 1.01, 18 h 0.95, 19 h 1.00, 20 h 1.06, 21 h 1.04, 22 h 0.93, 23 h 0.80
ustar, by light: SW quartile 1 1.05, SW quartile 2 1.06, SW quartile 3 0.98, SW quartile 4 0.96

## kappa

kappa = 0.848: the tower's respiration 0.77 -> 0.91 umol m-2 s-1; GPP 0.98 -> 1.08 (0.37 -> 0.41 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar (GPP u* >= 0.35 (the fit used {2019: 0.17, 2020: 0.142, 2021: 0.103, 2022: 0.1, 2023: 0.105, 2024: 0.138})): largest linear shift 6.83 sd -- refitted: vcmax25_pft1+2+3 0.5053->0.762, stomatal_g0_pft4 0.09535->0.08995, kappa 0.8478->0.9448
- alternative closure: the fit already used Bowen
- alternative partitioning (the provider's daytime partitioning (GPP_DT, RECO_DT)): largest linear shift 1.45 sd -- refitted: vcmax25_pft1+2+3 0.5053->0.5414, stomatal_g0_pft4 0.09535->0.08447, kappa 0.8478->0.906
