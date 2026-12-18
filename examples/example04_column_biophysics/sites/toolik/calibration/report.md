# Fast calibration: toolik

## Validation

**Passed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| le | 5.91 | 5.63 | -5% |
| h | 1.61 | 1.59 | -2% |
| gpp | 6.63 | 2.82 | -57% |
| ustar | 0.46 | 0.46 | +0% |

RMSE in units of each target's sigma. Cost: default 8388.83, calibrated 3472.76.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | sd ratio alone | note | prior source |
|---|---|---|---|---|---|---|---|---|---|---|
| vcmax25_pft1+2+3 | trait | plant_type | 0.5019 | 0.4704-0.5357 | 1.127 | -1.22 | 0.09 | 0.08 |  | the PFTs' priors combined: PFT 1: Toolik-ecotype Eriophorum vaginatum (Schedlbau |
| stomatal_g0_pft4 | trait | plant_type | 0.09486 | 0.05299-0.0996 | 0.05 | +0.96 | 0.93 | 0.93 | near its upper bound, pushed by gpp | none measured: an effective key, its prior as wide as the range |
| kappa | observation | observation | 0.8549 | 0.8157-0.8961 | 1 | -2.98 | 0.88 | 0.77 |  | the gap between the provider's night-time and daytime partitionings (RECO agains |

sd ratio: the posterior's sd over the prior's; alone: with every other key held at its MAP. A key informed alone but not with the others free trades with them: [fit].groups can join its PFTs' copies.

leaf_angle_mean_pft1+2+3: one factor on PFTs 1, 2, 3 (their base values plus the MAP): PFT 1 63.24 -> 63.24, PFT 2 57.3 -> 57.3, PFT 3 57.3 -> 57.3

vcmax25_pft1+2+3: one factor on PFTs 1, 2, 3 (their base values times the MAP): PFT 1 68.9 -> 34.58, PFT 2 61.7 -> 30.96, PFT 3 78 -> 39.14

Fixed at their priors: leaf_angle_mean_pft1+2+3 (uninformed: posterior/prior sd ratio 0.96 >= 0.9)

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| le | 1.06 | 3.00 | 0.947 | 65 |
| h | 1.06 | 1.84 | 1.486 | 452 |
| gpp | 1.19 | 3.00 | 0.961 | 504 |
| ustar | 0.21 | 1.00 | 1.041 | 767 |

le, model/tower by local hour: too few rows in every hour
le, by light: SW quartile 1 1.01, SW quartile 2 1.17, SW quartile 3 0.87, SW quartile 4 0.85

h, model/tower by local hour: 2 h 1.02, 3 h 1.09, 4 h 0.94, 5 h 0.71, 6 h 3.10, 7 h 1.48, 8 h 1.40, 9 h 1.24, 10 h 1.29, 11 h 1.37, 12 h 1.31, 13 h 1.29, 14 h 1.39, 15 h 1.51, 16 h 1.43, 17 h 1.43, 18 h 2.01, 19 h 12.57, 20 h -0.96, 21 h 0.44, 22 h 0.79
h, by light: SW quartile 1 0.63, SW quartile 2 3.05, SW quartile 3 1.38, SW quartile 4 1.26

gpp, model/tower by local hour: 3 h 1.03, 4 h 1.09, 5 h 0.95, 6 h 0.98, 7 h 0.91, 8 h 0.84, 9 h 0.79, 10 h 0.82, 11 h 0.80, 12 h 0.86, 13 h 0.93, 14 h 0.86, 15 h 1.02, 16 h 1.06, 17 h 1.11, 18 h 1.25, 19 h 1.45, 20 h 1.44, 21 h 1.58, 22 h 1.44, 23 h 1.31
gpp, by light: SW quartile 1 1.57, SW quartile 2 1.10, SW quartile 3 0.87, SW quartile 4 0.84

ustar, model/tower by local hour: 1 h 1.05, 2 h 1.10, 3 h 1.22, 4 h 1.13, 5 h 1.15, 6 h 1.00, 7 h 0.99, 8 h 0.93, 9 h 0.99, 10 h 0.99, 11 h 1.08, 12 h 1.08, 13 h 1.09, 14 h 1.08, 15 h 1.09, 16 h 0.98, 17 h 1.05, 18 h 0.99, 19 h 1.05, 20 h 1.11, 21 h 1.07, 22 h 0.94, 23 h 0.80
ustar, by light: SW quartile 1 1.05, SW quartile 2 1.10, SW quartile 3 1.03, SW quartile 4 1.00

## kappa

kappa = 0.855: the tower's respiration 0.77 -> 0.90 umol m-2 s-1; GPP 0.98 -> 1.08 (0.37 -> 0.41 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar (GPP u* >= 0.35 (the fit used {2019: 0.17, 2020: 0.142, 2021: 0.103, 2022: 0.1, 2023: 0.105, 2024: 0.138})): largest linear shift 6.57 sd -- refitted: vcmax25_pft1+2+3 0.5019->0.743, stomatal_g0_pft4 0.09486->0.08586, kappa 0.8549->0.9501
- alternative closure: the fit already used Bowen
- alternative partitioning (the provider's daytime partitioning (GPP_DT, RECO_DT)): largest linear shift 1.39 sd -- refitted: vcmax25_pft1+2+3 0.5019->0.549, stomatal_g0_pft4 0.09486->0.0936, kappa 0.8549->0.922
