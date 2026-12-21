# Fast calibration: tonzi

## Validation

**Passed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| lw_up | 2.08 | 2.24 | +8% |
| le | 2.24 | 2.01 | -10% |
| h | 1.54 | 1.47 | -5% |
| gpp | 2.59 | 2.13 | -18% |
| ustar | 0.51 | 0.51 | -1% |

RMSE in units of each target's sigma. Cost: default 18459.6, calibrated 18008.2.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | note | prior source |
|---|---|---|---|---|---|---|---|---|---|
| vcmax25 | trait | plant_type | 33.43 | 28.65-39.15 | 113.3 | -1.20 | 0.12 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| vcmax25_pft2 | trait | plant_type | 38.3 | 36.13-40.6 | 113.3 | -1.09 | 0.04 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| stomatal_g1 | trait | plant_type | 1.354 | 1.123-1.67 | 4.45 | -3.28 | 0.63 | beyond 2 prior sd, pushed by le: diagnose it (plan §5.1) or relabel it effective | CLM5 medlynslope for deciduous broadleaf trees (Lin et al. 2015, Nature Climate  |
| stomatal_g1_pft2 | trait | plant_type | 1.976 | 1.582-2.497 | 1.92 | +0.06 | 0.46 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g0 | trait | plant_type | 0.004907 | 0.003793-0.006318 | 0.01 | -0.67 | 0.23 |  | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| stomatal_g0_pft2 | trait | plant_type | 0.009799 | 0.004022-0.02072 | 0.01 | -0.02 | 0.83 |  | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| z0m_ratio | effective | site | 0.141 | 0.1332-0.1489 | 0.13 | +0.27 | 0.19 |  | the base value (ED2 0.13), +-0.04: closed canopies give z0/h of about 0.06-0.15  |
| wstress_sref_stomata | effective | plant_type | 0.5301 | 0.3152-0.9667 | 0.6 | -0.18 | 0.84 |  | the PFT file's value, a factor 2 either way (Sabot et al. 2022 fit 0.5-5 across  |
| kappa | observation | observation | 0.9656 | 0.9209-1.011 | 1 | -0.69 | 0.91 |  | the gap between the provider's night-time and daytime partitionings (RECO agains |

Fixed at their priors: wstress_sref_stomata_pft2 (dead: its gradient column is zero (a key the windows never use))

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| lw_up | 1.08 | 2.18 | 1.022 | 2321 |
| le | 0.84 | 1.87 | 0.941 | 4780 |
| h | 1.15 | 1.52 | 1.044 | 677 |
| gpp | 0.45 | 2.18 | 0.950 | 941 |
| ustar | 0.24 | 1.00 | 0.931 | 1208 |

lw_up, model/tower by local hour: 0 h 1.02, 1 h 1.02, 2 h 1.02, 3 h 1.02, 4 h 1.02, 5 h 1.02, 6 h 1.03, 7 h 1.05, 8 h 1.05, 9 h 1.04, 10 h 1.03, 11 h 1.02, 12 h 1.02, 13 h 1.02, 14 h 1.02, 15 h 1.01, 16 h 1.01, 17 h 1.01, 18 h 1.01, 19 h 1.01, 20 h 1.01, 21 h 1.02, 22 h 1.02, 23 h 1.02
lw_up, by light: SW quartile 2 1.02, SW quartile 3 1.02, SW quartile 4 1.03

le, model/tower by local hour: 5 h -52.31, 6 h 1.41, 7 h 0.80, 8 h 0.65, 9 h 0.71, 10 h 0.77, 11 h 0.84, 12 h 0.90, 13 h 0.96, 14 h 1.09, 15 h 1.39, 16 h 1.59, 17 h 2.10, 18 h 2.10
le, by light: SW quartile 1 1.56, SW quartile 2 0.98, SW quartile 3 0.98, SW quartile 4 0.79

h, model/tower by local hour: 8 h 0.90, 9 h 0.98, 10 h 1.08, 11 h 1.09, 12 h 1.12, 13 h 1.07, 14 h 1.05, 15 h 1.01, 16 h 0.91, 17 h 0.72, 18 h 1.21
h, by light: SW quartile 1 0.94, SW quartile 2 1.00, SW quartile 3 1.05, SW quartile 4 1.08

gpp, model/tower by local hour: 6 h 0.98, 7 h 0.75, 8 h 0.76, 9 h 0.75, 10 h 0.86, 11 h 0.91, 12 h 0.95, 13 h 1.01, 14 h 1.06, 15 h 1.07, 16 h 1.18, 17 h 1.27, 18 h 1.56
gpp, by light: SW quartile 1 1.10, SW quartile 2 0.90, SW quartile 3 0.92, SW quartile 4 0.95

ustar, model/tower by local hour: 5 h 1.08, 6 h 0.80, 7 h 0.83, 8 h 0.81, 9 h 0.90, 10 h 0.95, 11 h 0.96, 12 h 0.99, 13 h 0.96, 14 h 0.96, 15 h 0.95, 16 h 0.91, 17 h 0.91, 18 h 0.99
ustar, by light: SW quartile 1 0.92, SW quartile 2 0.87, SW quartile 3 0.96, SW quartile 4 0.96

## kappa

kappa = 0.966: the tower's respiration 2.88 -> 2.98 umol m-2 s-1; GPP 4.96 -> 5.05 (1.88 -> 1.91 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar: the fit did not use the provider's threshold, or GPP's diagnostic finds no plateau
- alternative closure: the fit scored H and LE as measured ([closure].shares = "none"): no closure factor
- alternative partitioning (the provider's daytime partitioning (GPP_DT, RECO_DT)): largest linear shift 3.69 sd -- refitted: vcmax25 33.43->47.08, vcmax25_pft2 38.3->30.85, stomatal_g1 1.354->0.9033, stomatal_g1_pft2 1.976->2.54, stomatal_g0 0.004907->0.003152, stomatal_g0_pft2 0.009799->0.00986, z0m_ratio 0.141->0.1417, wstress_sref_stomata 0.5301->0.2025, kappa 0.9656->0.9854
