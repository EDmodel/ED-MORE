# Fast calibration: tonzi

## Validation

**Passed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| lw_up | 2.09 | 2.28 | +9% |
| le | 2.16 | 2.01 | -7% |
| h | 1.46 | 1.48 | +2% |
| gpp | 2.76 | 2.13 | -23% |
| ustar | 0.51 | 0.51 | -1% |

RMSE in units of each target's sigma. Cost: default 18314.5, calibrated 17667.1.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | note | prior source |
|---|---|---|---|---|---|---|---|---|---|
| vcmax25 | trait | plant_type | 39.76 | 34.53-45.75 | 113.3 | -1.07 | 0.11 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| vcmax25_pft2 | trait | plant_type | 42.22 | 39.89-44.67 | 113.3 | -1.02 | 0.04 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| stomatal_g1 | trait | plant_type | 1.21 | 1.025-1.461 | 4.45 | -3.65 | 0.61 | beyond 2 prior sd, pushed by le: diagnose it (plan §5.1) or relabel it effective | CLM5 medlynslope for deciduous broadleaf trees (Lin et al. 2015, Nature Climate  |
| stomatal_g1_pft2 | trait | plant_type | 1.88 | 1.548-2.307 | 1.92 | -0.04 | 0.40 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g0 | trait | plant_type | 0.004177 | 0.003237-0.005374 | 0.01 | -0.82 | 0.23 |  | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| stomatal_g0_pft2 | trait | plant_type | 0.007111 | 0.002668-0.01679 | 0.01 | -0.33 | 0.89 |  | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| z0m_ratio | effective | site | 0.14 | 0.1323-0.1478 | 0.13 | +0.25 | 0.19 |  | the base value (ED2 0.13), +-0.04: closed canopies give z0/h of about 0.06-0.15  |
| wstress_sref_stomata | effective | plant_type | 0.9233 | 0.5488-1.566 | 0.6 | +0.60 | 0.73 |  | the PFT file's value, a factor 2 either way (Sabot et al. 2022 fit 0.5-5 across  |
| kappa | observation | observation | 0.934 | 0.8918-0.9772 | 1 | -1.33 | 0.87 |  | the gap between the provider's night-time and daytime partitionings (RECO agains |

Fixed at their priors: wstress_sref_stomata_pft2 (dead: its gradient column is zero (a key the windows never use))

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| lw_up | 1.06 | 2.28 | 1.021 | 2321 |
| le | 0.85 | 1.84 | 0.942 | 4780 |
| h | 1.10 | 1.59 | 1.063 | 677 |
| gpp | 0.55 | 1.99 | 0.961 | 941 |
| ustar | 0.24 | 1.00 | 0.931 | 1208 |

lw_up, model/tower by local hour: 0 h 1.01, 1 h 1.02, 2 h 1.02, 3 h 1.02, 4 h 1.02, 5 h 1.02, 6 h 1.03, 7 h 1.05, 8 h 1.05, 9 h 1.04, 10 h 1.04, 11 h 1.03, 12 h 1.02, 13 h 1.02, 14 h 1.02, 15 h 1.02, 16 h 1.01, 17 h 1.00, 18 h 1.00, 19 h 1.01, 20 h 1.01, 21 h 1.01, 22 h 1.02, 23 h 1.02
lw_up, by light: SW quartile 2 1.01, SW quartile 3 1.02, SW quartile 4 1.03

le, model/tower by local hour: 5 h -48.01, 6 h 1.38, 7 h 0.82, 8 h 0.67, 9 h 0.73, 10 h 0.78, 11 h 0.84, 12 h 0.90, 13 h 0.96, 14 h 1.08, 15 h 1.37, 16 h 1.56, 17 h 2.04, 18 h 1.97
le, by light: SW quartile 1 1.53, SW quartile 2 0.98, SW quartile 3 0.98, SW quartile 4 0.79

h, model/tower by local hour: 8 h 0.93, 9 h 1.02, 10 h 1.11, 11 h 1.12, 12 h 1.15, 13 h 1.09, 14 h 1.06, 15 h 1.01, 16 h 0.88, 17 h 0.64, 18 h 0.90
h, by light: SW quartile 1 0.88, SW quartile 2 1.02, SW quartile 3 1.07, SW quartile 4 1.11

gpp, model/tower by local hour: 6 h 1.04, 7 h 0.80, 8 h 0.81, 9 h 0.79, 10 h 0.88, 11 h 0.91, 12 h 0.95, 13 h 1.00, 14 h 1.05, 15 h 1.07, 16 h 1.19, 17 h 1.28, 18 h 1.52
gpp, by light: SW quartile 1 1.08, SW quartile 2 0.90, SW quartile 3 0.92, SW quartile 4 1.01

ustar, model/tower by local hour: 5 h 1.06, 6 h 0.79, 7 h 0.82, 8 h 0.82, 9 h 0.91, 10 h 0.96, 11 h 0.97, 12 h 0.99, 13 h 0.96, 14 h 0.96, 15 h 0.95, 16 h 0.90, 17 h 0.90, 18 h 0.97
ustar, by light: SW quartile 1 0.91, SW quartile 2 0.87, SW quartile 3 0.96, SW quartile 4 0.96

## kappa

kappa = 0.934: the tower's respiration 2.88 -> 3.08 umol m-2 s-1; GPP 4.96 -> 5.13 (1.88 -> 1.94 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar: the fit did not use the provider's threshold, or GPP's diagnostic finds no plateau
- alternative closure: the fit scored H and LE as measured ([closure].shares = "none"): no closure factor
- alternative partitioning (the provider's daytime partitioning (GPP_DT, RECO_DT)): largest linear shift 4.07 sd -- refitted: vcmax25 39.76->46.08, vcmax25_pft2 42.22->32.78, stomatal_g1 1.21->0.9311, stomatal_g1_pft2 1.88->2.483, stomatal_g0 0.004177->0.002845, stomatal_g0_pft2 0.007111->0.009819, z0m_ratio 0.14->0.1408, wstress_sref_stomata 0.9233->0.3588, kappa 0.934->0.9778
