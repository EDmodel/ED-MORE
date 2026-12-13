# Fast calibration: bci

## Validation

**Failed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| lw_up | 4.17 | 4.05 | -3% |
| le | 1.61 | 1.55 | -4% |
| h | 3.74 | 4.25 | +14% |
| gpp | 2.29 | 1.60 | -30% |
| ustar | 2.16 | 0.75 | -65% |

RMSE in units of each target's sigma. Cost: default 65870.4, calibrated 58481.4.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | note | prior source |
|---|---|---|---|---|---|---|---|---|---|
| leaf_angle_mean | trait | plant_type | 53.12 | 49.06-56.96 | 45 | +0.83 | 0.42 |  | the PFT file's value, +-10 degrees; spherical leaves average 57.3. The range is  |
| vcmax25 | trait | plant_type | 34.83 | 33.9-35.79 | 44.65 | -0.49 | 0.05 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| stomatal_g1 | trait | plant_type | 2.764 | 2.698-2.832 | 2.78 | -0.01 | 0.05 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g0 | trait | plant_type | 0.0002606 | 0.0001715-0.0005046 | 0.01 | -3.87 | 0.99 | beyond 2 prior sd, pushed by le: diagnose it (plan §5.1) or relabel it effective | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| z0m_ratio | effective | site | 0.05169 | 0.05001-0.05346 | 0.13 | -2.71 | 0.10 |  | the base value (ED2 0.13), +-0.04: closed canopies give z0/h of about 0.06-0.15  |
| wstress_sref_stomata | effective | plant_type | 3.14 | 1.639-5.041 | 2 | +0.70 | 0.98 |  | the PFT file's value, a factor 2 either way (Sabot et al. 2022 fit 0.5-5 across  |
| kappa | observation | observation | 0.6945 | 0.6627-0.7263 | 0.65 | +0.44 | 0.31 |  | best-practice plan §3.3: the tower's respiration is about the soil chambers' alo |

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| lw_up | 1.05 | 2.16 | 0.987 | 3792 |
| le | 0.98 | 1.27 | 0.952 | 6691 |
| h | 1.11 | 2.85 | 0.976 | 1782 |
| gpp | 0.95 | 1.21 | 0.998 | 1472 |
| ustar | 0.37 | 1.00 | 1.021 | 1782 |

lw_up, model/tower by local hour: 0 h 0.98, 1 h 0.98, 2 h 0.98, 3 h 0.98, 4 h 0.98, 5 h 0.98, 6 h 0.99, 7 h 1.00, 8 h 1.01, 9 h 1.01, 10 h 1.01, 11 h 1.00, 12 h 1.00, 13 h 0.99, 14 h 0.99, 15 h 0.98, 16 h 0.97, 17 h 0.97, 18 h 0.97, 19 h 0.98, 20 h 0.98, 21 h 0.98, 22 h 0.98, 23 h 0.98
lw_up, by light: SW quartile 2 0.98, SW quartile 3 0.99, SW quartile 4 1.00

le, model/tower by local hour: 6 h 1.97, 7 h 1.08, 8 h 1.03, 9 h 0.90, 10 h 0.88, 11 h 0.89, 12 h 0.89, 13 h 0.92, 14 h 0.97, 15 h 1.02, 16 h 1.13, 17 h 1.22, 18 h 1.12
le, by light: SW quartile 1 1.21, SW quartile 2 1.00, SW quartile 3 0.93, SW quartile 4 0.91

h, model/tower by local hour: 6 h 0.72, 7 h -0.02, 8 h 0.62, 9 h 0.77, 10 h 0.88, 11 h 0.98, 12 h 0.99, 13 h 1.01, 14 h 1.01, 15 h 1.04, 16 h 1.12, 17 h 2.01, 18 h -4.47
h, by light: SW quartile 1 5.19, SW quartile 2 1.01, SW quartile 3 0.96, SW quartile 4 0.92

gpp, model/tower by local hour: 6 h 0.67, 7 h 1.05, 8 h 1.00, 9 h 0.97, 10 h 0.98, 11 h 0.98, 12 h 0.95, 13 h 0.99, 14 h 1.01, 15 h 1.07, 16 h 1.08, 17 h 1.03, 18 h 0.60
gpp, by light: SW quartile 1 0.95, SW quartile 2 0.96, SW quartile 3 0.97, SW quartile 4 1.08

ustar, model/tower by local hour: 6 h 0.88, 7 h 0.87, 8 h 0.92, 9 h 0.97, 10 h 1.05, 11 h 1.08, 12 h 1.07, 13 h 1.07, 14 h 1.05, 15 h 1.04, 16 h 1.03, 17 h 1.03, 18 h 1.05
ustar, by light: SW quartile 1 1.01, SW quartile 2 1.03, SW quartile 3 1.02, SW quartile 4 1.01

## kappa

kappa = 0.694: the tower's respiration 3.28 -> 4.72 umol m-2 s-1; GPP 7.54 -> 8.40 (2.86 -> 3.18 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar (GPP u* >= 0.325 (the fit used 0.4)): largest linear shift 0.67 sd
- alternative closure (Bowen (H and LE scaled together) against the fit's attribution shares): largest linear shift 23.69 sd -- refitted: leaf_angle_mean 53.12->49.28, vcmax25 34.83->30.13, stomatal_g1 2.764->4.967, stomatal_g0 0.0002606->0.0001708, z0m_ratio 0.05169->0.04981, wstress_sref_stomata 3.14->6.217, kappa 0.6945->0.7076
- alternative partitioning: the site TOML declares no daytime partitioning (GPP_DT, RECO_DT)
