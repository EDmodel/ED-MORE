# Fast calibration: bci

## Validation

**Failed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| lw_up | 4.10 | 3.94 | -4% |
| le | 1.62 | 1.57 | -3% |
| h | 3.83 | 4.26 | +11% |
| gpp | 2.31 | 1.63 | -29% |
| ustar | 2.16 | 0.74 | -66% |

RMSE in units of each target's sigma. Cost: default 65695.6, calibrated 57007.3.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | note | prior source |
|---|---|---|---|---|---|---|---|---|---|
| leaf_angle_mean | trait | plant_type | 47.19 | 42.99-51.33 | 45 | +0.22 | 0.42 |  | the PFT file's value, +-10 degrees; spherical leaves average 57.3. The range is  |
| vcmax25 | trait | plant_type | 35.44 | 34.47-36.43 | 44.65 | -0.46 | 0.05 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| stomatal_g1 | trait | plant_type | 2.879 | 2.809-2.95 | 2.78 | +0.07 | 0.05 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g0 | trait | plant_type | 0.00031 | 0.0001913-0.0006463 | 0.01 | -3.57 | 0.98 | beyond 2 prior sd, pushed by le: diagnose it (plan §5.1) or relabel it effective | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| z0m_ratio | effective | site | 0.05018 | 0.04849-0.05196 | 0.13 | -2.80 | 0.11 |  | the base value (ED2 0.13), +-0.04: closed canopies give z0/h of about 0.06-0.15  |
| wstress_sref_stomata | effective | plant_type | 3.188 | 1.672-5.092 | 2 | +0.73 | 0.98 |  | the PFT file's value, a factor 2 either way (Sabot et al. 2022 fit 0.5-5 across  |
| kappa | observation | observation | 0.68 | 0.6493-0.7111 | 0.65 | +0.30 | 0.30 |  | best-practice plan §3.3: the tower's respiration is about the soil chambers' alo |

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| lw_up | 1.00 | 2.04 | 0.987 | 3792 |
| le | 0.98 | 1.28 | 0.959 | 6691 |
| h | 1.11 | 2.96 | 0.949 | 1782 |
| gpp | 0.95 | 1.22 | 1.005 | 1472 |
| ustar | 0.35 | 1.00 | 1.007 | 1782 |

lw_up, model/tower by local hour: 0 h 0.98, 1 h 0.98, 2 h 0.98, 3 h 0.98, 4 h 0.98, 5 h 0.98, 6 h 0.99, 7 h 1.00, 8 h 1.01, 9 h 1.01, 10 h 1.01, 11 h 1.00, 12 h 1.00, 13 h 0.99, 14 h 0.99, 15 h 0.98, 16 h 0.97, 17 h 0.97, 18 h 0.97, 19 h 0.98, 20 h 0.98, 21 h 0.98, 22 h 0.98, 23 h 0.98
lw_up, by light: SW quartile 2 0.98, SW quartile 3 0.99, SW quartile 4 1.00

le, model/tower by local hour: 6 h 1.85, 7 h 1.06, 8 h 1.02, 9 h 0.89, 10 h 0.88, 11 h 0.88, 12 h 0.89, 13 h 0.92, 14 h 0.98, 15 h 1.04, 16 h 1.17, 17 h 1.25, 18 h 1.12
le, by light: SW quartile 1 1.22, SW quartile 2 1.01, SW quartile 3 0.94, SW quartile 4 0.92

h, model/tower by local hour: 6 h 0.66, 7 h 0.03, 8 h 0.60, 9 h 0.74, 10 h 0.84, 11 h 0.94, 12 h 0.96, 13 h 0.98, 14 h 0.98, 15 h 1.01, 16 h 1.12, 17 h 2.08, 18 h -4.88
h, by light: SW quartile 1 5.57, SW quartile 2 0.99, SW quartile 3 0.93, SW quartile 4 0.89

gpp, model/tower by local hour: 6 h 0.66, 7 h 1.06, 8 h 1.01, 9 h 0.98, 10 h 0.99, 11 h 0.98, 12 h 0.96, 13 h 0.99, 14 h 1.02, 15 h 1.08, 16 h 1.09, 17 h 1.03, 18 h 0.59
gpp, by light: SW quartile 1 0.95, SW quartile 2 0.97, SW quartile 3 0.98, SW quartile 4 1.08

ustar, model/tower by local hour: 6 h 0.88, 7 h 0.86, 8 h 0.91, 9 h 0.96, 10 h 1.03, 11 h 1.06, 12 h 1.05, 13 h 1.05, 14 h 1.03, 15 h 1.03, 16 h 1.02, 17 h 1.02, 18 h 1.04
ustar, by light: SW quartile 1 1.01, SW quartile 2 1.02, SW quartile 3 1.01, SW quartile 4 1.00

## kappa

kappa = 0.680: the tower's respiration 3.28 -> 4.82 umol m-2 s-1; GPP 7.54 -> 8.46 (2.86 -> 3.21 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar (GPP u* >= 0.325 (the fit used 0.4)): largest linear shift 0.68 sd
- alternative closure (Bowen (H and LE scaled together) against the fit's attribution shares): largest linear shift 22.49 sd -- refitted: leaf_angle_mean 47.19->45.1, vcmax25 35.44->30.25, stomatal_g1 2.879->4.659, stomatal_g0 0.00031->0.001227, z0m_ratio 0.05018->0.0471, wstress_sref_stomata 3.188->4.665, kappa 0.68->0.6933
- alternative partitioning: the site TOML declares no daytime partitioning (GPP_DT, RECO_DT)
