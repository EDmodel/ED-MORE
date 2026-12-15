# Fast calibration: harvard

## Validation

**Failed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| lw_up | 1.57 | 1.81 | +15% |
| le | 2.24 | 1.89 | -15% |
| h | 3.13 | 3.23 | +3% |
| gpp | 2.75 | 2.06 | -25% |
| ustar | 1.14 | 0.63 | -44% |

RMSE in units of each target's sigma. Cost: default 15533.5, calibrated 14527.7.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | note | prior source |
|---|---|---|---|---|---|---|---|---|---|
| leaf_angle_mean | trait | plant_type | 21.24 | 16.52-28.39 | 33.9 | -1.57 | 0.98 |  | the PFT file's value, +-10 degrees; spherical leaves average 57.3. The range is  |
| vcmax25 | trait | plant_type | 89.14 | 84.81-93.37 | 73.98 | +0.41 | 0.12 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| vcmax25_pft2 | trait | plant_type | 20.2 | 18.02-22.95 | 58 | -2.93 | 0.41 | beyond 2 prior sd, pushed by gpp: diagnose it (plan §5.1) or relabel it effective | Kattge et al. 2009 (Glob. Change Biol. 15:976) for evergreen coniferous forest,  |
| capacity_low_temp_pft2 | effective | plant_type | 275.2 | 273.9-278.2 | 277.9 | -0.84 | 0.93 |  | ED2's temperate and conifer Vm_low_temp, 4.71 C (Moorcroft et al. 2001); ED2 giv |
| stomatal_g1 | trait | plant_type | 3.516 | 3.368-3.669 | 1.994 | +1.11 | 0.08 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g1_pft2 | trait | plant_type | 2.345 | 1.872-2.954 | 1.994 | +0.32 | 0.45 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g0 | trait | plant_type | 0.001124 | 0.0004935-0.002983 | 0.01 | -2.01 | 0.90 | beyond 2 prior sd, pushed by le: diagnose it (plan §5.1) or relabel it effective | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| stomatal_g0_pft2 | trait | plant_type | 0.001157 | 0.000475-0.003356 | 0.01 | -1.98 | 0.97 |  | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| z0m_ratio | effective | site | 0.05841 | 0.05487-0.06225 | 0.13 | -2.34 | 0.19 |  | the base value (ED2 0.13), +-0.04: closed canopies give z0/h of about 0.06-0.15  |
| kappa | observation | observation | 0.9348 | 0.8967-0.9737 | 1 | -0.99 | 0.59 |  | the gap between the provider's night-time and daytime partitionings (RECO agains |

Fixed at their priors: leaf_angle_mean_pft2 (uninformed: posterior/prior sd ratio 0.91 >= 0.9); wstress_sref_stomata (uninformed: posterior/prior sd ratio 1.00 >= 0.9); wstress_sref_stomata_pft2 (uninformed: posterior/prior sd ratio 1.00 >= 0.9)

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| lw_up | 1.11 | 1.80 | 1.000 | 1852 |
| le | 0.93 | 1.82 | 0.963 | 2496 |
| h | 1.11 | 3.00 | 1.037 | 857 |
| gpp | 0.97 | 1.84 | 0.989 | 618 |
| ustar | 0.59 | 1.00 | 0.994 | 1032 |

lw_up, model/tower by local hour: 0 h 0.99, 1 h 0.99, 2 h 0.99, 3 h 0.99, 4 h 0.99, 5 h 1.00, 6 h 1.01, 7 h 1.02, 8 h 1.02, 9 h 1.02, 10 h 1.02, 11 h 1.01, 12 h 1.01, 13 h 1.01, 14 h 1.01, 15 h 1.00, 16 h 0.99, 17 h 0.99, 18 h 0.99, 19 h 0.99, 20 h 0.99, 21 h 0.99, 22 h 0.99, 23 h 0.99
lw_up, by light: SW quartile 2 0.99, SW quartile 3 1.00, SW quartile 4 1.02

le, model/tower by local hour: 4 h 1.45, 5 h 0.81, 6 h 0.77, 7 h 0.90, 8 h 0.92, 9 h 0.90, 10 h 0.92, 11 h 0.97, 12 h 0.95, 13 h 0.96, 14 h 0.98, 15 h 1.04, 16 h 1.06, 17 h 1.18, 18 h 1.25, 19 h 1.42
le, by light: SW quartile 1 1.04, SW quartile 2 0.98, SW quartile 3 0.93, SW quartile 4 0.97

h, model/tower by local hour: 4 h 0.40, 5 h 0.63, 6 h 0.11, 7 h 0.60, 8 h 0.70, 9 h 0.84, 10 h 0.98, 11 h 1.02, 12 h 1.04, 13 h 1.10, 14 h 1.19, 15 h 1.40, 16 h 2.05, 17 h -13.06, 18 h -1.72
h, by light: SW quartile 1 -3.38, SW quartile 2 1.14, SW quartile 3 1.00, SW quartile 4 0.93

gpp, model/tower by local hour: 5 h 0.94, 6 h 0.85, 7 h 0.95, 8 h 0.92, 9 h 0.94, 10 h 0.96, 11 h 0.97, 12 h 1.01, 13 h 1.04, 14 h 1.05, 15 h 1.06, 16 h 1.05, 17 h 1.10, 18 h 0.85
gpp, by light: SW quartile 1 0.94, SW quartile 2 0.95, SW quartile 3 1.00, SW quartile 4 1.02

ustar, model/tower by local hour: 4 h 0.74, 5 h 0.71, 6 h 0.74, 7 h 0.82, 8 h 0.93, 9 h 0.97, 10 h 1.07, 11 h 1.10, 12 h 1.06, 13 h 1.05, 14 h 1.07, 15 h 1.03, 16 h 1.05, 17 h 1.05, 18 h 1.20
ustar, by light: SW quartile 1 0.96, SW quartile 2 0.93, SW quartile 3 1.00, SW quartile 4 1.07

## kappa

kappa = 0.935: the tower's respiration 3.14 -> 3.36 umol m-2 s-1; GPP 6.05 -> 6.21 (2.29 -> 2.35 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar: the fit did not use the provider's threshold, or GPP's diagnostic finds no plateau
- alternative closure (Bowen (H and LE scaled together) against the fit's attribution shares): largest linear shift 12.94 sd -- refitted: leaf_angle_mean 21.24->19.87, vcmax25 89.14->89.5, vcmax25_pft2 20.2->18.27, capacity_low_temp_pft2 275.2->274.9, stomatal_g1 3.516->3.399, stomatal_g1_pft2 2.345->9.324, stomatal_g0 0.001124->0.0004371, stomatal_g0_pft2 0.001157->0.003095, z0m_ratio 0.05841->0.05937, kappa 0.9348->0.9046
- alternative partitioning (the provider's daytime partitioning (GPP_DT, RECO_DT)): largest linear shift 2.21 sd -- refitted: leaf_angle_mean 21.24->24.47, vcmax25 89.14->83.11, vcmax25_pft2 20.2->16.64, capacity_low_temp_pft2 275.2->276.4, stomatal_g1 3.516->3.497, stomatal_g1_pft2 2.345->2.9, stomatal_g0 0.001124->0.0007177, stomatal_g0_pft2 0.001157->0.003318, z0m_ratio 0.05841->0.05905, kappa 0.9348->0.9251
