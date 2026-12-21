# Fast calibration: harvard

## Validation

**Passed**: the calibrated cost below the default's, and no target's RMSE more than 10% worse.

| target | default | calibrated | change |
|---|---|---|---|
| lw_up | 2.14 | 2.31 | +8% |
| le | 2.03 | 1.78 | -12% |
| h | 3.39 | 3.39 | +0% |
| gpp | 2.83 | 2.08 | -27% |
| ustar | 0.58 | 0.58 | -1% |

RMSE in units of each target's sigma. Cost: default 17335.8, calibrated 16745.9.

The full record with the slow tier on is the next check: run the calibrated configs (budgets closed; dry-season GPP and LE no worse than the default's).

## Keys

| key | kind | scope | MAP | 68 % | prior centre | prior z | sd ratio | sd ratio alone | note | prior source |
|---|---|---|---|---|---|---|---|---|---|---|
| leaf_angle_mean | trait | plant_type | 25.86 | 19.7-34.36 | 33.9 | -0.90 | 0.94 | 0.76 |  | the PFT file's value, +-10 degrees; spherical leaves average 57.3. The range is  |
| vcmax25 | trait | plant_type | 88.95 | 84.57-93.24 | 73.98 | +0.41 | 0.12 | 0.07 |  | EEO: the coordination of the Rubisco- and light-limited rates at the site's grow |
| vcmax25_pft2 | trait | plant_type | 19.48 | 17.4-22.14 | 58 | -3.06 | 0.42 | 0.29 | beyond 2 prior sd, pushed by gpp: diagnose it (plan §5.1) or relabel it effective | Kattge et al. 2009 (Glob. Change Biol. 15:976) for evergreen coniferous forest,  |
| capacity_low_temp_pft2 | effective | plant_type | 274.1 | 273.4-276 | 277.9 | -1.53 | 0.99 | 0.99 |  | ED2's temperate and conifer Vm_low_temp, 4.71 C (Moorcroft et al. 2001); ED2 giv |
| stomatal_g1 | trait | plant_type | 4.121 | 3.899-4.352 | 1.994 | +1.42 | 0.11 | 0.05 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g1_pft2 | trait | plant_type | 2.023 | 1.55-2.684 | 1.994 | +0.03 | 0.55 | 0.31 |  | EEO: the least-cost optimum at the site's growing-season daytime climate (priors |
| stomatal_g0 | trait | plant_type | 0.0005418 | 0.0002739-0.001385 | 0.01 | -2.79 | 0.98 | 0.92 | beyond 2 prior sd, pushed by le: diagnose it (plan §5.1) or relabel it effective | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| stomatal_g0_pft2 | trait | plant_type | 0.003101 | 0.001324-0.00728 | 0.01 | -1.08 | 0.77 | 0.48 |  | the PFT file's value, a factor e either way: the residual conductance is poorly  |
| drag_coefficient | effective | site | 0.2603 | 0.2114-0.313 | 0.2 | +0.56 | 0.45 | 0.22 |  | ED2's cdrag0, 0.2 (Massman 1997): the drag of leaves in turbulent flow, a factor |
| drag_coefficient_pft2 | effective | site | 0.2962 | 0.2062-0.3924 | 0.2 | +0.87 | 0.80 | 0.61 |  | ED2's cdrag0, 0.2 (Massman 1997): the drag of leaves in turbulent flow, a factor |
| kappa | observation | observation | 0.9366 | 0.8984-0.9756 | 1 | -0.96 | 0.59 | 0.47 |  | the gap between the provider's night-time and daytime partitionings (RECO agains |

sd ratio: the posterior's sd over the prior's; alone: with every other key held at its MAP. A key informed alone but not with the others free trades with them: [fit].groups can join its PFTs' copies.

Fixed at their priors: leaf_angle_mean_pft2 (uninformed: posterior/prior sd ratio 0.92 >= 0.9 (0.80 with the other keys held: they take its part)); wstress_sref_stomata (uninformed: posterior/prior sd ratio 1.00 >= 0.9); wstress_sref_stomata_pft2 (uninformed: posterior/prior sd ratio 1.00 >= 0.9)

## Targets

| target | chi2/n | sigma scale | model/tower | n (cal) |
|---|---|---|---|---|
| lw_up | 1.24 | 2.13 | 1.004 | 1852 |
| le | 0.92 | 1.66 | 0.959 | 2496 |
| h | 1.08 | 3.00 | 1.013 | 857 |
| gpp | 0.97 | 1.84 | 0.994 | 618 |
| ustar | 0.55 | 1.00 | 1.034 | 1032 |

lw_up, model/tower by local hour: 0 h 0.99, 1 h 0.99, 2 h 0.99, 3 h 0.99, 4 h 0.99, 5 h 1.00, 6 h 1.01, 7 h 1.03, 8 h 1.03, 9 h 1.04, 10 h 1.04, 11 h 1.03, 12 h 1.03, 13 h 1.02, 14 h 1.02, 15 h 1.01, 16 h 1.00, 17 h 0.99, 18 h 0.99, 19 h 0.99, 20 h 0.99, 21 h 0.99, 22 h 0.99, 23 h 0.99
lw_up, by light: SW quartile 2 0.99, SW quartile 3 1.01, SW quartile 4 1.03

le, model/tower by local hour: 4 h 1.37, 5 h 0.84, 6 h 0.79, 7 h 0.90, 8 h 0.91, 9 h 0.91, 10 h 0.93, 11 h 0.97, 12 h 0.95, 13 h 0.95, 14 h 0.98, 15 h 1.03, 16 h 1.04, 17 h 1.16, 18 h 1.21, 19 h 1.31
le, by light: SW quartile 1 1.04, SW quartile 2 0.97, SW quartile 3 0.93, SW quartile 4 0.96

h, model/tower by local hour: 4 h 0.37, 5 h 0.59, 6 h 0.08, 7 h 0.54, 8 h 0.65, 9 h 0.79, 10 h 0.93, 11 h 0.99, 12 h 1.02, 13 h 1.08, 14 h 1.18, 15 h 1.41, 16 h 2.14, 17 h -15.04, 18 h -2.16
h, by light: SW quartile 1 -3.79, SW quartile 2 1.12, SW quartile 3 0.95, SW quartile 4 0.91

gpp, model/tower by local hour: 5 h 0.94, 6 h 0.85, 7 h 0.97, 8 h 0.93, 9 h 0.96, 10 h 0.97, 11 h 0.98, 12 h 1.01, 13 h 1.04, 14 h 1.05, 15 h 1.06, 16 h 1.05, 17 h 1.11, 18 h 0.86
gpp, by light: SW quartile 1 0.95, SW quartile 2 0.96, SW quartile 3 1.01, SW quartile 4 1.02

ustar, model/tower by local hour: 4 h 0.79, 5 h 0.80, 6 h 0.82, 7 h 0.88, 8 h 0.96, 9 h 1.00, 10 h 1.08, 11 h 1.12, 12 h 1.09, 13 h 1.08, 14 h 1.09, 15 h 1.06, 16 h 1.10, 17 h 1.12, 18 h 1.23
ustar, by light: SW quartile 1 1.05, SW quartile 2 0.97, SW quartile 3 1.02, SW quartile 4 1.10

## kappa

kappa = 0.937: the tower's respiration 3.14 -> 3.36 umol m-2 s-1; GPP 6.05 -> 6.20 (2.29 -> 2.35 kgC m-2 yr-1), means over the records with GPP and its respiration measured, day and night; GPP gains the scaled respiration by day only.

## Uncertainty

Laplace, from the final gradient matrix -- LOCAL ONLY (the linearity check failed).
- alternative gpp_ustar: the fit did not use the provider's threshold, or GPP's diagnostic finds no plateau
- alternative closure (Bowen (H and LE scaled together) against the fit's attribution shares): largest linear shift 11.49 sd -- refitted: leaf_angle_mean 25.86->23.06, vcmax25 88.95->89.86, vcmax25_pft2 19.48->17.52, capacity_low_temp_pft2 274.1->274.5, stomatal_g1 4.121->4.253, stomatal_g1_pft2 2.023->7.615, stomatal_g0 0.0005418->0.001334, stomatal_g0_pft2 0.003101->0.0003452, drag_coefficient 0.2603->0.2583, drag_coefficient_pft2 0.2962->0.3595, kappa 0.9366->0.9165
- alternative partitioning (the provider's daytime partitioning (GPP_DT, RECO_DT)): largest linear shift 2.05 sd -- refitted: leaf_angle_mean 25.86->26.38, vcmax25 88.95->82.6, vcmax25_pft2 19.48->16.3, capacity_low_temp_pft2 274.1->274.8, stomatal_g1 4.121->4.088, stomatal_g1_pft2 2.023->2.811, stomatal_g0 0.0005418->0.001618, stomatal_g0_pft2 0.003101->0.0009674, drag_coefficient 0.2603->0.2646, drag_coefficient_pft2 0.2962->0.2718, kappa 0.9366->0.9281
