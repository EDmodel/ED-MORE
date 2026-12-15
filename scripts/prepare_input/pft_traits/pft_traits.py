#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""PFT traits that follow a fitted relation, for an ED-MORE PFT file (scripts/prepare_input/pft_traits/README.md).

ED-MORE reads every PFT value from the PFT file and holds no rule that derives one trait from another.
This tool computes the traits that published fits give from other traits, so a PFT file can be
written from them:
  * the sapwood specific conductivity wood_kmax [kg/m/s/MPa] from wood density
    (Xu et al. 2016, New Phytol 212:80; docs/science/plant_hydraulics.md eq. (11));
  * the mortality hazard's mort_gamma [1/yr], mort_alpha [1/yr] and mort_beta [yr/cm] from wood
    density (Camac et al. 2018, PNAS: param = param_0 (rho / rho_ref)^exp);
  * the light-plasticity slopes kplastic_vcmax, kplastic_rd, kplastic_sla [1/(m2/m2)] from Vcmax25,
    and kplastic_leaf_turnover from the top-of-canopy leaf turnover rate (ED2's
    trait_plasticity_scheme 2, Lloyd et al. 2010; docs/science/plant_traits.md eqs. (3)-(4));
  * the interception of rain and snow per unit leaf and wood area, leaf_intercept_k and
    wood_intercept_k [1/(m2/m2)], from the leaves' and the wood's inclination and clumping: the area
    the precipitation, falling vertically, meets (docs/science/vegetation_energy_dynamics.md,
    "The canopy's surface water").

The input is a PFT file's [pft] wood_density, vcmax25, leaf_turnover_rate_toc and leaf and wood
angles and clumping, or the same values on the command line. The output is the TOML lines to put in
the PFT file's [pft] and [hydraulics] blocks, for each group of traits whose inputs are given.

Usage:
    python pft_traits.py --pft-file ed_config_pft.toml
    python pft_traits.py --wood-density 0.40 0.60 0.85 --vcmax25 60 45 40 --leaf-turnover 1.0 0.5 0.33
    python pft_traits.py --leaf-angle 45 20 --leaf-clumping 0.8 --wood-angle 75 20 --wood-clumping 0.5

Dependencies: none beyond the standard library (tomli on Python < 3.11).
"""
import argparse
import math
import sys

try:
    import tomllib
except ImportError:                     # Python < 3.11
    import tomli as tomllib

# ---- Xu et al. (2016): ln Ks = a + b rho, lognormal over 72 neotropical dry-forest species. The
#      mean is exp(a + b rho + s2/2); rho outside the fitted range takes the nearest edge. --------
KMAX_LN_A, KMAX_LN_B, KMAX_LN_VAR = 2.348, -2.455, 0.6186
KMAX_RHO_MIN, KMAX_RHO_MAX = 0.35, 0.95
# ---- Camac et al. (2018): param = param_0 (rho / rho_ref)^exp, fitted at Barro Colorado Island. --
CAMAC = dict(rho_ref=0.6, gamma_0=0.0094, gamma_exp=-1.8392, alpha_0=0.05, alpha_exp=-1.1493,
             beta_0=18.72, beta_exp=0.2792)
# ---- Lloyd et al. (2010) via ED2: the Vcmax slope is -exp(-2.788 + 0.01439 Vcmax25), Rd follows
#      Vcmax, SLA rises by 1.18/1.10 of it; the leaf-turnover slope is minus ED2's lifespan slope,
#      0.062 ln(12/rate) - 0.2126, capped at 0 so slow-turnover PFTs keep one rate. ---------------
PLASTIC_LN_A, PLASTIC_LN_B, PLASTIC_LN_CLAMP = -2.788, 0.01439, 30.0
SLA_TO_VCMAX = 1.18 / 1.10
TURNOVER_A, TURNOVER_B = 0.062, 0.2126
# ---- The inclination classes of the model's two-stream (src/share/functions/ed_optics_lib.f90):
#      SCOPE's 13 classes, 10 degrees wide to 80 and 2 degrees wide to 90, each class's share of
#      the area a Beta distribution's, summed over midpoint panels. ---------------------------------
ANGLE_CLASS_DEG = (5.0, 15.0, 25.0, 35.0, 45.0, 55.0, 65.0, 75.0, 81.0, 83.0, 85.0, 87.0, 89.0)
ANGLE_BOUND_DEG = (10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 82.0, 84.0, 86.0, 88.0, 90.0)
ANGLE_PANELS = 64


def wood_kmax(rho):
    """Sapwood specific conductivity [kg/m/s/MPa] of wood density rho [g/cm3] (Xu et al. 2016)."""
    r = min(max(rho, KMAX_RHO_MIN), KMAX_RHO_MAX)
    return math.exp(KMAX_LN_A + KMAX_LN_B * r + 0.5 * KMAX_LN_VAR)


def mortality(rho, c=CAMAC):
    """The Camac hazard's (mort_gamma, mort_alpha, mort_beta) at wood density rho [g/cm3]."""
    x = rho / c["rho_ref"]
    return (c["gamma_0"] * x ** c["gamma_exp"], c["alpha_0"] * x ** c["alpha_exp"],
            c["beta_0"] * x ** c["beta_exp"])


def plasticity(vcmax25, turnover_toc):
    """The light-plasticity slopes (vcmax, rd, sla, leaf_turnover) [1/(m2/m2)]."""
    lnexp = max(-PLASTIC_LN_CLAMP, min(PLASTIC_LN_CLAMP, PLASTIC_LN_A + PLASTIC_LN_B * vcmax25))
    k_vcmax = -math.exp(lnexp)
    k_turnover = min(0.0, TURNOVER_A * math.log(12.0 / turnover_toc) - TURNOVER_B)
    return k_vcmax, k_vcmax, -k_vcmax * SLA_TO_VCMAX, k_turnover


def angle_beta(mean_deg, std_deg):
    """The Beta shape (p, q) of an inclination distribution on theta/90, from its mean and standard
    deviation [deg] by moments (Goel & Strebel 1984), as the model's moments_to_beta_params: the mean
    held inside (0, 1) and the variance below the largest a Beta allows."""
    mt = min(max(mean_deg / 90.0, 1.0e-3), 1.0 - 1.0e-3)
    vt = (std_deg / 90.0) ** 2
    vt = max(min(vt, mt * (1.0 - mt) * (1.0 - 1.0e-6)), 1.0e-6)
    kappa = mt * (1.0 - mt) / vt - 1.0
    return mt * kappa, (1.0 - mt) * kappa


def _beta_log_density(t, p, q):
    """The log of the unnormalized Beta density, t kept off 0 and 1."""
    tt = min(max(t, 1.0e-9), 1.0 - 1.0e-9)
    return (p - 1.0) * math.log(tt) + (q - 1.0) * math.log(1.0 - tt)


def angle_shares(p, q):
    """Each inclination class's share of the area for Beta shape (p, q), as the model's beta_lidf:
    a midpoint rule relative to the density's largest value, the end panel taken exactly where a
    shape below 1 makes the density infinite (steep wood: q < 1)."""
    last = len(ANGLE_BOUND_DEG) - 1
    log_max, lo = -math.inf, 0.0
    for bound in ANGLE_BOUND_DEG:
        width = (bound / 90.0 - lo) / ANGLE_PANELS
        for j in range(ANGLE_PANELS):
            log_max = max(log_max, _beta_log_density(lo + (j + 0.5) * width, p, q))
        lo = bound / 90.0
    shares, lo = [], 0.0
    for k, bound in enumerate(ANGLE_BOUND_DEG):
        width = (bound / 90.0 - lo) / ANGLE_PANELS
        acc = 0.0
        for j in range(ANGLE_PANELS):
            if k == 0 and j == 0 and p < 1.0:
                acc += math.exp((q - 1.0) * math.log(1.0 - 0.5 * width) + p * math.log(width) - math.log(p) - log_max)
            elif k == last and j == ANGLE_PANELS - 1 and q < 1.0:
                acc += math.exp((p - 1.0) * math.log(1.0 - 0.5 * width) + q * math.log(width) - math.log(q) - log_max)
            else:
                acc += math.exp(_beta_log_density(lo + (j + 0.5) * width, p, q) - log_max) * width
        shares.append(acc)
        lo = bound / 90.0
    total = sum(shares)
    return [s / total for s in shares]


def intercept_k(angle_mean, angle_std, clumping):
    """The interception of rain and snow per unit leaf or wood area [1/(m2/m2)]: falling vertically,
    precipitation meets the area's projection on the ground, G(1), the mean cosine of its
    inclination over the model's angle classes (the two-stream's G(mu) of a sun overhead), times its
    clumping. Spherical leaves at random (57.3 +- 21.6 deg, clumping 1) give 0.50 (0.501 on the classes),
    CLM5's value."""
    shares = angle_shares(*angle_beta(angle_mean, angle_std))
    projection = sum(s * math.cos(math.radians(a)) for s, a in zip(shares, ANGLE_CLASS_DEG))
    return clumping * projection


#: The keys this script derives that calibrate_fast derives again when a trial sets one of their
#: inputs, so a fitted leaf angle carries its interception: (key, its inputs, the law, one PFT's
#: inputs to its value). The other traits here are not listed: a PFT file may carry its own values
#: for them (example 05's plasticity slopes, Barro Colorado's mortality).
DERIVED = (
    ("pft.leaf_intercept_k", ("pft.leaf_angle_mean", "pft.leaf_angle_std", "pft.leaf_clumping"), intercept_k),
    ("pft.wood_intercept_k", ("pft.wood_angle_mean", "pft.wood_angle_std", "pft.wood_clumping"), intercept_k),
)


def derive_changed(changed, value):
    """The DERIVED keys whose inputs a caller changed, {(key, pft): value}: `changed` holds the
    (key, pft) pairs it set, `value(key, pft)` gives an input's value on a PFT (pft 1-based)."""
    out = {}
    for key, inputs, law in DERIVED:
        for pft in sorted({pf for k, pf in changed if k in inputs}):
            out[(key, pft)] = law(*(value(k, pft) for k in inputs))
    return out


def toml_array(values):
    return "[" + ", ".join(repr(float(v)) for v in values) + "]"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--pft-file", help="an ED-MORE PFT file; its [pft] block supplies the inputs")
    ap.add_argument("--wood-density", type=float, nargs="+", help="[g/cm3] one per PFT")
    ap.add_argument("--vcmax25", type=float, nargs="+", help="[umol/m2/s] one per PFT")
    ap.add_argument("--leaf-turnover", type=float, nargs="+", help="[1/yr] top-of-canopy, one per PFT")
    for tissue in ("leaf", "wood"):
        ap.add_argument(f"--{tissue}-angle", type=float, nargs="+", metavar="DEG",
                        help=f"[deg] the {tissue} inclination's mean and standard deviation, a pair per PFT")
        ap.add_argument(f"--{tissue}-clumping", type=float, nargs="+", help="[-] one per PFT")
    args = ap.parse_args(argv)

    rho, vcmax, turnover = args.wood_density, args.vcmax25, args.leaf_turnover
    angles = {t: (getattr(args, f"{t}_angle")[0::2], getattr(args, f"{t}_angle")[1::2])
              if getattr(args, f"{t}_angle") else None for t in ("leaf", "wood")}
    clumping = {t: getattr(args, f"{t}_clumping") for t in ("leaf", "wood")}
    if args.pft_file:
        with open(args.pft_file, "rb") as fh:
            pft = tomllib.load(fh)["pft"]
        rho = rho or pft.get("wood_density")
        vcmax = vcmax or pft.get("vcmax25")
        turnover = turnover or pft.get("leaf_turnover_rate_toc")
        for t in ("leaf", "wood"):
            if angles[t] is None and f"{t}_angle_mean" in pft:
                angles[t] = (pft[f"{t}_angle_mean"], pft[f"{t}_angle_std"])
            clumping[t] = clumping[t] or pft.get(f"{t}_clumping")
    fits = bool(rho and vcmax and turnover)
    tissues = [t for t in ("leaf", "wood") if angles[t] and clumping[t]]
    if not (fits or tissues):
        ap.error("give --pft-file, or --wood-density, --vcmax25 and --leaf-turnover, or a tissue's "
                 "--*-angle and --*-clumping")
    if fits and not len(rho) == len(vcmax) == len(turnover):
        ap.error("every input needs one value per PFT")
    for t in tissues:
        if not len(angles[t][0]) == len(angles[t][1]) == len(clumping[t]):
            ap.error(f"--{t}-angle needs a mean and a standard deviation per PFT, --{t}-clumping one value")

    src = f"--pft-file {args.pft_file}" if args.pft_file else "the command line"
    print(f"# scripts/prepare_input/pft_traits/pft_traits.py, from {src}")
    print("# [pft]")
    if fits:
        hazards = [mortality(r) for r in rho]
        slopes = [plasticity(v, t) for v, t in zip(vcmax, turnover)]
        for name, k in (("mort_gamma", 0), ("mort_alpha", 1), ("mort_beta", 2)):
            print(f"{name} = {toml_array(h[k] for h in hazards)}")
        for name, k in (("kplastic_vcmax", 0), ("kplastic_rd", 1), ("kplastic_sla", 2),
                        ("kplastic_leaf_turnover", 3)):
            print(f"{name} = {toml_array(s[k] for s in slopes)}")
    for t in tissues:
        mean, std = angles[t]
        print(f"{t}_intercept_k = {toml_array(intercept_k(m, s, c) for m, s, c in zip(mean, std, clumping[t]))}")
    if fits:
        print("# [hydraulics]")
        print(f"wood_kmax = {toml_array(wood_kmax(r) for r in rho)}")


if __name__ == "__main__":
    sys.exit(main())
