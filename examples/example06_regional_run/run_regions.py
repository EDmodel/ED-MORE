#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""ED-MORE example 06 -- the regional run: example 05's Palo Verde regrowth, 150 years from bare ground, in every cell
of make_cell_mask.py's mask, as region runs.

Steps:
  1. output/pft_parameters.toml: example 05's Palo Verde PFTs (palo_verde/pft_parameters.toml) without their chave_e,
     which each polygon takes from the E map, and with a bare-ground start of 3 recruits per m2 of each PFT at
     min_recruit_height (nbg_init_density), the start example 05's census file gives Palo Verde
  2. the regions: the mask's cells split into --regions boxes (halving the longer side, again and again), each with
     a share of the summed cost in proportion to its node's speed (its threads, or --share): equal counts, or, with
     --cost, sums of each cell's cost in a CSV of lat, lon and cost (cell_cost.csv: a wet cell grows a stand of many
     more cohorts and costs up to fourteen times a dry one). A region's threads share its polygons' patches, so its
     run takes about its summed cost over its speed. Where the speeds differ, every order of the regions in the
     halving is tried and the one whose slowest region comes nearest the balance is kept. Each box gets
     output/<region>/config.toml, from example 05's ed_config_regrowth.toml with the box, the ED_ERA5land archive,
     the [maps] files and this example's output
  3. each region runs `edmore config.toml` on --threads threads: here, one after another, or through --submit.
     A region steps its polygons on OpenMP worker threads, whose stack (OMP_STACKSIZE, 4 MB by default with ifx)
     must hold a grown stand's automatic arrays, so each run sets OMP_STACKSIZE (--stack, default 512M; the
     stack-ceiling note in CMakeLists.txt). 4 MB overflows after a few decades of regrowth.

Usage:
  python make_cell_mask.py                                     # output/cell_mask.nc
  python run_regions.py --regions 2 --threads 128 --cost cell_cost.csv --submit "sbatch --exclusive"
  python run_regions.py --regions 1 --years 1 --threads 8      # a quick check, here
  python run_regions.py --regions 2 --threads 128 40 --submit "sbatch"   # nodes of 128 and 40 cores: 3.2 times the cost on the first
  python run_regions.py --regions 3 --threads 40 40 128 --share 1 1 2.7 --cost cell_cost.csv \
      --submit "sbatch -p small --exclusive" "sbatch -p small --exclusive" "sbatch -p big --exclusive"
                                                               # two nodes of 40 cores, and one whose 128 threads, two to a
                                                               # core, measured 2.7 times as fast

Needs numpy, netCDF4, a built edmore (--edmore, or EDMORE_MAIN; default ../../build-dev/edmore, the dev
preset's build) and the data paths (--era5-archive, --soil-maps, --chave-e-map, or ERA5LAND_ARCHIVE, ED_SOIL_MAPS
and CHAVE_E_MAP).
"""
import argparse
import itertools
import os
import re
import shlex
import subprocess

import numpy as np
import netCDF4 as nc

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PV = os.path.join(ROOT, "examples", "example05_forest_regeneration", "palo_verde")
OUT = os.path.join(HERE, "output")
MASK = os.path.join(OUT, "cell_mask.nc")
RAIN = os.path.join(HERE, "cell_rain.csv")   # lat, lon, rain_mm: each cell's mean annual rainfall (summarize_regions.py)
#--- A cell's cost against its rainfall (rain_cost), fitted to cell_cost.csv.
RAIN_COST_HALF = 1850.0    # [mm/yr] the rainfall of half the wettest cell's cost
RAIN_COST_POWER = 2.5      # [-] how sharply the cost rises around it
MAX_ORDERS = 5000          # [-] the most orders of the regions split_balanced tries
START_YEAR = 1871
DIAMETER_EDGES = "[0.0, 1.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1000.0]"     # [cm] the mean_nplant_size_py classes
#----- Keys the region's cells provide (the archive: location and forcing; the maps: soil, deep temperature and,
#      through each polygon's config, Chave's E), which a region config refuses. -----------------------------------
FROM_CELLS = [("site", "latitude"), ("site", "longitude"), ("site", "elevation"),
              ("forcing", "path"), ("forcing", "grid_index"), ("forcing", "grid_match"),
              ("init", "soil_theta"), ("soil", "deep_temp"), ("soil", "deep_depth")] + \
             [("soil", k) for k in ("depth", "layer_bottoms", "retention", "theta_sat", "theta_res", "ksat",
                                           "curve_par_a", "curve_par_n", "solid_conductivity", "dry_conductivity",
                                           "dry_heat_capacity")]


def del_key(text, section, key):
    out, sec = [], None
    for ln in text.split("\n"):
        m = re.match(r"^\s*\[([^\]]+)\]\s*$", ln)
        if m:
            sec = m.group(1).strip()
        elif sec == section and re.match(rf"^\s*{re.escape(key)}\s*=", ln):
            continue
        out.append(ln)
    return "\n".join(out)


def set_key(text, section, key, value):
    """Set `key = value` in [section]: in place, or appended to the section, or in a new section at the end."""
    out, sec, done = [], None, False
    for ln in text.split("\n"):
        m = re.match(r"^\s*\[([^\]]+)\]\s*$", ln)
        if m:
            if sec == section and not done:
                out.append(f"{key} = {value}")
                done = True
            sec = m.group(1).strip()
        elif sec == section and re.match(rf"^\s*{re.escape(key)}\s*=", ln):
            out.append(f"{key} = {value}")
            done = True
            continue
        out.append(ln)
    if not done:
        out += ([f"{key} = {value}"] if sec == section else ["", f"[{section}]", f"{key} = {value}"])
    return "\n".join(out)


def make_pft():
    text = open(os.path.join(PV, "pft_parameters.toml")).read()
    text = del_key(text, "allometry", "chave_e")
    n = len(re.search(r"^wood_density\s*=\s*\[([^\]]*)\]", text, re.M).group(1).split(","))
    text = set_key(text, "pft", "nbg_init_density", "[" + ", ".join(["3.0"] * n) + "]")
    path = os.path.join(OUT, "pft_parameters.toml")
    open(path, "w").write(text)
    return path


def mask_cells():
    """The mask's cells: (lat, lon) of each, in the file's order."""
    f = nc.Dataset(MASK)
    f.set_auto_mask(False)
    i, j = np.nonzero(f["mask"][:] > 0)
    return np.asarray(f["lat"][:])[i], np.asarray(f["lon"][:])[j]


def rain_cost(rain_mm):
    """A cell's relative cost from its mean annual rainfall [mm]: a wetter cell grows a taller, denser stand of more
    cohorts, up to a closed forest's. The curve is fitted to each cell's cost in an earlier run of this example
    (cell_cost.csv; r2 = 0.77 on the logarithms): half the wettest cell's cost at RAIN_COST_HALF, 9.5 times as
    much at 3000 mm as at 700 mm."""
    wet = np.asarray(rain_mm, dtype=float) ** RAIN_COST_POWER
    return wet / (wet + RAIN_COST_HALF ** RAIN_COST_POWER)


def cell_costs(lat, lon, path):
    """Each cell's cost: "rain" estimates it from the cell's rainfall (cell_rain.csv, rain_cost); a CSV of lat, lon
    and cost gives it, as cell_cost.csv does from an earlier run. A cell the file lacks costs the median. Without
    either, 1 each."""
    if not path:
        return np.ones(lat.size)
    if path == "rain":
        tab = np.genfromtxt(RAIN, delimiter=",", names=True)
        tab = {"lat": tab["lat"], "lon": tab["lon"], "cost": rain_cost(tab["rain_mm"])}
        path = RAIN
    else:
        tab = np.genfromtxt(path, delimiter=",", names=True)
    known = {(round(a, 2), round(o, 2)): c for a, o, c in zip(tab["lat"], tab["lon"], tab["cost"])}
    cost = np.array([known.get((round(a, 2), round(o, 2)), np.nan) for a, o in zip(lat, lon)])
    print(f"cost: {int(np.isfinite(cost).sum())} of {cost.size} cells in {path}; the rest take the median")
    return np.where(np.isfinite(cost), cost, np.nanmedian(cost))


def per_region(values, n_regions, option):
    """An option's value for each region: one value is every region's; a list gives one per region."""
    if len(values) == 1:
        return [values[0]] * n_regions
    if len(values) != n_regions:
        raise SystemExit(f"ERROR: {option} gives {len(values)} values for {n_regions} regions: give one, or one per region")
    return list(values)


def region_threads(threads, n_regions):
    """The threads of each region."""
    return per_region(threads, n_regions, "--threads")


def split(lat, lon, cost, idx, weights):
    """Split the cells idx into one group per weight, each with a share of the cost in proportion to its weight (equal
    weights: about equal cost): halve along the longer side, where the cost's running sum reaches the first half's
    share of the weights, so the groups are disjoint boxes."""
    k = len(weights)
    if k == 1:
        return [idx]
    k1 = k // 2
    x = lat[idx] if np.ptp(lat[idx]) >= np.ptp(lon[idx]) else lon[idx]
    order = np.argsort(x, kind="stable")
    idx, xs = idx[order], x[order]
    running = np.cumsum(cost[idx])
    #----- Cut between two different coordinates, as near the wanted share as the grid allows. ----------------------!
    cuts = np.nonzero(np.diff(xs) > 1e-6)[0] + 1
    num, den = (k1, k) if len(set(weights)) == 1 else (sum(weights[:k1]), sum(weights))   # the first half's share of the weights
    cut = int(cuts[np.argmin(abs(running[cuts - 1] - running[-1] * num / den))])
    return split(lat, lon, cost, idx[:cut], weights[:k1]) + split(lat, lon, cost, idx[cut:], weights[k1:])


def orders(weights):
    """Each order of the regions that puts a different weight somewhere (regions of equal weight are interchangeable),
    as the regions' positions in `weights`."""
    def walk(left, done):
        if not left:
            yield done
            return
        seen = set()
        for i in left:
            if weights[i] not in seen:
                seen.add(weights[i])
                yield from walk([j for j in left if j != i], done + [i])
    return walk(list(range(len(weights))), [])


def split_balanced(lat, lon, cost, weights):
    """The cells split into one box per region, in the order of the regions (orders, the first MAX_ORDERS) whose
    slowest region takes the least time. A region takes about its summed cost over its weight (its node's speed): its
    threads share its polygons' patches. Where the weights differ, the halving's cuts fall elsewhere for each order,
    and an order can leave a slow region of a whole extra row of cells. Returns the order and the boxes in it."""
    best = None
    for order in itertools.islice(orders(weights), MAX_ORDERS):
        w = [weights[i] for i in order]
        groups = split(lat, lon, cost, np.arange(lat.size), w)
        slowest = max(cost[g].sum() / wi for g, wi in zip(groups, w))
        if best is None or slowest < best[0]:
            best = (slowest, order, groups)
    return best[1], best[2]


def make_regions(threads, years, pft, archive, maps, chave_e, cost_file, shares=None):
    """The regions' configs, one per entry of `threads` (each region's thread count). A region's share of the cost
    follows `shares`, or its threads without them. The regions are numbered in split_balanced's order; each config
    carries the position of its entry in `threads` (its node), for the batch command of the same position."""
    lat, lon = mask_cells()
    cost = cell_costs(lat, lon, cost_file)
    weights = list(shares) if shares else list(threads)
    order, groups = split_balanced(lat, lon, cost, weights)
    balance = cost.sum() / sum(weights)                    # each region's time were the cost split exactly
    base = open(os.path.join(PV, "ed_config_regrowth.toml")).read()
    for sec, key in FROM_CELLS:
        base = del_key(base, sec, key)
    configs = []
    for r, (slot, g) in enumerate(zip(order, groups)):
        name = f"region{r + 1:02d}"
        rdir = os.path.join(OUT, name)
        os.makedirs(rdir, exist_ok=True)
        half = 0.05                                          # [deg] half a cell: the box edges fall between cells
        box = [lat[g].max() + half, lon[g].min() - half, lat[g].min() - half, lon[g].max() + half]
        text = base
        for sec, key, val in [
                ("run", "mode", '"region"'), ("run", "n_threads", str(threads[slot])),
                ("run", "end_time", f'"{START_YEAR + years}-06-01"'),
                ("init", "init_mode", "0"), ("init", "pft_config", f'"{pft}"'),
                ("output", "state_file_dir", f'"{rdir}"'), ("output", "state_file_prefix", f'"{name}"'),
                ("output", "state_write", "true"), ("output", "state_interval", f'"{min(25, years)} years"'),
                ("output", "dir", f'"{rdir}"'), ("output", "prefix", f'"{name}"'),
                ("output", "io_config", f'"{os.path.join(HERE, "ed_config_io_region.toml")}"'),
                ("output", "diameter_class_edges", DIAMETER_EDGES),
                ("output.annual", "enabled", "false"),
                ("forcing", "format", '"ERA5land"'), ("forcing", "data_path", f'"{archive}"'),
                ("forcing", "co2_file", f'"{os.path.join(ROOT, "data", "co2", "co2_cmip7_global_annual_1000-2022.txt")}"'),
                ("region", "box_nwse", "[" + ", ".join(f"{x:.2f}" for x in box) + "]"),
                ("region", "cell_mask", f'"{MASK}"'), ("region", "cell_mask_var", '"mask"'),
                ("region", "land_fraction_min", "0.0"),
                ("maps", "soil_depth_map", f'"{maps}/ED_ERA5land_soil_depth_v2.nc"'),
                ("maps", "soil_texture_map", f'"{maps}/ED_ERA5land_soil_texture_v2.nc"'),
                ("maps", "soil_chemistry_map", f'"{maps}/ED_ERA5land_soil_biogeochemical_properties_v2.nc"'),
                ("maps", "chave_e_map", f'"{chave_e}"')]:
            text = set_key(text, sec, key, val)
        path = os.path.join(rdir, "config.toml")
        open(path, "w").write(text)
        configs.append((name, rdir, path, threads[slot], slot))
        print(f"{name}: {len(g)} cells, {threads[slot]} threads, cost {cost[g].sum():.4g} ({100.0 * cost[g].sum() / cost.sum():.1f} %), "
              f"time {cost[g].sum() / weights[slot] / balance:.3f} of the balance, "
              f"box N {box[0]:.2f} W {box[1]:.2f} S {box[2]:.2f} E {box[3]:.2f}")
    return configs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--regions", type=int, default=8, help="how many regions (boxes) to split the cells into")
    ap.add_argument("--years", type=int, default=150, help="simulated years from June 1871")
    ap.add_argument("--threads", type=int, nargs="+", default=[40],
                    help="threads per region (its polygons and their patches share them): one value for every region, "
                         "or one per region, in which case each region's share of the cost follows its threads (nodes of "
                         "different core counts)")
    ap.add_argument("--cost", default="", help='what to balance the regions by: "rain" (each cell\'s cost estimated '
                                               'from its rainfall, cell_rain.csv) or a CSV of lat, lon, cost, such as '
                                               'cell_cost.csv (default: counts)')
    ap.add_argument("--stack", default="512M", help="OMP_STACKSIZE: each worker thread's stack")
    ap.add_argument("--share", type=float, nargs="+", default=None,
                    help="each region's share of the cost, one value per region, when it does not follow its threads: "
                         "its node's speed (a node whose threads are two to a core does less per thread than one with a "
                         "core each)")
    ap.add_argument("--submit", nargs="+", default=[""],
                    help='a batch command for each region, e.g. "sbatch --exclusive": one for every region, or one per '
                         'region (nodes in different partitions, or a shared node next to whole ones); '
                         'empty: run them here, one after another')
    ap.add_argument("--edmore", default=os.environ.get("EDMORE_MAIN", os.path.join(ROOT, "build-dev", "edmore")),
                    help="the edmore each region runs (default: $EDMORE_MAIN, else build-dev/edmore)")
    ap.add_argument("--era5-archive", default=os.environ.get("ERA5LAND_ARCHIVE"), help="the ED_ERA5land archive")
    ap.add_argument("--soil-maps", default=os.environ.get("ED_SOIL_MAPS"), help="the ED soil maps (v2)")
    ap.add_argument("--chave-e-map", default=os.environ.get("CHAVE_E_MAP"), help="Chave's E on the forcing grid")
    ap.add_argument("--setup-only", action="store_true", help="write the configs, run nothing")
    args = ap.parse_args(argv)
    if not (args.era5_archive and args.soil_maps and args.chave_e_map):
        raise SystemExit("ERROR: give the data paths: --era5-archive, --soil-maps and --chave-e-map, or set "
                         "ERA5LAND_ARCHIVE, ED_SOIL_MAPS and CHAVE_E_MAP")
    if not os.path.exists(MASK):
        raise SystemExit(f"ERROR: no {MASK}; run make_cell_mask.py first")
    os.makedirs(OUT, exist_ok=True)
    pft = make_pft()
    submits = per_region(args.submit, args.regions, "--submit")
    if any(submits) and not all(submits):
        raise SystemExit("ERROR: --submit gives a batch command for some regions and none for others")
    shares = per_region(args.share, args.regions, "--share") if args.share else None
    if shares and min(shares) <= 0.0:
        raise SystemExit("ERROR: --share takes positive values")
    configs = make_regions(region_threads(args.threads, args.regions), args.years, pft, args.era5_archive,
                           args.soil_maps, args.chave_e_map, args.cost, shares)
    if args.setup_only:
        return
    for name, rdir, path, threads, slot in configs:
        submit = submits[slot]
        cmd = f"export OMP_NUM_THREADS={threads} OMP_STACKSIZE={args.stack} OMP_PLACES=threads " \
              f"OMP_PROC_BIND=close; cd {shlex.quote(rdir)}; " \
              f"{shlex.quote(args.edmore)} config.toml > run.log 2>&1"
        if submit:
            sub = shlex.split(submit) + [f"--job-name=ex06_{name}", f"--output={rdir}/slurm_%j.log",
                                              f"--cpus-per-task={threads}", "--wrap", cmd]
            print("+", " ".join(shlex.quote(s) for s in sub), flush=True)
            subprocess.check_call(sub)
        else:
            print(f"+ {name}", flush=True)
            if subprocess.call(["bash", "-c", cmd]):
                raise SystemExit(f"ERROR: {name} failed; see {rdir}/run.log")


if __name__ == "__main__":
    main()
