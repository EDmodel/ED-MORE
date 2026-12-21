# SPDX-License-Identifier: Apache-2.0
"""A restart continues exactly as the run that wrote the state would have, and a restart that
re-acclimates its traits ([init].reacclimate_traits) gets the traits a census start gives.

Each case runs edmore from the demography example's census, on the fast loop's constant
reference climate (no forcing file) or on a synthetic hourly forcing file, and compares state files
variable by variable, bit for bit. EDMORE_MAIN names the executable; CTest sets it.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from edmore import forcing  # noqa: E402
from edmore.config import RunConfig  # noqa: E402

EDMORE_MAIN = os.environ.get("EDMORE_MAIN", str(ROOT / "build-dev" / "edmore"))


def base_config(run_dir, start, end, *, slow_on, restart_file=None, reacclimate=False,
                plasticity=True, canopy_water=False):
    cfg = RunConfig.load(ROOT / "ed_config_main.toml")
    for key, value in {"run.start_time": start, "run.end_time": end, "run.slow_on": slow_on,
                       "run.n_threads": 1, "fast.fast_biophysics_on": True,
                       "fast.canopy_water_on": canopy_water, "forcing.forcing_on": False,
                       "init.init_mode": 2 if restart_file else 1,
                       "init.restart_file": restart_file or "none",
                       "init.census_file": str(ROOT / "data/census_example.csv"),
                       "output.state_file_dir": str(run_dir / "out"), "output.state_file_prefix": "s",
                       "output.state_write": True, "output.enabled": False,
                       "trait_dynamics.trait_plasticity_on": plasticity}.items():
        cfg.set(key, value)
    if reacclimate:
        cfg.set("init.reacclimate_traits", True)
    return cfg


def synthetic_forcing(path, start="2001-05-31", days=8):
    """An hourly ED-MORE forcing file at 0 E, so a UTC day starts at local midnight: a diurnal cycle whose
    clearness changes from day to day, an afternoon shower every other day, and no longwave, which the
    run synthesizes from the air and the clearness (the reader carries a day's last clearness through
    the night)."""
    t = np.arange(np.datetime64(start), np.datetime64(start) + np.timedelta64(days, "D"),
                  np.timedelta64(1, "h"))
    hour = (t - t.astype("datetime64[D]")).astype("timedelta64[h]").astype(int).astype(float)
    day = (t.astype("datetime64[D]") - np.datetime64(start, "D")).astype(int)
    clear = np.array([0.9, 0.4, 0.75, 0.3, 0.85, 0.5, 0.7, 0.6])[day % 8]
    n = len(t)
    arrays = {"Tair": (291.0 + 6.0 * np.sin(np.pi * (hour - 9) / 12))[:, None],
              "Qair": np.full((n, 1), 0.010), "PSurf": np.full((n, 1), 1.0e5), "Wind": np.full((n, 1), 2.5),
              "Rainf": np.where((day % 2 == 1) & (hour >= 15) & (hour < 17), 2.0e-3, 0.0)[:, None],
              "SWdown": (clear * np.clip(1000.0 * np.sin(np.pi * (hour - 6) / 12), 0, None))[:, None]}
    attrs = {"title": "restart-test forcing", "source": "synthetic", "history": "test_restart_exact.py",
             "timestep_seconds": 3600, "avg_convention": "begin", "sw_input_kind": "total",
             "wind_meas_height_m": 10.0}
    forcing.write_forcing_file(path, t, [(42.4, 0.0, 300.0)], arrays, attrs)


def forced_config(run_dir, forcing, start, end, restart_file=None):
    """base_config on the synthetic forcing, the whole model on, a state file every day."""
    cfg = base_config(run_dir, start, end, slow_on=True, restart_file=restart_file)
    for key, value in {"forcing.forcing_on": True, "forcing.format": "default", "forcing.path": str(forcing),
                       "forcing.grid_index": 1, "forcing.grid_match": "explicit", "forcing.tq_height": 10.0,
                       "forcing.wind_height": 10.0, "forcing.height_above": "ground",
                       "forcing.wind_exposure": "local", "forcing.timestep": "3600s",
                       "forcing.avg_convention": "begin", "forcing.sw_partition": "clearidx",
                       "forcing.lwdown_source": "synthesize", "forcing.co2_source": "const",
                       "forcing.co2_const": 400.0, "forcing.recycle": False, "forcing.start_clamp": "error",
                       "site.latitude": 42.4, "site.longitude": 0.0, "site.elevation": 300.0,
                       "site.apply_elevation_lapse": False, "output.state_interval": "1 day"}.items():
        cfg.set(key, value)
    return cfg


def run(run_dir, cfg, pft_edit=None):
    if pft_edit:
        pft_edit(cfg)
    res = subprocess.run([EDMORE_MAIN, str(cfg.write(run_dir))], cwd=run_dir, capture_output=True,
                         text=True, timeout=600)
    assert res.returncode == 0, res.stdout[-3000:] + res.stderr[-3000:]
    states = sorted((run_dir / "out").glob("s-S-*.nc"))
    assert states, f"no state file in {run_dir / 'out'}"
    return states[-1]


def read_state(path):
    with Dataset(path) as ds:
        return {v: np.array(ds[v][:]) for v in ds.variables}, ds.getncattr("restructure_pending")


def assert_same_state(a, b):
    va, pa = read_state(a)
    vb, pb = read_state(b)
    assert pa == pb
    assert va.keys() == vb.keys()
    differ = [k for k in va if not np.array_equal(va[k], vb[k], equal_nan=True)]
    assert not differ, f"{len(differ)} variables differ between {a.name} and {b.name}: {differ}"


def vcmax_times(factor):
    """A change to the PFT file: every PFT's vcmax25 times `factor`."""
    def edit(cfg):
        cfg.set("pft.vcmax25", [v * factor for v in cfg.get("pft.vcmax25", file="pft")], file="pft")
    return edit


@pytest.mark.parametrize("slow_on,canopy_water", [(False, True), (True, False)])
def test_split_matches_unsplit(tmp_path, slow_on, canopy_water):
    whole = run(tmp_path / "whole", base_config(tmp_path / "whole", "2001-06-01", "2001-06-03",
                                                  slow_on=slow_on, canopy_water=canopy_water))
    first = run(tmp_path / "first", base_config(tmp_path / "first", "2001-06-01", "2001-06-02",
                                                  slow_on=slow_on, canopy_water=canopy_water))
    second = run(tmp_path / "second", base_config(tmp_path / "second", "2001-06-02", "2001-06-03",
                                                    slow_on=slow_on, canopy_water=canopy_water,
                                                    restart_file=str(first)))
    assert whole.name == second.name
    assert_same_state(whole, second)


@pytest.mark.parametrize("plasticity", [True, False])
def test_reacclimate_matches_census_start(tmp_path, plasticity):
    """A frozen stand: the state written by a census start with vcmax25 x1, restarted with x1.3 and
    re-acclimated, carries the traits a census start with x1.3 gives, and keeps its leaf area."""
    day = ("2001-06-01", "2001-06-02")
    written = run(tmp_path / "a", base_config(tmp_path / "a", *day, slow_on=False, plasticity=plasticity))
    census_b = run(tmp_path / "b", base_config(tmp_path / "b", *day, slow_on=False, plasticity=plasticity),
                   pft_edit=vcmax_times(1.3))
    restart_b = run(tmp_path / "r", base_config(tmp_path / "r", "2001-06-02", "2001-06-03", slow_on=False,
                                                  plasticity=plasticity, restart_file=str(written),
                                                  reacclimate=True),
                    pft_edit=vcmax_times(1.3))
    a, _ = read_state(written)
    b, _ = read_state(census_b)
    r, _ = read_state(restart_b)
    for trait in ("sla_co", "vcmax25_co", "rd25_co", "leaf_turnover_rate_co"):
        assert np.array_equal(r[trait], b[trait]), trait
    assert not np.array_equal(r["vcmax25_co"], a["vcmax25_co"]), "the changed vcmax25 did not reach the cohorts"
    # leaf area is derived from carbon (sla * leaf_carbon), and re-acclimation rescales leaf carbon
    # by sla_old / sla_new, so the leaf area is kept to round-off rather than bit for bit
    np.testing.assert_allclose(r["leaf_area_co"], a["leaf_area_co"], rtol=1e-14, atol=0,
                               err_msg="re-acclimation moved the leaf area")
    # a restart whose PFT file gives the traits the state already has changes nothing
    same = run(tmp_path / "s", base_config(tmp_path / "s", "2001-06-02", "2001-06-03", slow_on=False,
                                             plasticity=plasticity, restart_file=str(written), reacclimate=True))
    s, _ = read_state(same)
    for v in ("sla_co", "vcmax25_co", "rd25_co", "leaf_turnover_rate_co", "leaf_area_co", "leaf_carbon_co", "nonstructural_carbon_co"):
        assert np.array_equal(s[v], a[v]), v


def test_forced_daily_states_restart_exactly(tmp_path):
    """A state file every day ([output].state_interval = "1 day"), on a forcing file whose longwave the
    run synthesizes: a restart from one of them, at local midnight, continues as the whole run does,
    bit for bit, from the first night on."""
    forcing = tmp_path / "forcing.nc"
    synthetic_forcing(forcing)
    whole = tmp_path / "whole"
    run(whole, forced_config(whole, forcing, "2001-06-01", "2001-06-05"))
    daily = sorted((whole / "out").glob("s-S-*.nc"))
    assert [p.name[4:12] for p in daily] == ["20010602", "20010603", "20010604", "20010605"]
    second = tmp_path / "second"
    run(second, forced_config(second, forcing, "2001-06-03", "2001-06-05", restart_file=str(daily[1])))
    for name in ("s-S-20010604000000.nc", "s-S-20010605000000.nc"):
        assert_same_state(whole / "out" / name, second / "out" / name)


def test_forced_restart_with_thermal_acclimation(tmp_path):
    """With thermal acclimation on (the peaked form), a restart at a daily state continues as the whole
    run does, bit for bit: the state holds the growth temperature, and the site's leaf table the first
    window reads is rebuilt from it."""
    forcing = tmp_path / "forcing.nc"
    synthetic_forcing(forcing)

    def acclimating(run_dir, start, end, restart_file=None):
        cfg = forced_config(run_dir, forcing, start, end, restart_file=restart_file)
        cfg.set("leaf_physiology.thermal_acclimation", True)
        return cfg

    whole = tmp_path / "whole"
    run(whole, acclimating(whole, "2001-06-01", "2001-06-05"))
    daily = sorted((whole / "out").glob("s-S-*.nc"))
    values, _ = read_state(daily[1])
    assert np.all((values["t_growth_avg_si"] > 250.0) & (values["t_growth_avg_si"] < 330.0)), "acclimation did not run"
    second = tmp_path / "second"
    run(second, acclimating(second, "2001-06-03", "2001-06-05", restart_file=str(daily[1])))
    for name in ("s-S-20010604000000.nc", "s-S-20010605000000.nc"):
        assert_same_state(whole / "out" / name, second / "out" / name)


def test_monthly_states(tmp_path):
    """[output].state_interval = "1 month": a state file at each month boundary and one at the end."""
    cfg = base_config(tmp_path, "2001-06-01", "2001-08-03", slow_on=True)
    cfg.set("output.state_interval", "1 month")
    run(tmp_path, cfg)
    names = sorted(p.name[4:12] for p in (tmp_path / "out").glob("s-S-*.nc"))
    assert names == ["20010701", "20010801", "20010803"]


#----- Cold runs: a layered snow pack on the ground, snow in the crowns, and a melt. -------------------#
COLD_DAYS = 6
SNOW_DAYS = 3        # days 0-2 are below freezing with snowfall; the days after warm up and melt


def cold_forcing(path, start="2001-01-01", days=COLD_DAYS):
    """An hourly forcing file at 0 E in winter: SNOW_DAYS days of frost with a snowfall in the first
    hours of each, then days whose afternoons rise above freezing so the pack melts in part."""
    t = np.arange(np.datetime64(start), np.datetime64(start) + np.timedelta64(days, "D"),
                  np.timedelta64(1, "h"))
    hour = (t - t.astype("datetime64[D]")).astype("timedelta64[h]").astype(int).astype(float)
    day = (t.astype("datetime64[D]") - np.datetime64(start, "D")).astype(int)
    frost = day < SNOW_DAYS
    air = np.where(frost, 266.0, 272.5) + np.where(frost, 3.0, 6.0) * np.sin(np.pi * (hour - 9) / 12)
    es = 610.8 * np.exp(17.27 * (air - 273.15) / (air - 35.86))
    n = len(t)
    arrays = {"Tair": air[:, None], "Qair": (0.8 * 0.622 * es / 1.0e5)[:, None],
              "PSurf": np.full((n, 1), 1.0e5), "Wind": np.full((n, 1), 2.5),
              "Rainf": np.where(frost & (hour < 6), 2.0e-3, 0.0)[:, None],
              "SWdown": (0.6 * np.clip(500.0 * np.sin(np.pi * (hour - 8) / 8), 0, None))[:, None]}
    attrs = {"title": "cold restart-test forcing", "source": "synthetic", "history": "test_restart_exact.py",
             "timestep_seconds": 3600, "avg_convention": "begin", "sw_input_kind": "total",
             "wind_meas_height_m": 10.0}
    forcing.write_forcing_file(path, t, [(42.4, 0.0, 300.0)], arrays, attrs)


COLD_VARIABLES = ["mean_canopy_snow_py", "mean_ice_melt_py", "mean_water_layer_mass_py", "mean_snowfall_py",
                  "mean_precip_py", "mean_et_py", "mean_runoff_py", "mean_h_py", "mean_le_py"]


def cold_config(run_dir, forcing_file, start, end, *, restart_file=None, n_threads=1):
    """forced_config with the canopy's surface water on and a daily output file of COLD_VARIABLES."""
    cfg = forced_config(run_dir, forcing_file, start, end, restart_file=restart_file)
    run_dir.mkdir(parents=True, exist_ok=True)
    io_config = run_dir / "io_cold.toml"
    io_config.write_text("[variables]\n" + "".join(f'{n} = "D"\n' for n in COLD_VARIABLES))
    for key, value in {"fast.canopy_water_on": True, "run.n_threads": n_threads, "output.enabled": True,
                       "output.io_config": str(io_config), "output.dir": str(run_dir / "out"),
                       "output.prefix": "c"}.items():
        cfg.set(key, value)
    return cfg


def read_daily(run_dir, name):
    """One variable of the daily output files, one value per day, in time order."""
    paths = sorted((run_dir / "out").glob("c-D-*.nc"))
    assert paths, f"no daily file in {run_dir / 'out'}"
    return np.concatenate([np.ma.filled(Dataset(p)[name][:], np.nan).ravel() for p in paths])


def assert_cold_scenario(run_dir, restart_state):
    """The cold run is what it claims: snow falls and melts, the crowns hold snow, and the state a restart
    starts from holds a pack of more than one layer."""
    assert read_daily(run_dir, "mean_snowfall_py").max() > 0.0, "no snow fell"
    assert read_daily(run_dir, "mean_canopy_snow_py").max() > 0.0, "no snow in the crowns"
    assert read_daily(run_dir, "mean_ice_melt_py").max() > 0.0, "no ice melted"
    state, _ = read_state(restart_state)
    slots = np.array(state["surface_layer_water_pa"])
    water = slots.reshape(-1, slots.shape[-1])[:, 1:]   # a row per patch; slot 0 is the litter
    assert np.all(np.sum(water > 0.0, axis=1) > 1), "the pack at the restart point has no more than one layer"
    assert np.all(water.sum(axis=1) > 0.0), "no snow water equivalent at the restart point"


def assert_same_files(a, b):
    """Every state file and daily output file of run directory a equals b's, variable by variable, bit for bit."""
    for pattern in ("s-S-*.nc", "c-D-*.nc"):
        fa, fb = sorted((a / "out").glob(pattern)), sorted((b / "out").glob(pattern))
        assert [p.name for p in fa] == [p.name for p in fb] and fa, pattern
        for x, y in zip(fa, fb):
            if pattern.startswith("s-"):
                assert_same_state(x, y)
                continue
            with Dataset(x) as dx, Dataset(y) as dy:
                assert dx.variables.keys() == dy.variables.keys()
                differ = [k for k in dx.variables
                          if not np.array_equal(np.ma.filled(dx[k][:], np.nan), np.ma.filled(dy[k][:], np.nan),
                                                equal_nan=True)]
                assert not differ, f"{x.name}: {differ}"


def test_cold_restart_through_snow_pack_and_crown_ice(tmp_path):
    """A restart while a layered snow pack lies on the ground and ice sits on the crowns, with part of
    the pack melting, continues as the whole run does, bit for bit, in its state files and daily output."""
    forcing_file = tmp_path / "cold.nc"
    cold_forcing(forcing_file)
    whole = tmp_path / "whole"
    run(whole, cold_config(whole, forcing_file, "2001-01-01", "2001-01-07"))
    daily = sorted((whole / "out").glob("s-S-*.nc"))
    assert [p.name[4:12] for p in daily] == [f"2001010{d}" for d in range(2, 8)]
    assert_cold_scenario(whole, daily[2])
    second = tmp_path / "second"
    run(second, cold_config(second, forcing_file, "2001-01-04", "2001-01-07", restart_file=str(daily[2])))
    for name in ("s-S-20010105000000.nc", "s-S-20010106000000.nc", "s-S-20010107000000.nc"):
        assert_same_state(whole / "out" / name, second / "out" / name)


def test_cold_threads_match_one_thread(tmp_path):
    """On four threads the cold run, through the same snow pack and crown ice, writes the state files and
    daily output a single thread writes, bit for bit."""
    forcing_file = tmp_path / "cold.nc"
    cold_forcing(forcing_file)
    one, four = tmp_path / "one", tmp_path / "four"
    run(one, cold_config(one, forcing_file, "2001-01-01", "2001-01-07"))
    run(four, cold_config(four, forcing_file, "2001-01-01", "2001-01-07", n_threads=4))
    assert_cold_scenario(one, sorted((one / "out").glob("s-S-*.nc"))[2])
    assert_same_files(one, four)


#----- Diagnostic output across a restart: the files of a restarted run are the continuous run's. --------#
RESTART_START, RESTART_END = "2001-06-01", "2001-08-15"
OUTPUT_IO_CONFIG = """[variables]
"*" = "D M Y"
"diel_*" = false
mean_le_py = "D Y"
mean_gpp_py = "F D M Y"
mean_gpp_pa = "F D M"
mean_gpp_co = "F D M"
mean_height_co = "F D M"
mean_soil_water_layer_si = "F D M Y"
diel_gpp_py = "D M Y"
diel_gpp_pa = "D M"
diel_gpp_co = "D M"
diel_soil_water_layer_si = "D M Y"
"""


def output_config(run_dir, forcing_file, start, end, *, restart_file=None, io_config=OUTPUT_IO_CONFIG, **more):
    """forced_config with the whole model on and the diagnostic output on every tier: all variables daily,
    monthly and yearly, a few at the sub-daily tier, and mean diel cycles of polygon, patch, cohort and soil
    variables. The daily and monthly files span a year, so a restarted run continues them, and the sub-daily
    ones a month. Output and state files share the folder out/."""
    cfg = forced_config(run_dir, forcing_file, start, end, restart_file=restart_file)
    run_dir.mkdir(parents=True, exist_ok=True)
    io = run_dir / "io_output.toml"
    io.write_text(io_config)
    for key, value in {"fast.canopy_water_on": True, "output.enabled": True, "output.io_config": str(io),
                       "output.dir": str(run_dir / "out"), "output.prefix": "o", "output.fast.enabled": True,
                       "output.fast.file_chunk": "month", "output.daily.file_chunk": "year",
                       "output.cohort_max": 1024, "output.patch_max": 128, **more}.items():
        cfg.set(key, value)
    return cfg


def run_output(run_dir, cfg, expect_failure=False):
    """Run edmore on cfg; returns (returncode, stdout). A run that is not expected to fail must succeed."""
    res = subprocess.run([EDMORE_MAIN, str(cfg.write(run_dir))], cwd=run_dir, capture_output=True, text=True,
                         timeout=1800)
    (run_dir / "edmore.log").write_text(res.stdout + res.stderr)
    if not expect_failure:
        assert res.returncode == 0, res.stdout[-3000:] + res.stderr[-3000:]
    return res.returncode, res.stdout + res.stderr


def read_raw(path):
    """Every variable of a netCDF file as stored (no masking), with the global and `time` attributes."""
    with Dataset(path) as ds:
        ds.set_auto_mask(False)
        values = {v: np.array(ds[v][:]) for v in ds.variables}
        attrs = {a: ds.getncattr(a) for a in ds.ncattrs()}
        attrs.update({f"time.{a}": ds["time"].getncattr(a) for a in ds["time"].ncattrs()} if "time" in ds.variables else {})
    return values, attrs


def assert_same_netcdf(a, b):
    """The files hold the same variables, attributes and values, bit for bit, `time`, `time_bnds` and the
    calendar companions included."""
    va, aa = read_raw(a)
    vb, ab = read_raw(b)
    assert aa == ab, f"{a.name}: attributes differ"
    assert va.keys() == vb.keys(), f"{a.name}: variables differ"
    differ = [k for k in va if not np.array_equal(va[k], vb[k], equal_nan=True)]
    assert not differ, f"{len(differ)} variables of {a.name} differ: {differ[:12]}"


def assert_same_outputs(whole, restarted, after):
    """Every output file of the restarted run's folder is the continuous run's, and so is every state file the
    restarted run wrote (stamped after `after`)."""
    names = lambda d, pattern: sorted(p.name for p in (d / "out").glob(pattern))
    assert names(whole, "o-*.nc") == names(restarted, "o-*.nc") and names(whole, "o-*.nc")
    for name in names(whole, "o-*.nc"):
        assert_same_netcdf(whole / "out" / name, restarted / "out" / name)
    later = [n for n in names(restarted, "s-S-*.nc") if n[4:18] > after]
    assert later
    for name in later:
        assert_same_netcdf(whole / "out" / name, restarted / "out" / name)


def run_until(tmp_path, forcing_file, name, end):
    """A run from the start to `end`, as the folder a killed run would leave before `end`: its files without
    the annual one (written only when a run ends) and without state files."""
    pre = tmp_path / name
    run_output(pre, output_config(pre, forcing_file, RESTART_START, end))
    for pattern in ("o-Y*.nc", "s-S-*.nc"):
        for path in (pre / "out").glob(pattern):
            path.unlink()
    return pre


def restart_into(tmp_path, pre, whole, forcing_file, name, at, **more):
    """The restarted run: a copy of the folder `pre` left, restarted from the continuous run's state at `at`."""
    run_dir = tmp_path / name
    shutil.copytree(pre / "out", run_dir / "out", ignore=shutil.ignore_patterns("*.csv"))
    state = whole / "out" / f"s-S-{at.replace('-', '')}000000.nc"
    run_output(run_dir, output_config(run_dir, forcing_file, at, RESTART_END, restart_file=str(state), **more))
    return run_dir


@pytest.fixture(scope="module")
def continuous_run(tmp_path_factory):
    """The continuous run, a state file every day, and the folder of the run that stops on 1 July."""
    tmp_path = tmp_path_factory.mktemp("restart_output")
    forcing_file = tmp_path / "forcing.nc"
    synthetic_forcing(forcing_file, days=80)
    whole = tmp_path / "whole"
    run_output(whole, output_config(whole, forcing_file, RESTART_START, RESTART_END))
    return tmp_path, forcing_file, whole, run_until(tmp_path, forcing_file, "to_july", "2001-07-01")


@pytest.mark.parametrize("at", ["2001-07-17", "2001-07-01", "2001-07-02"])
def test_restarted_run_writes_the_continuous_runs_files(continuous_run, at):
    """A restart in mid-month, on a month boundary and on the day after one continues the output files and
    writes the files the continuous run did, bit for bit, and its later state files too."""
    tmp_path, forcing_file, whole, pre = continuous_run
    state = read_raw(whole / "out" / f"s-S-{at.replace('-', '')}000000.nc")[0]
    # the state holds the output's running state: the year's open period always, a month's in mid-month
    assert state["output_Y_open"][0] == 1 and np.any(state["output_Y_slab"] != 0.0)
    if at != "2001-07-01":
        assert state["output_M_open"][0] == 1 and np.any(state["output_M_slab"] != 0.0)
        assert np.any(state["output_M_wsum_slab"] > 0.0) and np.any(state["output_M_hits"] > 0)
        assert state["output_D_nrec"][0] == int(at[-2:]) - 1, "the month's closed daily records are not in the state"
        assert state["output_n_month"][0] > 0
    else:
        assert "output_M_open" not in state and "output_D_nrec" not in state, "a closed period is stored"
        assert state["output_n_month"][0] == 0
    restarted = restart_into(tmp_path, pre, whole, forcing_file, "restart_" + at, at)
    assert_same_outputs(whole, restarted, at.replace("-", "") + "000000")


def test_state_size_with_and_without_open_periods(continuous_run, record_property):
    """What the open periods cost in the state file, for the run above, on 17 July."""
    tmp_path, forcing_file, whole, _ = continuous_run
    with_periods = (whole / "out" / "s-S-20010717000000.nc").stat().st_size
    bare = tmp_path / "bare"
    run_output(bare, output_config(bare, forcing_file, RESTART_START, "2001-07-17"))
    without_periods = (bare / "out" / "s-S-20010717000000.nc").stat().st_size
    record_property("state_bytes_with_open_periods", with_periods)
    record_property("state_bytes_without", without_periods)
    print(f"state file on 17 July: {with_periods} bytes with the output's open periods, {without_periods} without")
    assert with_periods > without_periods


def test_changed_output_settings_drop_the_open_period(continuous_run):
    """A restart whose monthly tier has one more variable than the state's says so, and starts that tier's
    record on the restart date, with its true span; the daily tier, which matches, continues."""
    tmp_path, forcing_file, whole, _ = continuous_run
    run_dir = tmp_path / "changed"
    state = whole / "out" / "s-S-20010717000000.nc"
    io_config = OUTPUT_IO_CONFIG.replace('mean_le_py = "D Y"', 'mean_le_py = "D M Y"')
    cfg = output_config(run_dir, forcing_file, "2001-07-17", RESTART_END, restart_file=str(state), io_config=io_config)
    _, text = run_output(run_dir, cfg)
    assert "do not match this run's [output] settings" in text and "monthly" in text
    assert "daily (" not in text
    values, _ = read_raw(run_dir / "out" / "o-M-2001.nc")
    origin = np.datetime64("2001-06-01")
    days = lambda stamp: float((np.datetime64(stamp) - origin) / np.timedelta64(1, "D"))
    assert values["time"][0] == days("2001-07-17")
    assert list(values["time_bnds"][0]) == [days("2001-07-17"), days("2001-08-01")]
    daily, _ = read_raw(run_dir / "out" / "o-D-2001.nc")
    reference, _ = read_raw(whole / "out" / "o-D-2001.nc")
    assert daily["time"][0] == days("2001-07-01")
    for name in ("time", "time_bnds", "mean_gpp_py", "mean_height_co", "mean_gpp_pa"):
        assert np.array_equal(daily[name], reference[name][-daily[name].shape[0]:]), name


def test_existing_files_that_do_not_continue_are_refused(continuous_run):
    """An existing file is continued only if it ends where the run's first record to it begins and has the
    layout the run writes; any other is refused before the first step, with the condition that failed."""
    tmp_path, forcing_file, whole, pre = continuous_run
    state = whole / "out" / "s-S-20010717000000.nc"

    def attempt(name, prepare, **more):
        run_dir = tmp_path / name
        shutil.copytree(pre / "out", run_dir / "out", ignore=shutil.ignore_patterns("*.csv"))
        prepare(run_dir / "out")
        code, text = run_output(run_dir, output_config(run_dir, forcing_file, "2001-07-17", RESTART_END,
                                                       restart_file=str(state), **more), expect_failure=True)
        return code, text

    # a file that goes further than the run's start
    code, text = attempt("ahead", lambda out: shutil.copy(whole / "out" / "o-D-2001.nc", out / "o-D-2001.nc"))
    assert code != 0 and "o-D-2001.nc exists and cannot be continued" in text
    assert "its last record ends 2001-08-15 00:00:00, but the first record this run writes to it starts 2001-07-01" in text
    # a file of other variables than the run writes
    other = OUTPUT_IO_CONFIG.replace('mean_le_py = "D Y"', "mean_le_py = false")
    folder = tmp_path / "other_layout"
    run_output(folder, output_config(folder, forcing_file, RESTART_START, "2001-07-01", io_config=other))
    code, text = attempt("layout", lambda out: shutil.copy(folder / "out" / "o-D-2001.nc", out / "o-D-2001.nc"))
    assert code != 0 and "it lacks variable mean_le_py" in text
    # a file the run would write later than its first
    code, text = attempt("later", lambda out: (out / "o-F-200108.nc").write_text("not a netCDF file"))
    assert code != 0 and "a restarted run continues only" in text and "o-F-200108.nc" in text
    # a file that is no netCDF file where the run continues
    code, text = attempt("junk", lambda out: (out / "o-M-2001.nc").write_text("not a netCDF file"))
    assert code != 0 and "o-M-2001.nc exists and cannot be continued: it cannot be opened as a netCDF file" in text
    # a run that is not a restart still stops at any existing file, as before
    plain = tmp_path / "plain"
    shutil.copytree(pre / "out", plain / "out", ignore=shutil.ignore_patterns("*.csv"))
    code, text = run_output(plain, output_config(plain, forcing_file, RESTART_START, RESTART_END), expect_failure=True)
    assert code != 0 and "exists; a run never overwrites output" in text
    # [output].overwrite: the run replaces the files instead, so the daily file starts on the restart's first record
    code, text = attempt("overwrite", lambda out: shutil.copy(whole / "out" / "o-D-2001.nc", out / "o-D-2001.nc"),
                         **{"output.overwrite": True})
    assert code == 0 and "continued" not in text
    with Dataset(tmp_path / "overwrite" / "out" / "o-D-2001.nc") as ds:
        assert ds["time"].shape[0] == 45 and ds["time"][0] == 30.0


def test_restart_from_a_run_that_ended_continues_its_files(tmp_path):
    """A run ends in mid-month and writes its partial periods; a restart from its last state continues the files
    after those records, and the daily file is the continuous run's, record for record."""
    forcing_file = tmp_path / "forcing.nc"
    synthetic_forcing(forcing_file, days=80)
    whole = tmp_path / "whole"
    run_output(whole, output_config(whole, forcing_file, RESTART_START, RESTART_END))
    first = tmp_path / "first"
    run_output(first, output_config(first, forcing_file, RESTART_START, "2001-07-17"))
    terminal = read_raw(first / "out" / "s-S-20010717000000.nc")[0]
    assert "output_M_open" not in terminal and "output_D_nrec" not in terminal
    second = tmp_path / "second"
    shutil.copytree(first / "out", second / "out", ignore=shutil.ignore_patterns("*.csv"))
    run_output(second, output_config(second, forcing_file, "2001-07-17", RESTART_END,
                                     restart_file=str(first / "out" / "s-S-20010717000000.nc")))
    assert_same_netcdf(whole / "out" / "o-D-2001.nc", second / "out" / "o-D-2001.nc")
    monthly, _ = read_raw(second / "out" / "o-M-2001.nc")
    assert list(monthly["month"]) == [6, 7, 7, 8], "the monthly file does not hold each partial month once"
    assert (second / "out" / "s-S-20010815000000.nc").exists()
