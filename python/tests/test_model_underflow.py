# SPDX-License-Identifier: Apache-2.0
"""A run through the library computes with the model's own underflow mode, whatever mode the
interpreter was in.

A Python process computes with gradual underflow: a number below the smallest normal real is kept
as a denormal. The executable's start-up flushes it to zero. The model sets abrupt underflow
itself at each entry point (ed_float_mode), so what a cohort catches of the snow, when that is a
denormal rate, divides into itself without a NaN in a run that kept denormal numbers, and is nothing in
the model's. The case runs three days of a census stand on a synthetic hourly forcing file with a steady
snowfall, the share of it the canopy catches (`[fast].intercept_alpha`) set so small that each cohort's
catch is below the smallest normal real. It must finish; and the interpreter's own arithmetic is in the
mode it was in before the run.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

from edmore import forcing
from edmore.config import RunConfig
from edmore.model import run

ROOT = Path(__file__).resolve().parents[2]
SNOWFALL = 2.0e-4          # [kg/m2/s]
CATCH_SHARE = 1.0e-306     # [-] with the snowfall, a catch below the smallest normal real, 2.2e-308


def write_forcing(path, start="2001-01-10", days=3):
    """Hourly forcing below freezing, with a steady precipitation, so all snow."""
    t = np.arange(np.datetime64(start), np.datetime64(start) + np.timedelta64(days, "D"), np.timedelta64(1, "h"))
    hour = (t - t.astype("datetime64[D]")).astype("timedelta64[h]").astype(int).astype(float)
    n = len(t)
    arrays = {"Tair": (268.0 + 3.0 * np.sin(np.pi * (hour - 9) / 12))[:, None],
              "Qair": np.full((n, 1), 0.002), "PSurf": np.full((n, 1), 1.0e5), "Wind": np.full((n, 1), 2.5),
              "Rainf": np.full((n, 1), SNOWFALL),
              "SWdown": (500.0 * np.clip(np.sin(np.pi * (hour - 6) / 12), 0, None))[:, None]}
    attrs = {"title": "underflow-test forcing", "source": "synthetic", "history": "test_model_underflow.py",
             "timestep_seconds": 3600, "avg_convention": "begin", "sw_input_kind": "total",
             "wind_meas_height_m": 10.0}
    forcing.write_forcing_file(path, t, [(42.4, 0.0, 300.0)], arrays, attrs)


def halved_smallest():
    """The smallest normal real halved, in the interpreter's own arithmetic: a denormal number, or zero."""
    return np.float64(np.finfo(np.float64).tiny) * np.float64(0.5)


def case(tmp_path, catch_share):
    """The three-day census run on the synthetic forcing, its config written; returns the config's path."""
    write_forcing(tmp_path / "forcing.nc")
    cfg = RunConfig.load(ROOT / "ed_config_main.toml")
    for key, value in {"run.start_time": "2001-01-10", "run.end_time": "2001-01-13", "run.slow_on": True,
                       "run.n_threads": 1, "fast.fast_biophysics_on": True, "fast.canopy_water_on": True,
                       "fast.intercept_alpha": catch_share,
                       "forcing.forcing_on": True, "forcing.format": "default",
                       "forcing.path": str(tmp_path / "forcing.nc"), "forcing.grid_index": 1,
                       "forcing.grid_match": "explicit", "forcing.tq_height": 10.0, "forcing.wind_height": 10.0,
                       "forcing.height_above": "ground", "forcing.wind_exposure": "local",
                       "forcing.timestep": "3600s", "forcing.avg_convention": "begin",
                       "forcing.sw_partition": "clearidx", "forcing.lwdown_source": "synthesize",
                       "forcing.co2_source": "const", "forcing.co2_const": 400.0, "forcing.recycle": False,
                       "forcing.start_clamp": "error", "site.latitude": 42.4, "site.longitude": 0.0,
                       "site.elevation": 300.0, "site.apply_elevation_lapse": False,
                       "init.init_mode": 1, "init.census_file": str(ROOT / "data/census_example.csv"),
                       "output.state_write": False, "output.enabled": False}.items():
        cfg.set(key, value)
    (tmp_path / "run").mkdir()
    return cfg.write(tmp_path / "run")


def test_a_denormal_catch_does_not_stop_the_run(tmp_path):
    """In a process of its own: a model that stopped would take the test session with it."""
    main = case(tmp_path, CATCH_SHARE)
    res = subprocess.run([sys.executable, "-m", "edmore.model", str(main)], capture_output=True, text=True,
                         timeout=600)
    assert res.returncode == 0, res.stdout[-2000:] + res.stderr[-2000:]


def halved_smallest():
    """The smallest normal real halved, in the interpreter's own arithmetic: a denormal number, or zero."""
    return np.float64(np.finfo(np.float64).tiny) * np.float64(0.5)


def test_the_interpreters_mode_is_given_back(tmp_path):
    main = case(tmp_path, 1.0)
    gradual_before = halved_smallest() != 0.0
    assert run(str(main), verbose=False) >= 1
    assert (halved_smallest() != 0.0) == gradual_before
