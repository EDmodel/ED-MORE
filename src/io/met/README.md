# `src/io/met/` — the atmosphere above the canopy

This folder reads the prescribed, time-varying boundary conditions: the meteorological forcing and the
CO₂ series. It builds the `ed_met` library, which links only the configuration library and the netCDF
C bindings, never the state or demography layers, so a prescribed driver stays low in the library graph.

The science is in [`docs/science/forcing.md`](../../../docs/science/forcing.md): the file formats,
interpolation, solar geometry, shortwave and longwave, humidity, rain and snow, the vertical
corrections, calendar recycling and CO₂. The `[forcing]` and `[site]` keys are in
[`docs/configuration.md`](../../../docs/configuration.md) ("The forcing file").

## Modules

| Module | What it does |
|---|---|
| `ed_met_types` | The runtime types: `met_forcing_t` (the instantaneous air the fast loop reads), `met_record_t` (one ingested record), `met_source_t` (one per run: the file, time axis, cells and records in memory), `met_cursor_t` (one per polygon: its cell and the two records that bracket its model time), the grid types `met_grid_t`, `met_cells_t` and `met_month_t`, and `co2_series_t`. |
| `ed_met` | The reader: `met_open`, `met_cursor_init`, `met_prefetch`, `met_read_ahead`, `met_advance`, `met_instant`, `met_close`; the one ingest `read_record`; the shortwave disaggregation; `met_at_site` (terrain and slope) and `met_to_cas_top` (a patch's canopy-air top). |
| `ed_met_default` | The source for `[forcing].format = "default"`: one ED-MORE forcing file shaped `(time, grid)`. |
| `ed_met_era5land` | The source for `"ERA5land"`: the monthly ED_ERA5land archive, laid end to end as one hourly axis; its hour-mean longwave is centred at the stamps as each month loads (forcing.md §1). |
| `ed_met_share` | What both sources share: status codes, the time axis, the declared recycle window and the check of a file against its config. |
| `ed_met_co2` | The prescribed CO₂: reads an ED-MORE CO₂ file and looks a value up at a model instant. |
| `ed_met_grid` | Where the cells are: a site's cell, a region's box of cells, the cells a mask keeps, and `same_grid`. Reads only the static file, never weather. |

The physical laws are in the shared modules `ed_solar_geometry` (the sun), `ed_radiation_lib` (shortwave
partition, longwave, slope) and `ed_therm_lib` (humidity, rain and snow, lapse). The `[forcing]` and
`[site]` parameter type and its selector codes are in `src/config/params/ed_forcing_params.f90`, so
`ed_config` carries them with no edge back to this library.

## How a run uses it

1. `met_open` opens the source and the CO₂ series and, for an ED-MORE forcing file, reads the records the
   run can reach into memory.
2. `met_cursor_init` places each polygon's cursor.
3. Before each step, `met_prefetch` loads what the step reads (a month of the archive), so no step
   reads a file. A region of several polygons reads the archive's next month into a buffer of its own
   while its polygons step (`met_read_ahead`, which changes nothing in the source), and the next
   `met_prefetch` moves it in (forcing.md §2).
4. The fast loop samples once per sub-step, outside the patch loop (`met_advance`, `met_instant`), then
   moves the sample to each site (`met_at_site`) and each patch's canopy-air top (`met_to_cas_top`).

## Two rules

- **ED-MORE never gap-fills.** A missing or NaN required value stops the run (forcing.md §10).
- **The recycle window is declared, never inferred.** `[forcing].recycle_start` and `recycle_end` are
  required with `recycle = true`, and the span must be a whole number of calendar years (forcing.md §9).

## Making the input

- The archive and single-site files come from `scripts/prepare_input/era5/` (`download_era5land_gdex.py` or
  `download_era5land_cds.py`, `build_era5land_static.py`, `build_era5land_archive.py`,
  `make_forcing_file.py`).
- A flux tower's file comes from `scripts/prepare_input/flux_tower/make_tower_forcing.py`.
- The shipped CO₂ series (`data/co2/`) comes from `scripts/prepare_input/co2/make_co2_file.py`.
- `edmore.forcing` (`python/edmore/forcing.py`) is the one writer of an ED-MORE forcing file.

Commands are in each script's header and in forcing.md §1.

## Tests

ctest `met_file` (`test/io/test_met_file.f90`) covers the reader, a NetCDF round trip, the CO₂ file and
the forcing at a site. ctest `met_era5land` (`test/io/test_met_era5land.f90`) writes a small synthetic
archive and covers the archive source, reading ahead and the longwave's centring included; ctest
`prepare_era5` checks the same centring in `make_forcing_file.py`. The laws are tested by `radiation_lib`, `therm_lib` and
`numerics` (`test/share/`).
