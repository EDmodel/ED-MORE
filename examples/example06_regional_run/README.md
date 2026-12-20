# Example 06 — A regional run: dry-forest leaf habits across Central America

Xu et al. (2016, *New Phytologist* 212: 80–95) explained the seasonality of leaf area across the
seasonally dry tropical forests of Central America with four plant functional types that differ in wood
density and hydraulic traits: deciduous with soft wood (Ds), deciduous (D), brevi-deciduous (BD) and
evergreen (E). This example tries the same with ED-MORE. One parameter set for the four PFTs, set at Palo
Verde (Costa Rica) in [example 05](../example05_forest_regeneration/README.md), regrows a forest from bare
ground in 953 cells of their box, run as ten ED-MORE region runs. The last ten years are set against MODIS
leaf area, and the same runs give the region's productivity, biomass, canopy height, tree density, water
use and regrowth ([Additional results](#additional-results)).

![Leaf area and its seasonality, ED-MORE against MODIS](lai_seasonality_vs_modis.png)

Top: ED-MORE, the last ten simulated years (June 2011 – May 2021). Bottom: MODIS MCD15A2H at the same cell
and in the same months, whose weather drove those ten years. Columns: the mean annual maximum LAI, the
mean annual minimum LAI, and the minimum leaf cover (mean minimum / mean maximum). Both are made the same
way: monthly mean LAI, the maximum and minimum of the twelve months of each June–May year, and the means
of those over the ten years. A MODIS month is the mean of the cell's 8-day composites centred in it; each
composite is the mean of the cell's 500 m pixels that pass the QC filter and a 3-point running median,
and counts when at least a quarter of the pixels do. A year counts with at least six such months, a cell
with at least three such years; 16 cells have fewer (all in southern Nicaragua, Costa Rica and Panama)
and are blank in the MODIS row. Each simulated cell is drawn as the 0.3° block (3 × 3 ERA5-Land cells) it stands for; grey is
land with no simulated cell. The leaf cover follows the rainfall as MODIS's does (r = 0.68 across
cells); the peak leaf area is too high and too even (median 7.1 against 5.4, r = 0.03).

## The regional run

The numbers here come from the v0.5 code, built with ifx and the production preset
(`cmake --preset production`).

**Cells.** Xu et al.'s box, 5–25° N and 100–80° W, on the ERA5-Land 0.1° grid (201 × 201 cells), cut
into 3 × 3-cell blocks from its south-west corner. In each block the cell with the most natural vegetation
(ESA CCI 2001–2020, via the ED soil maps' diagnostics) runs, if it is at least 80 % natural; among equals,
the northern and then the eastern. A candidate must be a cell ED-MORE can run: valid forcing in the archive
and a value in every map the run reads. **953 cells**, written as a 0/1 mask on the forcing grid.

**The regions.** The cells run as ten region runs, each a box of the mask on a machine of its own: eight
on nodes of 40 cores, two on 96 threads of a 128-core node. The boxes balance the cells' cost, not their
counts: a wet cell grows many more cohorts and costs up to fifty times a dry one, so a box holds from 41
cells (southern Panama) to 190 (Mexico north of 16.5° N). The boxes were cut by `--cost cell_hours.csv`, with
the two larger nodes' regions given about twice the cost of the others.

### How the cells are split

[`run_regions.py`](run_regions.py) halves the cells along the longer side of their box, again and again,
until there is one box per region. Three things decide where it cuts.

- **A cell's cost follows its rainfall.** The stand a cell grows sets its cost, and the rain sets the stand:
  a dry cell holds a sparse, low stand of few cohorts, a wet one a closed forest, and above about 3,000 mm
  more rain adds little. `--cost rain` estimates each cell's cost from its mean annual rainfall
  (`cell_rain.csv`, ERA5-Land 2003–2022, as `summarize_regions.py` computes it) with a saturating curve,
  cost ∝ P^3.7 / (P^3.7 + 1500^3.7) with P in mm a year: half the wettest cell's cost at 1,500 mm, 17 times
  as much at 3,000 mm as at 700 mm. The curve is fitted to the hours each cell took in an earlier run
  (r² = 0.73), so it needs no run of its own. Once a run exists, its own hours per cell (`--cost` with a
  CSV, here `cell_hours.csv`) are the better guide: rain misses what soil depth and the water table do.
- **Each region's share follows its machine.** A region gets a share of the summed cost in proportion to
  its threads, or to `--share` where threads are not equal (two to a core).
- **The last cut balances time, not cost.** One thread steps one cell through a day, the threads take the
  cells costliest first, and the day ends when the last cell does. A region is therefore never faster than
  its costliest cell, and with about as many cells as threads the wait is long: 43 equal cells on 40
  threads take two cells' time, with half the threads idle half the day, where the summed cost promises
  1.08. The last halving, into two regions, is cut where the slower of the two takes the least time by
  this count. `run_regions.py` prints each region's cells, cost and the share of its threads that count
  keeps busy.

What follows for choosing the regions: a region's month takes as long as its costliest cell, however many
threads it has, once it has about as many threads as cells. Measured on the wettest region (43 cells of
closed forest on 40 threads, two months), the month's wall time was exactly its costliest cell's, the count
above predicted it to within 1 %, the threads were 77 % busy, and 43 or 86 threads were no faster than 40.
More, smaller regions therefore stop paying once each has a cell or two per thread; a region with several
cells per thread keeps its threads busy.

**Each cell** runs example 05's Palo Verde configuration, with its own location's inputs:

| | Setting | Source |
|---|---|---|
| Period | 150 years, June 1871 – May 2021, daily demography, 15-minute column | |
| Start | bare ground: 3 recruits m⁻² of each PFT at 1.5 m height (`nbg_init_density`) | |
| Seed rain | 0.1 recruits m⁻² yr⁻¹ of each PFT | |
| Weather | hourly ERA5-Land at the cell, 2003–2022, repeated (model year Y reads 2003 + (Y − 2003) mod 20), read from the archive by the region | ED_ERA5land archive |
| CO₂ | the historical record | CMIP7 |
| Soil | the cell's depth on ED-MORE's default layers; each layer's texture from the SoilGrids layers it overlaps, its van Genuchten curve and Ks from ED-MORE's pedotransfer function (Hodnett & Tomasella 2002, Ottoni et al. 2019), its thermal properties from CLM5 | ED soil maps v2 |
| Bottom boundary | the map's class: free drainage (892 cells) or an aquifer (61), a leaky base running as free drainage | ED soil maps v2 |
| Deep soil | the cell's mean air temperature + 1 K | ED soil maps v2 |
| Height | Chave et al. (2014) eq. 6a with the cell's stress index E | Chave et al.'s E raster |
| PFTs | example 05's [`palo_verde/pft_parameters.toml`](../example05_forest_regeneration/palo_verde/pft_parameters.toml): wood density 0.35 / 0.52 / 0.74 / 0.87 g cm⁻³; leaf shedding and flushing on the cohort's leaf water potential; mortality from wood density (Camac et al. 2018); diameter growth capped at 0.8 / 0.5 / 0.4 / 0.35 cm yr⁻¹ | set at Palo Verde ([example 05](../example05_forest_regeneration/README.md#2-palo-verde-a-tropical-dry-forest-150-years)) |
| Disturbance | treefall opens 1.4 % of the ground a year; trees above 10 m die in the gap | |
| Output | monthly, one file set per region with a `polygon` axis: LAI, AGB and GPP by PFT; site LAI, GPP, ET and runoff; canopy height (the tallest cohort); plant density in seven diameter classes (0, 1, 5, 10, 20, 50, 100, 1000 cm); each polygon's soil layers and map inputs | `ed_config_io_region.toml` |

## Running it

Needs a built `edmore`, numpy, netCDF4 and matplotlib, the ED_ERA5land archive, the ED soil maps and
Chave's E map; the MODIS step also needs an environment with GDAL's HDF4 reader and the MCD15A2H tiles.
The scripts take the data paths from `--era5-archive`, `--soil-maps` and `--chave-e-map`, or from the
environment: `ERA5LAND_ARCHIVE`, `ED_SOIL_MAPS`, `CHAVE_E_MAP`, and `MODIS_LAI_CODE` for the MODIS LAI
pipeline's code.

1. `python make_cell_mask.py` — the 953 cells: `output/cell_mask.nc` and `output/cells.csv`.
2. `python run_regions.py --regions 10 --threads 40 --cost cell_hours.csv --edmore
   ../../build-production/edmore --submit "sbatch --exclusive"` — writes the PFT file and one config
   per region (`output/region01/config.toml`, ...) and submits each region as a batch job of its own,
   on the production build; without `--submit` they run here, one after another. `--cost`
   balances the regions by each cell's cost, here `cell_hours.csv`: the hours each cell took to run the
   150 years alone on one core in an earlier run (columns `lat, lon, cost`; a cell it lacks costs the
   median). `--cost rain` estimates the cost from each cell's rainfall where no earlier run exists
   ([How the cells are split](#how-the-cells-are-split)). Without it the regions get equal counts. `--threads` takes one value for every region or one per
   region, for nodes of different core counts: each region's share of the cost then follows its threads. `--submit`
   likewise takes one batch command or one per region (nodes in different partitions, or part of a shared node
   beside whole ones), and `--share` sets each region's share of the cost where it should not follow the threads:
   a node whose threads are two to a core does less per thread than one with a core each.
   `--years 1` makes a quick check of every cell's inputs.
3. `python summarize_regions.py` — per-cell summaries of the last ten years and the regrowth
   (`output/cells_summary.npz`), with each cell's 2003–2022 rainfall read from the archive.
4. `python modis_monthly_lai.py --workers 9` (GDAL environment) — MODIS monthly LAI at the cells.
5. `python plot_regional.py` — the five figures.

**Thread stack.** A region steps each polygon on an OpenMP worker thread, and a worker thread's stack is
`OMP_STACKSIZE` — 4 MB by default with ifx — not the process's (which a site run uses). A grown stand's
automatic arrays overflow 4 MB after a few decades of regrowth, and the run dies with a segmentation
fault. `run_regions.py` sets `OMP_STACKSIZE=512M` for every region (`--stack`); it only reserves address
space, and a thread uses what it touches. When running `edmore` on a region by hand, export it first;
ED-MORE warns at a region's open when it is not set.

**Restarts.** Each region writes a state file every 5 years (`<region>-S-<date>.nc`). To resume a region
from one, set `[init] init_mode = 2` and `restart_file` to it, and give `[output]` a new `prefix` and
`state_file_prefix`, so the original monthly file is kept; `summarize_regions.py` joins a region's monthly
files by month, a later-starting file's months taking precedence. The ten regions here ran in two legs, the
first stopped after a state save (between 1931 and 1956) and the second resumed from that state to May 2021
on the same node type or a larger one; each region's first leg is kept as `<region>-first-M.nc`. A restart
from a state file by this build gives the same stand to within round-off growth: the regional means
differ by under 0.02 % five years on, where a continuous run would repeat the months exactly.

## Speed and resources

Each region ran alone on a node, with the production build, as OpenMP threads (`OMP_PLACES=threads`,
`OMP_PROC_BIND=close`, `OMP_STACKSIZE=512M`): eight on a node of two 20-core Intel Xeon Gold 6230 (2.1 GHz,
up to 3.9 GHz) and 125 GB of memory, one thread per core, and two on 96 threads of a 128-core node
(two threads to a core). The run was in two legs, the second resumed from a state file
([Restarts](#running-it)); regions 06 and 07 resumed on 44 threads and regions 09 and 10 on 64.

| Region | Cells | Threads: first / second leg | Wall time: first + second leg | Peak memory |
|---|---|---|---|---|
| region01 | 77 | 40 / 40 | 8.6 + 15.3 h | 1.4 GB |
| region02 | 60 | 40 / 40 | 8.7 + 11.0 h | 1.4 GB |
| region03 | 190 | 40 / 40 | 9.4 + 28.2 h | 1.8 GB |
| region04 | 69 | 40 / 40 | 8.7 + 12.8 h | 1.5 GB |
| region05 | 126 | 40 / 40 | 8.4 + 11.3 h | 1.5 GB |
| region06 | 43 | 40 / 44 | 8.3 + 18.0 h | 1.3 GB |
| region07 | 41 | 40 / 44 | 9.0 + 12.8 h | 1.3 GB |
| region08 | 54 | 40 / 40 | 8.3 + 9.5 h | 1.3 GB |
| region09 | 130 | 96 / 64 | 8.3 + 12.3 h | 3.0 GB |
| region10 | 163 | 96 / 64 | 8.3 + 13.5 h | 3.2 GB |

The ten regions held their threads for 10,900 core-hours (3,230 for the eight regions of the last release,
for the same cells). A region's threads take its polygons costliest first, and every month ends when its
slowest polygon does, so a box of few, costly polygons keeps few of its threads busy: in the second leg, from
the CPU time Slurm recorded, 18 to 28 of 40 threads were busy on the 40-thread nodes, and 44 and 48 on the 64
threads of regions 09 and 10. Memory grows with the stands, to about 1.5 GB per 40-thread region at the end;
the virtual size is the threads' reserved stacks. A region's state file is about 60–120 MB, and its monthly
output 10–35 MB per leg.

## Additional results

![Annual GPP, AGB, canopy height and wood density across the region](regional_maps.png)

The last ten simulated years (June 2011 – May 2021): (a) GPP, (b) aboveground biomass (dry mass, all
stems), (c) canopy height (the tallest cohort) and (d) wood density, the PFTs' weighted by their AGB.
From the driest tenth of the cells (below 800 mm of rain a year) to the wettest (above 3,100 mm), GPP
more than doubles (2.0 to 4.6 kgC m⁻² yr⁻¹) and the canopy grows from about 12 to 46 m, while AGB levels
off at about 200 Mg ha⁻¹ above 1,500 mm. Brevi-deciduous trees hold most of the biomass in half of the
cells, and wood density falls with rainfall (0.72 to 0.53 g cm⁻³) as the soft-wooded Ds gains a share
(3 % of the AGB in the driest tenth, 56 % in the wettest).

![Trees at least 1 cm and at least 10 cm in diameter across the region](regional_tree_density.png)

The last ten years: (a) trees at least 1 cm in diameter per hectare (log scale) and (b) trees at least
10 cm. Small stems dominate the counts: a cell holds a median 15,500 stems ≥ 1 cm per hectare and 610
≥ 10 cm, about 25 to 1. The dry cells hold the most small stems (a median 33,300 ha⁻¹ in the driest
tenth against 10,300 in the wettest): the 76 cells above 50,000 ha⁻¹ are dense, low stands (a median 14
m tall, 900 mm of rain), most in the north of the box. Trees ≥ 10 cm vary little with rainfall (medians
580 and 530 ha⁻¹) and are fewest, below 200 ha⁻¹, in 32 dry cells.

![AGB regrowth trajectories and biomass after 20 years against rainfall](regional_regrowth.png)

(a) Each cell's AGB from the bare-ground start in 1871, coloured by its mean annual rainfall (ERA5-Land,
2003–2022). (b) AGB after 20 years against rainfall, with the 45 Neotropical chronosequences of Poorter
et al. (2016, *Nature* 530: 211–214; trees ≥ 5 cm in diameter) as open circles. Wet cells regrow fastest,
and nearly every cell (96 %) is still gaining after 150 years. ED-MORE is within the range of the dry
chronosequences but reaches about half the observed biomass from 1,200 mm up (median 74 against 141 Mg
ha⁻¹); the diameter-growth caps, set for Palo Verde's old stand, probably hold the young trees back. The
few lines that start high are the hottest, driest cells, where a 1.5 m recruit on Chave's curve is up to
3.6 cm in diameter.

![Evapotranspiration and runoff across the region](regional_water.png)

The last ten years: (a) evapotranspiration and (b) runoff, the pond's spill plus the drainage through
the soil column's bottom, in mm a year. A cell evaporates a median 70 % of its rain (1,070 mm) and loses
31 % as runoff (500 mm). ET rises with rainfall, from 660 mm in the driest tenth to 1,370 mm in the
wettest, but takes a falling share of it (94 % to 37 %); runoff follows the rain (r = 0.97), from 60 mm
to 2,130 mm, and is highest in southern Costa Rica and western Panama (up to 6,400 mm). On the 61 cells
over an aquifer the bottom boundary feeds the column in the dry season, and their ET is higher (median
1,380 mm). Red marks the 20 of them where more water rose from the water table than drained to it over the
decade (western Cuba, the Tabasco lowlands and the Yucatán's coast): dry sites over shallow groundwater,
which the aquifer keeps leafy through the dry season.
