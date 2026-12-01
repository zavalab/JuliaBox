# Multi-Scale Optimization Framework for Grid-Integrated Electrolysis

Code to reproduce the results and figures from:

> K.X. Jennings, V.M. Zavala, S. Avraamidou. **"A Multi-Scale Optimization Framework for Grid-Integrated Electrolysis."** Preprint submitted to *Computers & Chemical Engineering*.

This repository implements a mixed-integer linear program (MILP) that co-optimizes short-term (hourly) demand response operation with long-term (annual) electrolyzer stack replacement decisions, accounting for usage-based degradation. The case study evaluates a 2.2 MW alkaline water electrolyzer participating in the ERCOT day-ahead market (DAM) over a 22-year horizon.

## Requirements

- **Julia** 1.12.5 (the `Manifest.toml` was generated with this version; other 1.1x versions will likely work but are untested)
- **Gurobi** ≥ 10.0 (results in the paper were generated with Gurobi 13.0.0) with a valid license (academic licenses are free — see [Gurobi's website](https://www.gurobi.com/academia/academic-program-and-licenses/)). The MILP formulation uses `Gurobi.jl` directly, so a Gurobi installation and license are **required** to run the optimization; other solvers are not currently supported.
- **Python 3** with `matplotlib`/`numpy` (only needed for the two `.py` plotting scripts in `plots/`)

Key Julia package versions (see `Manifest.toml` for the full dependency tree):

| Package | Version |
|---|---|
| JuMP | 1.30.0 |
| Gurobi | 1.9.2 |
| DataFrames | 1.8.1 |
| XLSX | 0.11.0 |
| Plots | 1.41.6 |
| CSV | 0.10.16 |
| JSON | 1.4.0 |
| CPUTime | 1.0.0 |

## Setup

To set up the Julia environment run the following command:

```julia
julia --project=.
```

If that doesn't work, add the packages listed above manually instead:

```julia
] add JuMP Gurobi DataFrames XLSX Plots CSV JSON CPUTime
```

Then make sure Gurobi.jl can find your Gurobi installation and license (see the [Gurobi.jl README](https://github.com/jump-dev/Gurobi.jl) if you haven't linked a local Gurobi install before).

## Repository structure

```
MultiScaleElectrolyzer/
├── data/
│   ├── ERCOT_DAM_AVG_2014-2024.xlsx   # ERCOT hub-average DAM prices, 2014–2024
│   └── ERCOT_DAM_PAN_2014-2024.xlsx   # ERCOT panhandle-node DAM prices, 2014–2024
├── src/
│   ├── electrolyzer_struct.jl         # Electrolyzer device/economic parameter struct
│   ├── formulation.jl                 # Core MILP formulation (JuMP + Gurobi)
│   ├── save_optimization.jl           # Helpers to extract/save solved model results
│   ├── run_casestudy.jl               # ERCOT market participation, 22-year base cases
│   ├── run_fixed_replacement.jl       # Fixed 10-year vs. optimized stack replacement
│   ├── run_pricecap.jl                # Price-cap analysis (value of flexibility)
│   ├── run_sensitivity.jl             # Tornado sensitivity analysis + two-state model
│   └── run_heatmap.jl                 # NPV/LCOH parameter heatmap sweep
└── plots/
    ├── plot_price_power_april.jl      # Figure 3 (LMP price profiles + power consumption)
    ├── plot_price_series.jl           # Full price series and first/last week plots
    ├── plot_replacements.ipynb        # Figure 5 (efficiency over time with replacements)
    ├── plot_efficiency_vs_price.jl    # Figure 6 (cumulative efficiency loss, 2022)
    ├── electricity_markets.jl         # Market price summary statistics (Table 1)
    ├── case_study1.py                 # Figure 4 (stacked bar chart with LCOH)
    ├── tornado_combined.py            # Figure 7 (NPV/LCOH tornado plots)
    ├── plot_heatmap.py                # Figure 8 (NPV/LCOH heatmaps)
    └── figures/                       # Output figures (PDF)
```

## Running the case studies

Run the scripts from the repository root. Data and output paths are relative to each script's location via `@__DIR__`, so the working directory does not affect where results are written.

**ERCOT market participation** (Figures 3–6, Table 2):
```julia
julia --project=. src/run_casestudy.jl
```
Solves the 22-year model for flexible operation (hub average and panhandle node prices) and non-flexible operation (hub average, panhandle node and distribution prices). Results save to `data/ercot/`. Each 22-year flexible run took about 1 hour, and Gurobi allocated up to about 108 GB of memory.

**Value of long-term multi-scale optimization** (Table 3):
```julia
julia --project=. src/run_fixed_replacement.jl
```
Fixes stack replacement at the end of years 10 and 20 (the DOE 10-year stack lifetime) over the 22-year hub average horizon for flexible and non-flexible operation. The optimized-replacement counterparts are the `run_casestudy.jl` results. Results save to `data/fixed_replacement/`.

**Value of flexibility under price caps** (Table 4):
```julia
julia --project=. src/run_pricecap.jl
```
Caps the 11-year (2014–2024, not replicated) hub average prices at \$250, \$500 and \$1000/MWh, plus an uncapped reference, for flexible and non-flexible operation. Capped flexible runs are warm-started from the uncapped flexible solution. Results save to `data/pricecap/`.

**Sensitivity analysis** (Figure 7, Tables 5–6):
```julia
julia --project=. src/run_sensitivity.jl
```
Runs the baseline and the lower/upper bound of each parameter (efficiency, operating degradation, startup degradation, stack cost, standby load) over the 11-year hub average horizon, plus the two-state (on/off, no standby) model at baseline parameters. The standby-load cases use a 3% MIP gap. Results save to `data/tornado/`.

**Design tradeoff heatmap** (Figure 8):
```julia
julia --project=. src/run_heatmap.jl
```
Sweeps the 4 × 7 grid of initial efficiency (60–75% LHV) and operating degradation rate (0–10 μV/hr) over the 11-year horizon at a 3% MIP gap. Trim the `efficiencies` and `op_degrads` arrays at the top of the script to run a subset. Results save to `data/heatmap/`.

Unless noted, each run solves to a 1% MIP gap (adjustable via the `gap` keyword to `run_3st_opt`/`run_3st_opt_constant`/`run_2st_opt`) and writes results to JSON via `pop_and_save` in `save_optimization.jl`. Paper results were generated on a MacBook Pro (Apple M4 Max, 36 GB RAM) using 14 threads.

## Generating figures

Once the case study JSON results exist, the plotting scripts in `plots/` regenerate the paper figures:

- `plot_price_power_april.jl`, `plot_price_series.jl`, `plot_efficiency_vs_price.jl`, `electricity_markets.jl`: run with `julia --project=. plots/<script>.jl`
- `plot_replacements.ipynb`: open in Jupyter (with an IJulia kernel) or JupyterLab
- `tornado_combined.py`, `plot_heatmap.py`: run with `python3` from the repository root; they read the JSON results produced above
- `case_study1.py`: run with `python3` from the repository root; the plotted values are entered in the script

Output figures are written to `plots/figures/`.

## Data

- `ERCOT_DAM_AVG_2014-2024.xlsx`: Hourly hub-average settlement point prices (SPP) from the ERCOT day-ahead market, 2014–2024.
- `ERCOT_DAM_PAN_2014-2024.xlsx`: Hourly panhandle-node SPP from the ERCOT day-ahead market, 2014–2024 (selected for proximity to wind generation).

Both series are replicated (concatenated with themselves) inside the run scripts to construct the 22-year study horizon.

## Changes in the revised manuscript

- **Fixed OPEX:** now 2% of total plant CAPEX per year (\$79,904/yr, `electrolyzer_struct.jl`) instead of 2% of the annualized CAPEX. OPEX is a constant in the objective, so dispatch and replacement decisions are unchanged; NPV and LCOH change.
- **LCOH:** the LCOH expression in `formulation.jl` now counts plant CAPEX as `λ_CAPEX_Plant · ϕ` (it previously omitted the capacity `ϕ`).
- **New analyses:** fixed 10-year replacement schedule vs. optimized replacement (`run_fixed_replacement.jl`), and electricity price caps (`run_pricecap.jl`).
- **Sensitivity analysis:** the tornado, two-state comparison and heatmap now use the 11-year (2014–2024) horizon; the market participation case study and fixed-replacement comparison use the 22-year horizon.
- **Code:** `run_3st_opt` and `run_3st_opt_constant` take `solve=false` to return the built model before optimizing. This is used to fix replacement decisions and to set warm starts. `run_casestudy.jl` now also runs the non-flexible cases and reads the correctly named panhandle price file.

`plot_heatmap.py` and `tornado_combined.py` have a `LEGACY_OPEX` flag. It applies the OPEX correction to result files saved before the OPEX fix; leave it `False` for results produced with the current code.

## Citing this work

If you use this code, please cite the corresponding paper (citation details to be updated upon publication).

## Contact

For questions about the code, contact the corresponding author or open an issue on this repository.

---
*This README was generated with the help of Claude (Anthropic).*

## Reference
This code accompanies the preprint:

Kiernan X. Jennings, Victor M. Zavala, and Styliani Avraamidou. "A Multi-Scale Optimization Framework for Grid-Integrated Electrolysis." arXiv preprint arXiv:2607.09512 (2026). https://doi.org/10.48550/arXiv.2607.09512

## BibTeX
```bibtex
@misc{jennings2026multi,
  title         = {{A Multi-Scale Optimization Framework for Grid-Integrated Electrolysis}},
  author        = {Jennings, Kiernan X. and Zavala, Victor M. and Avraamidou, Styliani},
  year          = {2026},
  eprint        = {2607.09512},
  archivePrefix = {arXiv},
  doi           = {10.48550/arXiv.2607.09512}
}
```

## Authors
Kiernan X. Jennings, Victor M. Zavala, and Styliani Avraamidou
