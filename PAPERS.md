# Code and results by paper

This repository supports two manuscripts built on the same model, data and core
code. The code stays in `code/` because both papers import the same modules;
this page says which scripts and outputs belong to which paper.

| Paper | Venue | Runner |
| --- | --- | --- |
| *Joint Reservation of Electric Vehicle Charging Ports: Who Benefits, and Is It Worth Delaying Confirmation?* | IEEE Transactions on Intelligent Transportation Systems | `python run_tits.py --workers 2` |
| *Where would one more charging socket help? A matching-based case study* | Sustainable Energy, Grids and Networks | `python run_casestudy.py --workers 2` |

Install the pinned environment with `python -m pip install -r requirements.txt`
on CPython 3.9. The two commands above reproduce the Python studies for their
respective papers. To regenerate the shared planning inputs from scratch, use
`python run_revised.py --submission` before the paper-specific runner.

## Shared core

| Module | Role |
| --- | --- |
| `code/revised_city_data.py` | Reads the station inventories and draws demand layouts |
| `code/revised_city_study.py` | Generalized cost, screening, exact assignment (`exact_assignment`), sequential policies |
| `code/revised_primary_cities.py` | Source-reconciled public inventories (`public_inventory`) |
| `code/manuscript_assets.py` | Numerical macros (`results/study_numbers.tex`) and table rows for both papers |
| `code/extended_city_analysis.py` | Cost decomposition and planning tables and figures for both papers |
| `data/`, `data_preparation/` | Frozen inventories, Washington street network, registry queries |

## Paper 1: IEEE T-ITS

| Manuscript item | Script | Output |
| --- | --- | --- |
| Table II, inventories | `revised_primary_cities.py`, `manuscript_assets.py` | `results/primary_city_inventory.csv`, `results/inventory_rows.tex` |
| Table III, five policies at half load | `revised_primary_cities.py` | `results/primary_city_rows.tex`, `results/primary_city_summary.csv` |
| Table IV, cost decomposition and common power | `extended_city_analysis.py` | `results/extended/component_rows.tex` |
| Table V, per-driver gains and losses, loss caps | `driver_outcomes.py` | `results/tits/driver_rows.tex`, `results/tits/driver_outcomes_summary.csv` |
| Table VI, connector restrictions and break-even delay | `submission_sensitivities.py` | `results/submission/sensitivity_city_rows.tex` |
| Fig. 4, service and saving under load; Section V-E numbers | `revised_city_study.py`, `manuscript_assets.py` | `results/load_response.pdf`, `results/study_numbers.tex` |
| Section V-F, forecast-guided booking | `revised_scarcity.py` | `results/scarcity_summary.csv` |
| Fig. 5 and Table VII, rolling-horizon dispatch | `rolling_horizon.py` | `results/tits/rolling_horizon.pdf`, `results/tits/rolling_rows.tex` |
| Table VII and Section V-G, five-minute arrival order and joint assignment | `rolling_horizon.py` | [Paired layouts](results/tits/rolling_five_minute_layouts.csv) and [policy comparisons](results/tits/rolling_five_minute_summary.csv) |
| Table VII note and Sections V-G and VI, shorter patience, energy requested by unserved drivers and break-even fallback | `rolling_patience.py` | [Paired layouts](results/tits/rolling_patience_layouts.csv) and [results by patience limit](results/tits/rolling_patience_summary.csv) |
| Table VIII, robustness; occupancy price | `rolling_horizon.py --extensions` | `results/tits/rolling_robustness_summary.csv`, `results/tits/rolling_throughput_summary.csv`, `results/tits/rolling_kappa_tuning.csv` |
| Table IX, sensitivity (without the taper row) | `revised_city_study.py` | `results/sensitivity_rows.tex` |
| Table IX, DC charging taper row | `driver_outcomes.py` | `results/tits/taper_summary.csv` |
| Section V-I, street-network distances | `road_study.py` | `results/roads/` |
| Fig. 2, the three city networks over a street basemap | `make_city_maps.m` (MATLAB) | `figures/fig_networks_basemap.pdf` |
| Fig. 3, per-driver gains and losses and caps on losses | `plot_driver_outcomes.py` | `figures/fig_driver_outcomes.pdf` |
| Section V-J, inventory classification | `access_audit.py`, `revised_public_access.py` | `results/inventory_access.csv`, `results/access_summary.csv` |
| Appendix A, weight calibration | `calibration_pareto.m` (MATLAB) | `results/extended/calibration_grid.csv` |
| Appendix B, solver checks and timings | `verify_assignment.m` (MATLAB) | `results/solver/` |

Fig. 1 is a hand-drawn illustration (`acceptable_assignment_graph.drawio`).
Details of the T-ITS analyses are in `REPRODUCE_TITS.txt`.

## Paper 2: case study

| Manuscript item | Script | Output |
| --- | --- | --- |
| Fig. 1, sockets reachable by rating and travel allowance; Section 3 numbers | `plot_power_access.py` | `figures/fig_power_access.pdf`, `results/submission/power_access_summary.csv` |
| Table 1, travel range for full service; Section 4.1 numbers | `planning_study.py`, `manuscript_assets.py` | `results/planning/feasibility.csv`, `results/planning/frontier_rows.tex`, `results/planning/thresholds.csv` |
| Fig. 2, full service by radius and the selected site | `planning_study.py`, `extended_city_analysis.py` | `results/extended/planning_decision.pdf` |
| Table 2, shortage witness | `planning_study.py`, `extended_city_analysis.py` | `results/planning/witness.json`, `results/extended/witness_rows.tex` |
| Table 3, held-out validation | `planning_study.py`, `manuscript_assets.py` | `results/planning/interventions.csv`, `results/planning/intervention_rows.tex` |
| Table 4, travel allowance | `submission_sensitivities.py` | `results/submission/sensitivity_radius_rows.tex` |
| Fig. 3, batches gaining one booking at Tivoli Square as travel limits change | `plot_radius_sensitivity.py` | `figures/fig_radius_sensitivity.pdf` |
| Section 4.4, driver origins drawn around two centres | `planning_robustness.py` | `results/submission/two_centre_planning_layouts.csv` |
| Table 5, street routing and site choice | `planning_routes.py`, `extended_city_analysis.py` | `results/planning/route_interventions.csv`, `results/extended/route_plan_rows.tex` |
| Table 6, energy delivered under a shared connection | `tivoli_power_study.py` | `results/submission/power_rows.tex`, `results/submission/power_summary.csv` |
| Section 4.6, priority for the two original Tivoli bookings | `planning_robustness.py` | `results/submission/priority_power_summary.csv` |
| Fig. 4, energy delivered against charges completed | `plot_power_tradeoff.py` | `figures/fig_power_tradeoff.pdf` |
| Street network preparation | `data_preparation/prepare_dc_roads.py` | `data/dc_road_blocks.csv.gz` |
| Registry check for Tivoli Square | archived queries | `data_preparation/tivoli_registry_2026-11-22.json` |

Details of the case-study analyses are in `REPRODUCE_SUBMISSION.txt`
(questions 1 to 3 and the section on driver origins and charging priority) and `README.pdf`.

## Figure scripts

Five scripts only draw: they read an archived summary and write a PDF, without
recomputing any experiment, drawing any random number or overwriting any
result. Running them in any order is safe and leaves `results/` unchanged, with
the single exception noted below. Each locates its input by walking up from its
own file, so it works from `code/` or from the package root.

| Script | Reads | Writes |
| --- | --- | --- |
| `plot_power_access.py` | `results/inventory_access.csv` | `figures/fig_power_access.pdf`, `results/submission/power_access_summary.csv` |
| `plot_radius_sensitivity.py` | `results/submission/sensitivity_radius_summary.csv` | `figures/fig_radius_sensitivity.pdf` |
| `plot_power_tradeoff.py` | `results/submission/power_summary.csv` | `figures/fig_power_tradeoff.pdf` |
| `plot_driver_outcomes.py` | `results/tits/driver_outcomes_summary.csv` | `figures/fig_driver_outcomes.pdf` |
| `make_city_maps.m` | `results/inventory_access.csv` | `figures/fig_networks_basemap.pdf` |

```sh
cd code
python plot_power_access.py       --out ../figures/fig_power_access.pdf
python plot_radius_sensitivity.py --out ../figures/fig_radius_sensitivity.pdf
python plot_power_tradeoff.py     --out ../figures/fig_power_tradeoff.pdf
python plot_driver_outcomes.py    --out ../figures/fig_driver_outcomes.pdf
```

Without `--out` the PDF lands in the working directory. `plot_power_access.py`
is the exception to the read-only rule: it also writes
`results/submission/power_access_summary.csv`, the six rows quoted in Section 3
of the case study, next to the inventory it read rather than next to the
working directory. It re-derives the inventory with the same filter as
`revised_primary_cities.py` and stops short of drawing if the totals no longer
match Table 2 of the case study (251 sites, 1053 sockets).

`make_city_maps.m` runs in MATLAB: open it and press Run. It needs the Mapping
Toolbox and an internet connection for the Esri street basemap; without either
it falls back to plain axes and the figure is still usable. The basemap is
third-party cartography and is credited in the manuscript caption. The script
checks its own totals against Table II of the T-ITS paper (251/1053, 168/598,
310/998) and warns if they drift.

All five emit vector PDFs with TrueType fonts (`pdf.fonttype = 42`), so none
carries a Type 3 font. Figure widths are 5.0 in for the case study (single
column) and 7.16 in for the T-ITS paper (double column).

## Checking a rerun

The runners write over the archived files in `results/`. On another machine,
numbers can differ in the last floating-point digits and figure files can
differ in their bytes; compare values rather than checksums.
`git diff --stat results/` after a run shows what changed. One known case: on street
distances, the distance-only joint policy ("Batch distance" in `results/roads/`) has
ties between equally short assignments, and a different platform can break them
differently. A rerun moved its cost figures by up to a few percent of their value;
no number quoted in either paper depends on that policy.
