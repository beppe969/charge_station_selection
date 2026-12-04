# Charging-port assignment for electric vehicles

This repository reproduces the analyses in *Cost and service trade-offs in budget-constrained electric vehicle charging-port assignment* by Luca Ambrosino, Hong T. M. Chu, Laurent El Ghaoui and Giuseppe C. Calafiore. The study compares sequential and joint booking in Washington, Chicago and Manhattan, then tests what a third charging port at Washington’s historical Tivoli Square site could deliver before drivers leave.

The analyses now support two manuscripts: *Joint Reservation of Electric Vehicle Charging Ports: Who Benefits, and Is It Worth Delaying Confirmation?* (IEEE T-ITS) and *Where would one more charging socket help? A matching-based case study* (Sustainable Energy, Grids and Networks). [PAPERS.md](PAPERS.md) maps every table and figure of each paper to its script and output. `python run_tits.py --workers 2` and `python run_casestudy.py --workers 2` regenerate the results of one paper each.

The station inventories and Washington street network are archived inputs. Driver requests, tariffs, waiting times, connector access and site power are modeled. All inputs needed to reproduce the results are included in this checkout.

## Run the submission analysis

Use 64-bit Python 3.9 in a virtual environment. The reference run used Python 3.9.7. From the repository root, install the pinned dependencies and run the following commands.

```sh
python -m pip install -r requirements.txt
python run_revised.py --workers 2 --submission
```

The runner verifies the five input checksums before computing the city comparisons, road distances, site-selection experiments and power-sharing results. It writes the numerical results to `results/` and redraws the case study’s travel-limit figure in `figures/`. The Python run uses the archived MATLAB solver timings. The calibration, synthetic experiments and independent solver checks have their own MATLAB commands in the [reproduction guide](REPRODUCE_SUBMISSION.txt).

To repeat the travel-limit, connector, booking-delay, driver-origin and power-sharing comparisons using the archived baseline results, run

```sh
python code/submission_sensitivities.py
python code/tivoli_power_study.py
python code/planning_robustness.py
```

## Find a result

| Question | Output |
| --- | --- |
| How much does joint booking save for the same drivers in each city? | [City policy comparisons](results/primary_city_summary.csv) and [cost components](results/extended/city_cost_components.csv) |
| What changes with connector restrictions, and how long can confirmation wait before the savings disappear? | [Connector and delay results by city](results/submission/sensitivity_city_summary.csv) |
| How often does another Washington port help as travel allowances change? | [Travel-limit results](results/submission/sensitivity_radius_summary.csv) and [all candidate sites](results/submission/sensitivity_radius_candidates.csv) |
| Where does an extra socket help when requests originate around two centres? | [Unserved drivers and sites that could help, by batch](results/submission/two_centre_planning_layouts.csv) |
| How much electricity can the Tivoli Square ports deliver by departure? | [Equal sharing at each connection rating](results/submission/power_summary.csv) and [priority for the two original bookings](results/submission/priority_power_summary.csv) |

For example, across the 96 Washington test batches, two ports on a 14.4-kilowatt connection completed an average of 1.73 charges within six hours. Three ports sharing that connection equally completed 1.22, even though they delivered more energy. On a 21.6-kilowatt connection, three ports completed 1.92. These are simulations with simultaneous plug-in. The historical inventory and the later check on the site’s listing are documented in the [provenance note](data_preparation/inventory_provenance.txt).

## Check the files

The release includes a SHA-256 (Secure Hash Algorithm, 256-bit) manifest. On a fresh checkout, run `shasum -a 256 -c SHA256SUMS.txt` on macOS or `sha256sum -c SHA256SUMS.txt` on Linux. The command checks the files exactly as distributed. When comparing a new run, use the numerical summaries in the reproduction guide. Figure creation dates and machine-specific solver timings can differ.

The [detailed guide](REPRODUCE_SUBMISSION.txt) describes the random seeds, scenarios, output columns and MATLAB commands. The [baseline technical guide](README.pdf) documents the inventory reconciliation, road network and solver benchmarks. The earlier study’s plots are in [figures](figures/), and the revised paper’s plots and tables are in [results](results/). The original release identifies the project code license as MIT. The archived data retain their source terms, and third-party code retains its attribution.

## Analyses for the IEEE T-ITS version

Run `python run_tits.py --workers 2` to reproduce the Python studies and Figure 3. The [T-ITS guide](REPRODUCE_TITS.txt) covers per-driver outcomes, charging taper, dispatch over time, fast-port occupancy prices and sensitivity checks. Table VII compares immediate booking with joint booking and with drivers choosing ports in arrival order every five minutes. The [paired results](results/tits/rolling_five_minute_summary.csv) report differences in service and cost for a common dispatch interval.

At the busiest Washington arrival rate, `python code/rolling_patience.py --workers 2` reproduces the comparison with 15 or 30 minutes of patience. It also reports how much energy the drivers who missed out had requested and the value of a missed booking at which the two five-minute rules cost the same. See the [results by patience limit](results/tits/rolling_patience_summary.csv).

## Redraw the manuscript figures

Five scripts in `code/` redraw figures of the two manuscripts from the archived summaries in `results/`. They only read and draw: no experiment is recomputed and no result is overwritten, so they can be run in any order. `plot_power_access.py`, `plot_radius_sensitivity.py` and `plot_power_tradeoff.py` produce Figures 1, 3 and 4 of the case study; `plot_driver_outcomes.py` and the MATLAB script `make_city_maps.m` produce the per-driver outcome panels and the three city networks of the T-ITS version. PDFs go to `figures/`.

```sh
cd code
python plot_power_access.py --out ../figures/fig_power_access.pdf
```

[PAPERS.md](PAPERS.md) lists what each one reads and writes, and the two reproduction guides describe them alongside the analyses they illustrate.
