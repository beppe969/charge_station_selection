"""Reproduce the demand-geography and charging-priority checks for Washington.

Run python code/planning_robustness.py from the package root. The geography
check reuses the 96 original test batches and changes only the origins. The
priority calculation uses the saved requests of the drivers booked at Tivoli.
"""

import json
from dataclasses import replace

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

import planning_study as planning
from revised_city_data import draw_positions, load_city
from tivoli_power_study import PORT_KW, RESULTS, WINDOWS


def two_centre_layouts(design):
    city = load_city("Washington")
    ports, _ = planning.port_inventory(city.levels)
    candidates = np.flatnonzero(city.levels[:, 1] > 0)
    records = []
    for batch in range(design["test_layouts"]):
        original = planning.draw(city, 3, batch)
        rng = np.random.default_rng([planning.SEED, 3, batch, 2])
        origins = draw_positions(city, len(original.xy), rng, multicentre=True)
        layout = replace(original, xy=origins, distance=cdist(origins, city.xy))
        offers = planning.admissible(layout, planning.DESIGN_RADIUS)
        chosen = planning.match(offers, ports)
        unserved = np.flatnonzero(chosen < 0)
        _, reachable = planning.hall_witness(offers, chosen, ports, unserved)
        records.append(dict(
            layout=batch,
            requests=len(origins),
            unserved=len(unserved),
            drivers_without_an_offer=np.count_nonzero(~offers.any(axis=1)),
            candidates_helping=np.count_nonzero(reachable[candidates]),
            tivoli_gain=int(reachable[design["target"]]),
            comparison_gain=int(reachable[design["control"]]),
        ))
    return pd.DataFrame(records)


def priority_summary(sessions):
    # The replay retains the same drivers under the two three-socket scenarios.
    bookings = sessions[sessions.case == "Three, shared"]
    records = []
    for batch, group in bookings.groupby("layout"):
        original = group.loc[group.incumbent, "request_kwh"].to_numpy()
        extra = group.loc[~group.incumbent, "request_kwh"].to_numpy()
        if len(original) != 2 or len(extra) > 1:
            raise ValueError(f"Unexpected Tivoli booking pattern in batch {batch}")
        for hours in WINDOWS:
            original_energy = np.minimum(original, PORT_KW * hours)
            # The third socket has access to 7.2 kW after the first original
            # booking finishes. All customers have the same departure window.
            extra_energy = np.minimum(extra, max(0, PORT_KW * hours - original.min()))
            extra_finished = np.count_nonzero(extra_energy >= extra)
            records.append(dict(
                window_h=hours,
                layout=batch,
                completed=np.count_nonzero(original_energy >= original) + extra_finished,
                delivered_kwh=original_energy.sum() + extra_energy.sum(),
                extra_finished=extra_finished,
            ))
    return pd.DataFrame(records).groupby("window_h", as_index=False).agg(
        batches=("layout", "size"),
        mean_completed=("completed", "mean"),
        mean_delivered_kwh=("delivered_kwh", "mean"),
        third_drivers_finished=("extra_finished", "sum"),
    )


def main():
    design = json.loads((RESULTS / "planning" / "study.json").read_text())
    output = RESULTS / "submission"
    sessions = pd.read_csv(output / "power_sessions.csv")
    geography = two_centre_layouts(design)
    priority = priority_summary(sessions)
    geography.to_csv(output / "two_centre_planning_layouts.csv", index=False)
    priority.to_csv(output / "priority_power_summary.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
