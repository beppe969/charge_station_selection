"""Reproduce the high-demand Washington comparison in Sections V-G and VI.

Run from the package root with: python code/rolling_patience.py --workers 2
"""

import argparse
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

from rolling_horizon import ARRIVAL_ORDER, FALLBACK, OUT, PATIENCE, RATES, instance, simulate


LOAD = "saturated"
JOINT = "Batch 5 min"
POLICIES = (("Immediate", None), (ARRIVAL_ORDER, 5), (JOINT, 5))


def run_layout(layout):
    data = instance(layout, LOAD)
    requested_kwh = data["q"].sum()
    rows = []
    for patience in (PATIENCE, 15.0):
        for policy, window in POLICIES:
            result = simulate(data, window, patience=patience, arrival_order=(policy == ARRIVAL_ORDER))
            rows.append({
                "arrivals_per_min": RATES[LOAD],
                "layout": layout,
                "patience_min": patience,
                "policy": policy,
                "requests": result["requests"],
                "lost": result["lost"],
                "requested_kwh": requested_kwh,
                "served_kwh": result["served_kwh"],
                "served_total_usd": result["served_total_usd"],
            })
    return rows


def summarize(layouts):
    rows = []
    for patience, group in layouts.groupby("patience_min", sort=False):
        measures = ["requests", "lost", "requested_kwh", "served_kwh", "served_total_usd"]
        totals = group.groupby("policy")[measures].sum()
        missed_share = totals.lost / totals.requests
        service_pct = 100 * (1 - missed_share)
        missed_kwh = (totals.requested_kwh - totals.served_kwh) / totals.lost.where(totals.lost > 0)
        # A policy's cost per request at fallback h is booked cost per request + h * missed share.
        booked_cost = totals.served_total_usd / totals.requests
        fleet_cost = booked_cost + FALLBACK * missed_share
        missed_share_difference = missed_share[JOINT] - missed_share[ARRIVAL_ORDER]
        break_even = None
        if missed_share_difference != 0:
            break_even = (booked_cost[ARRIVAL_ORDER] - booked_cost[JOINT]) / missed_share_difference
        rows.append({
            "arrivals_per_min": RATES[LOAD],
            "patience_min": patience,
            "layouts": group.layout.nunique(),
            "immediate_service_pct": service_pct["Immediate"],
            "arrival_order_service_pct": service_pct[ARRIVAL_ORDER],
            "joint_service_pct": service_pct[JOINT],
            "arrival_order_mean_unserved_request_kwh": missed_kwh[ARRIVAL_ORDER],
            "joint_mean_unserved_request_kwh": missed_kwh[JOINT],
            "fallback_usd": FALLBACK,
            "arrival_order_cost_per_request_usd": fleet_cost[ARRIVAL_ORDER],
            "joint_cost_per_request_usd": fleet_cost[JOINT],
            "break_even_fallback_usd": break_even,
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--layouts", type=int, default=30)
    args = parser.parse_args()
    if min(args.workers, args.layouts) < 1:
        parser.error("--workers and --layouts must both be positive")
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        layouts = pd.DataFrame([row for rows in executor.map(run_layout, range(args.layouts)) for row in rows])
    summary = summarize(layouts)
    OUT.mkdir(parents=True, exist_ok=True)
    layouts.to_csv(OUT / "rolling_patience_layouts.csv", index=False, float_format="%.15g")
    summary.to_csv(OUT / "rolling_patience_summary.csv", index=False, float_format="%.12g")
    print(summary.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
