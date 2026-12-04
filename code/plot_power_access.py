"""What the travel allowance actually rations: fast charging, not charging.

The acceptable set of Section 2 admits a pair when the socket is within the
driver's travel allowance AND its rating meets the driver's power
requirement. This script separates the two conditions on the curated
Washington inventory and shows that in this network they bind very
differently.

    python plot_power_access.py
    python plot_power_access.py --city Washington --inventory ../results/inventory_access.csv

For each site it counts the sockets reachable within a straight-line
allowance, once among all sockets whose rating is Level 2 or better and once
among the DC fast sockets alone. Distances use the local equirectangular
projection the rest of the study uses.

Records are filtered exactly as revised_primary_cities.py filters them,

    classification == "public_only"  AND  within_source_count == True

and sites are distinct coordinates with their port counts summed, so the
totals printed to the console must reproduce Table 2. The script checks this
and says so.

Writes results/submission/power_access_summary.csv and fig_power_access.pdf.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
})
import matplotlib.pyplot as plt  # noqa: E402

ALLOWANCES = (2.0, 2.5, 3.0)          # as in the radius sensitivity of Table 4
EXPECTED = {"Washington": (251, 1053), "Chicago": (168, 598),
            "Manhattan": (310, 998)}   # Table 2

SLOW = "#2b6ca3"      # any socket of Level 2 rating or better
FAST = "#d1562c"      # DC fast sockets alone


def locate_inventory():
    """results/inventory_access.csv, wherever this file sits."""
    here = Path(__file__).resolve().parent
    for folder in (here, *tuple(here.parents)[:4]):
        for rel in ("results/inventory_access.csv", "inventory_access.csv"):
            candidate = folder / rel
            if candidate.is_file():
                return candidate
    raise SystemExit(
        "Could not find results/inventory_access.csv. Pass --inventory with "
        "the path, or put this script inside the replication package.")


def sites_of(path, city):
    """Distinct coordinates with port counts summed, the curated records only."""
    table = pd.read_csv(path)
    keep = ((table.classification == "public_only")
            & (table.within_source_count.astype(str).str.lower() == "true")
            & (table.city == city))
    rows = table[keep].dropna(subset=["latitude", "longitude"])
    sites = rows.groupby(["latitude", "longitude"], as_index=False).agg(
        lvl1=("lvl1", "sum"), lvl2=("lvl2", "sum"), dcfast=("dcfast", "sum"))
    sites["ports"] = sites.lvl1 + sites.lvl2 + sites.dcfast
    return sites[sites.ports > 0].reset_index(drop=True)


def distances_km(sites):
    """Local equirectangular projection, then straight-line distances."""
    lat = sites.latitude.to_numpy()
    lon = sites.longitude.to_numpy()
    lat0 = lat.mean()
    north = (lat - lat0) * 110.574
    east = (lon - lon.mean()) * 111.320 * np.cos(np.radians(lat0))
    return np.hypot(east[:, None] - east[None, :], north[:, None] - north[None, :])


def reach(dist, capacity, allowance):
    """Sockets of the given kind within the allowance of each site."""
    return (dist <= allowance) @ capacity


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--city", default="Washington")
    ap.add_argument("--inventory", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("fig_power_access.pdf"))
    ap.add_argument("--summary", type=Path, default=None,
                    help="default: results/submission/ beside the inventory")
    args = ap.parse_args()

    path = args.inventory or locate_inventory()
    # Anchor the summary to the package, not to the working directory, so that
    # running this from code/ does not create code/results/submission/.
    if args.summary is None:
        args.summary = (path.parent.parent / "results" / "submission"
                        / "power_access_summary.csv")
    sites = sites_of(path, args.city)
    dist = distances_km(sites)

    # Capitalised as in the manuscript text ("Level 2", "DC fast").
    kinds = (("Level 2 or better", (sites.lvl2 + sites.dcfast).to_numpy(), SLOW, "o"),
             ("DC fast", sites.dcfast.to_numpy(), FAST, "s"))

    # ------------------------------------------------------------- the data
    records, curves = [], {}
    for label, capacity, colour, marker in kinds:
        stats = []
        for allowance in ALLOWANCES:
            got = reach(dist, capacity, allowance)
            p25, p50, p75 = np.percentile(got, [25, 50, 75])
            stats.append((p25, p50, p75, int((got == 0).sum())))
            records.append(dict(city=args.city, socket_class=label,
                                travel_limit_km=allowance,
                                sockets_in_city=int(capacity.sum()),
                                reachable_p25=p25, reachable_median=p50,
                                reachable_p75=p75,
                                sites_with_none=int((got == 0).sum()),
                                sites=len(sites)))
        curves[label] = (np.array(stats), capacity.sum(), colour, marker)

    args.summary.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(records).to_csv(args.summary, index=False)

    # ----------------------------------------------------------- the figure
    x = np.arange(len(ALLOWANCES))
    fig, ax = plt.subplots(figsize=(5.0, 3.1))

    for label, (stats, total, colour, marker) in curves.items():
        p25, p50, p75, none = stats.T
        ax.fill_between(x, np.maximum(p25, 3.0), p75, color=colour, alpha=0.16,
                        linewidth=0, zorder=2)
        ax.plot(x, p50, "-", color=colour, lw=1.2, zorder=3)
        ax.plot(x, p50, marker, color=colour, ms=5.5, mec="white", mew=0.8,
                label=f"{label} ({int(total)} citywide)", zorder=4)
        ax.axhline(total, color=colour, lw=0.7, ls=(0, (4, 3)), alpha=0.55, zorder=1)

    # the sites from which no fast socket is reachable at all
    fast_stats = curves["DC fast"][0]
    for xi, (_, median, _, none) in zip(x, fast_stats):
        if none:
            ax.annotate(f"{int(none)} sites\nwith none",
                        (xi, median), textcoords="offset points",
                        xytext=(0, -11), ha="center", va="top",
                        fontsize=6.8, color=FAST, linespacing=1.25, zorder=5)

    ax.set_yscale("log")
    ax.set_ylim(3, 2000)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{a:.1f} km" for a in ALLOWANCES])
    ax.set_xlim(-0.35, len(ALLOWANCES) - 0.65)
    ax.set_xlabel("straight-line travel allowance")
    ax.set_ylabel("sockets reachable from a site")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2,
              frameon=False, handletextpad=0.5, columnspacing=1.6,
              labelspacing=0.3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    fig.tight_layout(pad=0.3)
    fig.savefig(args.out, bbox_inches="tight")

    # ---------------------------------------------------------- the console
    want = EXPECTED.get(args.city)
    got = (len(sites), int(sites.ports.sum()))
    flag = "" if want is None else ("   ok" if got == want
                                    else f"   <-- Table 2 expects {want}")
    print(f"read {path}")
    print(f"{args.city}: {got[0]} sites, {got[1]} sockets "
          f"({int(sites.lvl1.sum())} level 1, {int(sites.lvl2.sum())} level 2, "
          f"{int(sites.dcfast.sum())} DC fast){flag}")
    for label, (stats, total, _, _) in curves.items():
        print(f"  {label:<18s} {int(total):5d} in the city")
        for allowance, (p25, p50, p75, none) in zip(ALLOWANCES, stats):
            print(f"    {allowance:.1f} km: median {p50:6.0f} reachable "
                  f"(IQR {p25:.0f}-{p75:.0f}), {int(none):3d} sites with none")
    print(f"written {args.summary} and {args.out}")


if __name__ == "__main__":
    main()
