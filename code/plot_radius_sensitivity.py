"""Where the extra socket helps, as the travel allowance changes.

Draws the breakdown behind Table 4 from the summary that
submission_sensitivities.py writes. Every number comes from
results/submission/sensitivity_radius_summary.csv.

    python plot_radius_sensitivity.py
    python plot_radius_sensitivity.py --summary ../results/submission/sensitivity_radius_summary.csv

Each bar splits the held-out batches three ways: those already fully served
before any expansion, so with no shortage to repair; those whose shortage the
selected site repairs; and those that stay short. The open marker is the best
any of the candidate sites achieves, chosen after seeing the outcomes, so the
gap between it and the shaded segment is what the selection gives up.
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

ALREADY = "0.78"       # batches with nothing to repair
REPAIRED = "#d1562c"   # batches the selected site repairs
SHORT = "0.93"         # batches that stay short


def default_summary():
    here = Path(__file__).resolve().parent
    for folder in [here, *here.parents[:4]]:
        for rel in ("results/submission/sensitivity_radius_summary.csv",
                    "sensitivity_radius_summary.csv"):
            candidate = folder / rel
            if candidate.is_file():
                return candidate
    raise SystemExit(
        "Could not find sensitivity_radius_summary.csv. Run "
        "submission_sensitivities.py first, or pass --summary with the path.")


def label(value):
    """2.0 -> '2.0 km', 'Mixed' -> 'mixed'."""
    try:
        return f"{float(value):.1f} km"
    except ValueError:
        return str(value).lower()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("fig_radius_sensitivity.pdf"))
    args = ap.parse_args()

    path = args.summary or default_summary()
    rows = pd.read_csv(path)
    n = rows.batches.to_numpy()
    full = rows.baseline_full.to_numpy()
    fixed = rows.target_improved.to_numpy()
    best = rows.best_improved.to_numpy()
    short = n - full - fixed
    x = np.arange(len(rows))

    fig, ax = plt.subplots(figsize=(5.0, 3.2))

    ax.bar(x, full, color=ALREADY, edgecolor="white", linewidth=0.6,
           label="already fully served", zorder=2)
    ax.bar(x, fixed, bottom=full, color=REPAIRED, edgecolor="white",
           linewidth=0.6, label="shortage repaired by the selected site", zorder=2)
    ax.bar(x, short, bottom=full + fixed, color=SHORT, edgecolor="white",
           linewidth=0.6, label="still short", zorder=2)

    # best of the candidate sites, chosen with hindsight
    for xi, f, b in zip(x, full, best):
        ax.plot([xi - 0.34, xi + 0.34], [f + b, f + b], color="0.15",
                lw=1.0, ls=(0, (3, 2)), zorder=4,
                label="best of 245 sites, in hindsight" if xi == 0 else None)

    # count of repaired batches: inside the segment when it is tall enough,
    # just above the bar when it is a sliver
    for xi, f, fx, sh in zip(x, full, fixed, short):
        if fx >= 8:
            ax.text(xi, f + fx / 2, str(int(fx)), ha="center", va="center",
                    fontsize=8.5, color="white", zorder=5)
        elif fx > 0:
            ax.text(xi, f + fx + sh + 1.5, str(int(fx)), ha="center", va="bottom",
                    fontsize=8.5, color=REPAIRED, zorder=5)

    ax.set_xticks(x)
    ax.set_xticklabels([label(v) for v in rows.travel_limit_km])
    ax.set_xlabel("straight-line travel allowance")
    ax.set_ylabel(f"held-out batches (of {int(n[0])})")
    ax.set_ylim(0, n[0] * 1.02)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2,
              frameon=False, handletextpad=0.6, columnspacing=1.4,
              labelspacing=0.3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    fig.tight_layout(pad=0.3)
    fig.savefig(args.out, bbox_inches="tight")

    print(f"read {path}")
    for _, r in rows.iterrows():
        tied = "" if r.n_sites_tied_for_best == 1 else \
               f"  ({int(r.n_sites_tied_for_best)} sites tied)"
        print(f"  {label(r.travel_limit_km):>8s}: {int(r.baseline_full):2d} already full, "
              f"{int(r.target_improved):2d} repaired by the selected site, "
              f"best {int(r.best_improved):2d}{tied}")
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
