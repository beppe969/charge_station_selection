"""Energy delivered against charges completed at Tivoli Square.

Draws the trade-off behind Table 6 from the summary that tivoli_power_study.py
writes. Every number comes from results/submission/power_summary.csv, so the
figure follows the data if the study is re-run.

    python plot_power_tradeoff.py
    python plot_power_tradeoff.py --summary ../results/submission/power_summary.csv

Each configuration traces a path as the departure window grows from four to
eight hours. Reading the plot: a point up and to the left of another delivers
more energy but finishes fewer charges, up and to the right delivers more of
both. The third socket behind the existing 14.4 kW connection moves up and to
the left at six hours; the upgraded connection moves up and to the right.
"""

import argparse
from pathlib import Path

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

STYLE = {
    "Two ports":       dict(colour="#2b6ca3", marker="o", label="2 sockets, 14.4 kW",
                            off=(7, -10), ha="left"),
    "Three, shared":   dict(colour="#d1562c", marker="s", label="3 sockets, 14.4 kW",
                            off=(8, -3), ha="left"),
    "Three, upgraded": dict(colour="#4f8a3d", marker="^", label="3 sockets, 21.6 kW",
                            off=(-7, 7), ha="right"),
}
ORDER = ["Two ports", "Three, shared", "Three, upgraded"]


def default_summary():
    """results/submission/power_summary.csv, wherever this file sits."""
    here = Path(__file__).resolve().parent
    for folder in (here, *tuple(here.parents)[:4]):
        for rel in ("results/submission/power_summary.csv", "power_summary.csv"):
            candidate = folder / rel
            if candidate.is_file():
                return candidate
    raise SystemExit(
        "Could not find power_summary.csv. Run tivoli_power_study.py first, "
        "or pass --summary with the path.")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("fig_power_tradeoff.pdf"))
    args = ap.parse_args()

    path = args.summary or default_summary()
    rows = pd.read_csv(path).sort_values("window_h")

    fig, ax = plt.subplots(figsize=(5.0, 3.5))      # text width of the manuscript

    for case in ORDER:
        d = rows[rows.case == case]
        s = STYLE[case]
        ax.plot(d.mean_completed, d.mean_kwh, "-", color=s["colour"],
                lw=1.1, alpha=0.8, zorder=2)
        ax.plot(d.mean_completed, d.mean_kwh, s["marker"], color=s["colour"],
                ms=5.5, mec="white", mew=0.8, label=s["label"], zorder=3)
        for _, r in d.iterrows():
            ax.annotate(f"{int(r.window_h)} h",
                        (r.mean_completed, r.mean_kwh),
                        textcoords="offset points", xytext=s["off"],
                        ha=s["ha"], fontsize=7, color=s["colour"], zorder=4)

    # the six-hour comparison quoted in the text
    base = rows[(rows.case == "Two ports") & (rows.window_h == 6)].iloc[0]
    shared = rows[(rows.case == "Three, shared") & (rows.window_h == 6)].iloc[0]
    ax.annotate("", xytext=(base.mean_completed, base.mean_kwh),
                xy=(shared.mean_completed, shared.mean_kwh),
                arrowprops=dict(arrowstyle="-|>", color="0.45", lw=0.9,
                                shrinkA=8, shrinkB=8), zorder=1)
    ax.text(0.03, 0.965,
            "adding the third socket, at 6 h:\n"
            f"{shared.change_delivered_kwh:+.1f} kWh, "
            f"{shared.change_completed:+.2f} charges".replace("-", "\u2212"),
            transform=ax.transAxes, va="top", ha="left",
            fontsize=7.5, color="0.3", linespacing=1.3, zorder=4)

    ax.set_xlabel("mean requests completed in full, per batch")
    ax.set_ylabel("mean energy delivered [kWh per batch]")
    ax.set_xlim(-0.08, 2.95)
    ax.legend(loc="lower right", frameon=False, handletextpad=0.5,
              borderpad=0.2, labelspacing=0.3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    fig.tight_layout(pad=0.3)
    fig.savefig(args.out)

    print(f"read {path}")
    for case in ORDER:
        d = rows[rows.case == case]
        pairs = ", ".join(f"{int(r.window_h)}h: {r.mean_completed:.2f} charges,"
                          f" {r.mean_kwh:.1f} kWh" for _, r in d.iterrows())
        print(f"  {case:<16s} {pairs}")
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
