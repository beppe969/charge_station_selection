"""Who gains and who loses from joint reservation, and what a loss cap leaves.

Draws the two-panel figure of Section V-C from the summary that
driver_outcomes.py writes. Nothing is hard-coded: every number comes from
results/tits/driver_outcomes_summary.csv, so the figure follows the data if
the study is re-run.

    python plot_driver_outcomes.py
    python plot_driver_outcomes.py --summary ../results/tits/driver_outcomes_summary.csv

Left panel: the spread of the per-driver cost change, positive when the
driver pays less under joint reservation than under sequential booking.
Right panel: the same-driver saving that survives when no driver is allowed
to lose more than a given amount. The zero-cap point is exactly zero, which
is Proposition 2 seen in the data.
"""

import argparse
from pathlib import Path

import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,      # IEEE rejects Type 3 fonts
    "font.family": "serif", "font.size": 8,
    "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
})
import matplotlib.pyplot as plt  # noqa: E402

LABEL = {"Washington": "Washington DC", "Chicago": "Chicago",
         "Manhattan": "Manhattan"}
COLOUR = {"Washington": "#2b6ca3", "Chicago": "#d1562c", "Manhattan": "#4f8a3d"}
CAPS = [(0, "noloss"), (2, "cap2"), (5, "cap5"), (10, "cap10"), (20, "cap20")]


def default_summary():
    """results/tits/driver_outcomes_summary.csv, wherever this file sits."""
    here = Path(__file__).resolve().parent
    for folder in (here, *tuple(here.parents)[:4]):
        for rel in ("results/tits/driver_outcomes_summary.csv",
                    "driver_outcomes_summary.csv"):
            candidate = folder / rel
            if candidate.is_file():
                return candidate
    raise SystemExit(
        "Could not find driver_outcomes_summary.csv. Run driver_outcomes.py "
        "first, or pass --summary with the path.")


def spread_panel(ax, rows):
    """Per-driver cost change: 5th-95th percentile, mean loss, mean gain."""
    ypos = range(len(rows) - 1, -1, -1)
    for y, (_, r) in zip(ypos, rows.iterrows()):
        colour = COLOUR[r.city]
        ax.plot([r.gain_p5, r.gain_p95], [y, y], color=colour, lw=1.4,
                solid_capstyle="butt", zorder=2)
        ax.plot([r.gain_p5, r.gain_p95], [y, y], "|", color=colour, ms=6,
                mew=1.2, zorder=3)
        ax.plot([-r.loss_given_worse, r.gain_given_better], [y, y], "o",
                color=colour, ms=4.0, mfc="white", mew=1.1, zorder=4)
        ax.plot([r.gain_p50], [y], "D", color=colour, ms=3.4, zorder=5)
        ax.text(r.gain_p95 + 3, y + 0.22, f"{r.better:.0f}% gain",
                fontsize=6.3, va="center")
        ax.text(r.gain_p5 - 3, y - 0.26, f"{r.worse:.0f}% lose",
                fontsize=6.3, va="center", ha="right")

    ax.axvline(0, color="0.4", lw=0.6, ls=":", zorder=1)
    ax.set_yticks(list(ypos))
    ax.set_yticklabels([LABEL[c] for c in rows.city])
    ax.set_xlabel(r"per-driver cost change under joint reservation [\$]")
    span = max(rows.gain_p95.max(), -rows.gain_p5.min())
    ax.set_xlim(-1.75 * span, 1.55 * span)
    ax.set_ylim(-0.75, len(rows) + 0.05)
    ax.set_title("(a) Who gains and who loses", pad=4)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
    handles = [
        plt.Line2D([], [], color="0.3", lw=1.4, label="5th–95th percentile"),
        plt.Line2D([], [], color="0.3", marker="o", ls="", mfc="white", mew=1.1,
                   ms=4, label="mean loss / mean gain"),
        plt.Line2D([], [], color="0.3", marker="D", ls="", ms=3.4, label="median"),
    ]
    ax.legend(handles=handles, loc="upper left", frameon=False,
              handletextpad=0.4, borderpad=0.1, labelspacing=0.25)


def cap_panel(ax, rows):
    """Same-driver saving against the cap imposed on any single driver's loss."""
    xs = list(range(len(CAPS) + 1))
    for _, r in rows.iterrows():
        colour = COLOUR[r.city]
        capped = [r[f"{key}_saving_pct"] for _, key in CAPS]
        ax.plot(xs[:-1], capped, "-o", color=colour, lw=1.1, ms=3.2,
                label=LABEL[r.city])
        # dotted, because nothing is measured between the largest cap and none
        ax.plot(xs[-2:], [capped[-1], r.joint_saving_pct], ":", color=colour, lw=1.1)
        ax.plot(xs[-1], r.joint_saving_pct, "o", color=colour, ms=4.2)

    ax.set_xticks(xs)
    ax.set_xticklabels([str(c) for c, _ in CAPS] + ["no cap"])
    ax.set_xlabel(r"cap on any individual driver's loss [\$]")
    ax.set_ylabel("same-driver saving [%]")   # a literal % needs no escape here
    ax.set_title("(b) What a loss cap leaves of the saving", pad=4)
    ax.set_ylim(-0.3, 1.08 * rows.joint_saving_pct.max())
    ax.legend(loc="upper left", frameon=False, handletextpad=0.4,
              borderpad=0.1, labelspacing=0.25)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("fig_driver_outcomes.pdf"))
    args = ap.parse_args()

    path = args.summary or default_summary()
    rows = pd.read_csv(path)
    order = [c for c in ("Washington", "Chicago", "Manhattan") if c in set(rows.city)]
    rows = rows.set_index("city").loc[order].reset_index()

    fig, (left, right) = plt.subplots(1, 2, figsize=(7.16, 2.5))
    spread_panel(left, rows)
    cap_panel(right, rows)
    fig.tight_layout(pad=0.4, w_pad=1.6)
    fig.savefig(args.out, metadata={"CreationDate": None})

    print(f"read {path}")
    for _, r in rows.iterrows():
        print(f"  {r.city:<11s} {r.worse:5.1f}% lose, {r.better:5.1f}% gain, "
              f"mean loss ${r.loss_given_worse:5.2f}, mean gain ${r.gain_given_better:5.2f}, "
              f"saving {r.joint_saving_pct:.2f}% uncapped, "
              f"{r.cap5_saving_pct:.2f}% under a $5 cap")
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
