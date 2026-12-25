"""Generate the manuscript figures from the archived CSV files only."""
import csv
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[2] / "tmp" / "mpl"))
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from crossover import rmse
from simulate import BUDGETS, DATA, METHODS

FIG = DATA.parent / "figures"
FIG.mkdir(exist_ok=True)
DARK, TEAL, RUST, BLUE = "#162e43", "#007c78", "#c45228", "#365aac"
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": "#a6b6c3", "text.color": DARK,
                     "xtick.color": DARK, "ytick.color": DARK, "axes.labelcolor": DARK,
                     "axes.titleweight": "bold", "axes.titlelocation": "left", "pdf.fonttype": 42})
NAMES = dict(zip(METHODS, ["Inverse decoder", "Local + tilted", "Controlled SWAP",
                          "Bell syndromes", "Pauli shadows", "Matched axes",
                          "Tomography", "Hybrid", "Two sources", "Repeated XYZ"]))


def read(name):
    with (DATA / (name + ".csv")).open() as source:
        return list(csv.DictReader(source))


def series(rows, case, key="reject", profile="snapshot"):
    return np.array([float(row[key]) for row in rows
                     if row["case"] == case and row["profile"] == profile])


def panel(name):
    rows = read(name)
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.47, 1.88))
    fig.subplots_adjust(left=.064, right=.98, bottom=.23, top=.78, wspace=.31)
    a.set_title("Detecting the population change", fontsize=9, pad=9)
    b.set_title("Detecting the added coherence" if name == "paired" else
                "Confirming proximity when equal", fontsize=9, pad=9)
    for ax in [a, b]:
        ax.set_xscale("log", base=2)
        ax.set_xticks(BUDGETS[:8:2] + [BUDGETS[-1]],
                      ["3.8k", "15k", "60k", "242k", "1.94M"], fontsize=7)
        ax.set_yticks([0, .5, 1])
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.set_ylim(-.055, 1.055)
        ax.tick_params(length=0, pad=3)
        ax.grid(axis="y", color="#d8e4e9", lw=.7)
        ax.set_xlabel("Total circuit executions", fontsize=8, labelpad=3)
    for profile, color, linestyle, label in [("ideal", BLUE, "--", "Ideal"),
                                             ("snapshot", TEAL, "-", "IBM model")]:
        for ax, case, key in [(a, "different", "reject"),
                              (b, "coherence", "reject") if name == "paired"
                              else (b, "same", "close")]:
            ax.plot(BUDGETS, series(rows, case, key, profile), linestyle, c=color, lw=1.7,
                    label=label, marker="o" if profile == "snapshot" else None, ms=3)
    a.plot(BUDGETS, series(rows, "different", "masked"), ":", lw=2.1,
           color=RUST, label="IBM model with one block masked")
    fig.legend(*a.get_legend_handles_labels(), loc="upper center", frameon=False, ncol=3,
               fontsize=8, bbox_to_anchor=(.5, 1.046))
    fig.savefig(FIG / (name + ".pdf"), bbox_inches="tight", pad_inches=.035)
    plt.close(fig)


def crossover():
    data = [row for row in read("crossover") if row["profile"] == "snapshot"]
    fig, ax = plt.subplots(figsize=(6.43, 2.48))
    shots = np.geomspace(1000, 2000000, 400)
    for row, color, label in zip(data, (RUST, BLUE, TEAL),
                                 ("Routed SWAP", "Adjacent SWAP", "Local shadows")):
        ax.loglog(shots, rmse(row, shots), color=color, lw=2, label=label)
    for row, color, dy in zip(data[:2], (RUST, BLUE), (22, 23)):
        root = max(np.roots([float(row["bias"])**2 - float(data[2]["bias"])**2,
                             float(row["leading"]) - float(data[2]["leading"]),
                             -float(data[2]["interaction"])]))
        y = rmse(row, root)
        ax.scatter([root], [y], c=color, s=28, zorder=5, edgecolor="white", linewidth=.7)
        ax.annotate(f"{root:,.0f}", (root, y), xytext=(16, dy), textcoords="offset points",
                    color=color, weight="bold", arrowprops=dict(arrowstyle="-", color=color))
    ax.legend(frameon=False, ncol=3, loc="upper right")
    ax.grid(which="major", lw=.6, color="#d8e4e9")
    ax.set_xlabel("Shots per register")
    ax.set_ylabel("RMSE against 0.25")
    ax.set_xticks([1e3, 1e4, 1e5, 1e6], ["1,000", "10,000", "100,000", "1,000,000"])
    ax.set_yticks([.001, .002, .005, .01, .02, .05], [".001", ".002", ".005", ".010", ".020", ".050"])
    ax.tick_params(which="both", length=0)
    fig.tight_layout(pad=.35)
    fig.savefig(FIG / "crossover.pdf")
    fig.savefig(FIG / "crossover.png", dpi=200)
    plt.close(fig)


def comparison():
    order = ["inverse", "destructive", "hybrid", "repeat", "matched", "stabilizers",
             "shadows", "tomography", "controlled", "paired"]
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.1), sharey=True)
    fig.subplots_adjust(left=.19, right=.985, bottom=.16, top=.8, wspace=.11)
    profiles = ["ideal", "readout", "ecr", "snapshot"]
    for j, (ax, key, title) in enumerate(zip(axes, ["reject", "masked"],
                                             ["Ordinary operation", "One block masked"])):
        arr = []
        for name in order:
            rows = read(name)
            values = []
            for profile in profiles:
                indices = np.flatnonzero(series(rows, "different", key, profile) >= .90)
                values.append(BUDGETS[indices[0]] if len(indices) else np.nan)
            arr.append(values)
        ax.imshow(np.log2(np.array(arr) / BUDGETS[0]), cmap="GnBu", vmin=-1, vmax=10,
                  aspect="auto", interpolation="none")
        for y, row in enumerate(arr):
            for x, z in enumerate(row):
                label = f"{z/1000:.1f}k" if z < 1e5 else f"{z/1000:.0f}k" if z < 1e6 else f"{z/1e6:.2f}M"
                ax.text(x, y, label if np.isfinite(z) else "—", ha="center", va="center",
                        color=DARK if not np.isfinite(z) or z < 120000 else "white", fontsize=8)
        ax.set_yticks(range(len(order)), [NAMES[k] for k in order])
        ax.set_xticks(range(4), ["Ideal", "Readout", "ECR", "IBM"])
        ax.tick_params(length=0)
        ax.set_title(title, fontsize=10)
        ax.spines["bottom"].set_visible(False)
    fig.text(.012, .955, "Circuit executions to reach 90% detection", fontsize=12, weight="bold")
    fig.text(.012, .025, "First tested budget at or above 90%  •  2,000 trials per cell and budget  •  Bell populations at trace distance 0.15", fontsize=8)
    fig.savefig(FIG / "comparison.pdf")
    fig.savefig(FIG / "comparison.png", dpi=200)
    plt.close(fig)


def reported_numbers():
    """Keep the manuscript percentages and the plotted data in sync."""
    budgets = dict(inverse=[3780, 15120, 30240], stabilizers=[15120], repeat=[15120],
                   controlled=[120960, 1935360], destructive=[3780, 7560],
                   shadows=[15120], matched=[15120], tomography=[15120],
                   hybrid=[3780, 7560], paired=[967680])
    lines = ["% Generated by experiments/plot.py from the simulation CSVs."]
    worst = 0
    for name, shots in budgets.items():
        for row in read(name):
            case, n = row["case"], int(row["budget"])
            if case == "same":
                worst = max(worst, float(row["inflated"]))
            if row["profile"] != "snapshot" or n not in shots:
                continue
            metrics = {"different": ["reject", "masked"], "coherence": ["reject"],
                       "same": ["close"]}[case]
            for metric in metrics:
                if not row.get(metric):
                    continue
                rate = float(row[metric])
                value = f"{100 * rate:.2f}".rstrip("0").rstrip(".") + r"\%"
                key = f"{name}{n}{case}{metric}"
                lines.append(r"\expandafter\def\csname rate" + key + r"\endcsname{" + value + "}")
    lines.append(r"\def\maxalarm{" + f"{100 * worst:g}" + r"\%}")
    (FIG / "numbers.tex").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    reported_numbers()
    for method in METHODS:
        if method != "repeat":
            panel(method)
    crossover()
    comparison()
