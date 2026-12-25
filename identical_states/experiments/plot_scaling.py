"""Render physical chip maps and scaling results using only recorded CSV data."""
from collections import defaultdict

from plot import read, plt, np, FIG, DARK, TEAL, RUST, BLUE, NAMES
from simulate import write_csv
from chip import DEVICES, RANKS
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

COLORS = [TEAL, BLUE, RUST]


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=200, bbox_inches="tight", pad_inches=.04)
    plt.close(fig)


def chips():
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.45))
    fig.subplots_adjust(wspace=.11, left=.015, right=.985, top=.90, bottom=.16)
    for ax, chip in zip(axes, DEVICES):
        coords = {int(r["site"]): (int(r["x"]), -int(r["y"])) for r in read("chip_nodes")
                  if r["chip"] == chip}
        errors = [100*float(r["readout"]) for r in read("chip_nodes") if r["chip"] == chip]
        for edge in read("chip_edges"):
            if edge["chip"] != chip:
                continue
            a, b = int(edge["src"]), int(edge["dst"])
            ax.plot(*zip(coords[a], coords[b]), c="#bfccd2" if edge["eligible"] == "True" else "#edf0f2", lw=1)
        ax.scatter(*zip(*coords.values()), s=21, c=errors, cmap="Greys", vmin=-3, vmax=12,
                   linewidths=.3, edgecolors="#9caab6", zorder=3)
        for color, rank in zip(COLORS, RANKS):
            path = next(r["path"] for r in read("chip_paths")
                        if (r["chip"],r["placement"]) == (chip,rank))
            # Two paths share the 27--28 link. Separate their strokes on the map.
            selected = []
            for site in map(int, path.split("-")):
                x, y = coords[site]
                if chip == "torino" and site in (27, 28, 48):
                    y += .15 if rank == "low" else -.15
                selected.append((x, y))
            ax.plot(*zip(*selected), color=color, lw=2.3, zorder=4,
                    marker="o", markersize=4.7, markeredgewidth=.35, markeredgecolor="white")
            ax.scatter(*selected[0], c=color, s=47, edgecolors="white", marker="s", zorder=5)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{chip.title()}   /   {len(coords)} sites", fontsize=10, color=DARK)
    fig.legend([Line2D([0],[0],color=c,lw=2,marker="o",ms=4) for c in COLORS],
               ["Lowest score", "Median score", "90th percentile"], ncol=3, frameon=False,
               loc="lower center", bbox_to_anchor=(.5,.015))
    save(fig, "chip_maps")


def curves(ax, series, ticks, percent=True):
    for x, y, label, color, marker, linestyle in series:
        ax.plot(x, y, linestyle=linestyle, marker=marker, label=label, lw=1.55, ms=3.6, color=color)
    ax.set_xticks(ticks)
    ax.set_xlabel("Qubits per register")
    ax.tick_params(length=0, pad=3)
    ax.grid(axis="y", color="#dce5eb", lw=.65)
    if percent:
        ax.set_yticks([0, .25, .5, .75, 1])
        ax.set_ylim(-.04, 1.04)
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))


def global_plots():
    ghz = read("ghz_scaling")
    overlap = read("overlap_scaling")
    for panel in ("phase", "error"):
        fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.68))
        fig.subplots_adjust(wspace=.23, left=.075, right=.985, top=.88, bottom=.31)
        for ax, name in zip(axes, DEVICES):
            ax.set_title(name.title(), fontsize=10)
            series = []
            if panel == "phase":
                for order, method, rank, label, c, marker, style in [
                        ("chain","inverse","low","Inverse, low",TEAL,"o","-"),
                        ("chain","parity","low","Parity, low",BLUE,"s","-"),
                        ("chain","parity","high","Parity, high",RUST,"^","-"),
                        ("scrambled","inverse","low","Inverse, low, reordered",DARK,"D","--")]:
                    rows = [r for r in ghz if (r["chip"], r["profile"], r["order"], r["method"],
                            r["placement"], r["budget"]) == (name,"snapshot",order,method,rank,"3780")]
                    series.append(([int(r["n"]) for r in rows], [float(r["power"]) for r in rows],
                                   label, c, marker, style))
                curves(ax, series, range(2, 11))
            else:
                for protocol, label, c, marker in [("routed","Routed SWAP",RUST,"^"),
                                                   ("adjacent","Adjacent SWAP",TEAL,"o"),
                                                   ("shadows","Pauli shadows",BLUE,"s")]:
                    rows = [r for r in overlap if (r["chip"], r["profile"], r["placement"], r["protocol"])
                            == (name,"snapshot","low",protocol)]
                    series.append(([int(r["n"]) for r in rows], [float(r["rmse_10000"]) for r in rows],
                                   label, c, marker, "-"))
                curves(ax, series, range(1, 6), False)
                ax.set_ylim(0,.095)
                ax.set_yticks([0,.02,.04,.06,.08])
        axes[0].set_ylabel("Detection probability" if panel == "phase" else "RMSE at 10,000 shots")
        fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", frameon=False,
                   ncol=len(series), fontsize=7.7, columnspacing=1.1, handletextpad=.5)
        save(fig, "ghz_power" if panel == "phase" else "overlap_size")


def pairs():
    cells = defaultdict(list)
    for row in read("pair_scaling"):
        cells[row["chip"],row["placement"],row["method"],row["profile"],
              int(row["n"]),int(row["budget"])].append(row)
    values, summary = {}, []
    for key, records in cells.items():
        chip, rank, method, model, n, budget = key
        p = [float(r["power"]) for r in records]
        values[key] = np.mean(p)
        summary.append(dict(chip=chip, placement=rank, method=method, profile=model, n=n,
                            budget=budget, mean_power=np.mean(p), min_power=min(p), max_power=max(p),
                            worst_pair=records[np.argmin(p)]["changed_pair"],
                            mean_masked=np.mean([float(r["masked"]) for r in records]),
                            false_alarm=records[0]["false_alarm"], inflated=records[0]["inflated"]))
    write_csv("pair_summary.csv", summary)
    order = ["inverse", "hybrid", "destructive", "repeat", "stabilizers", "matched",
             "shadows", "tomography", "controlled", "paired"]
    fig, axes = plt.subplots(2, 2, figsize=(6.5, 4.68))
    fig.subplots_adjust(wspace=.065, hspace=.43, left=.19, right=.995, top=.94, bottom=.095)
    for i, chip in enumerate(DEVICES):
        for j, rank in enumerate(("low", "high")):
            ax = axes[i,j]
            matrix = np.array([[100*values[chip,rank,name,"snapshot",n,15120]
                                for n in range(2,13,2)] for name in order])
            ax.imshow(matrix, aspect="auto", vmin=0, vmax=115, cmap="GnBu")
            for (y,x), value in np.ndenumerate(matrix):
                ax.text(x,y,f"{value:.0f}",ha="center",va="center",fontsize=7.3,
                        color=DARK if value < 70 else "white")
            ax.set_yticks(range(10), [NAMES[m] for m in order] if j == 0 else [""]*10, fontsize=7.6)
            ax.set_xticks(range(6), [str(n) for n in range(2,13,2)])
            ax.set_title(f"{chip.title()}   /   {rank} score", fontsize=9)
            ax.tick_params(length=0, pad=3)
            ax.spines["bottom"].set_visible(False)
    fig.text(.59,.006,"Qubits per register",ha="center",fontsize=8)
    save(fig, "pair_power")


if __name__ == "__main__":
    chips()
    global_plots()
    pairs()
