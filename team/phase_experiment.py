"""Experiment 1: the phase test proposed in Section IX of the paper.

Prepare (|00> + e^(i phi)|11>)/sqrt(2) on one linked pair, for phases +phi, -phi and 0.
Measure XY and XX. The paper predicts
  signal_XY = [m_XY(+phi) - m_XY(-phi)] / 2        = g_XY sin(phi)       (straight line)
  signal_XX = m_XX(0) - [m_XX(+phi) + m_XX(-phi)]/2 = g_XX (1 - cos phi)  (curve)
So halving a small phase should halve the first signal and quarter the second.
A constant detector offset cancels in both.

Averaging +phi and -phi hides any straight-line response of XX. So we also keep the
signs and fit  mean = c + a cos(phi) + b sin(phi)  as in Appendix N. The paper's model
predicts b = 0 for XX.

  python phase_experiment.py                      practice on this laptop
  python phase_experiment.py --submit --backend ibm_kingston     real chip
"""
import argparse
import csv
from math import cos, sin

import numpy as np
from qiskit import QuantumCircuit
from scipy.stats import chi2

import common

PHASES = (.2, .4, .8)
Z05, Z10 = 1.6448536, 1.2815516


def circuit(axes, phi):
    """Measure the first qubit along axes[0], the second along axes[1]."""
    qc = QuantumCircuit(2, 2)
    qc.h(0)
    qc.cx(0, 1)
    qc.rz(phi, 0)
    qc.barrier()                       # source above, measurement below
    for q, axis in enumerate(axes):
        if axis == "Y":
            qc.sdg(q)
        if axis != "Z":
            qc.h(q)
    qc.measure([0, 1], [0, 1])
    return qc


def label(axes, phi):
    return f"{axes}_{phi:+.3f}"


def schedule(phases, blocks, shots):
    """Shuffle the settings inside every block, so slow drift hits all of them."""
    rng = np.random.default_rng(common.SEED)
    keys = [(ax, s * p) for ax in ("XY", "XX") for p in phases for s in (1, -1)] + [("XX", 0.)]
    # The zero phase enters every XX signal, so it gets twice the shots.
    items = []
    for b in range(blocks):
        block = [dict(circuit=label(*k), axes=k[0], phi=k[1], block=b, shots=shots) for k in keys]
        block.append(dict(circuit=label("XX", 0.), axes="XX", phi=0., block=b, shots=shots))
        rng.shuffle(block)
        items += block
    return items


def even(counts):
    return counts.get("00", 0) + counts.get("11", 0)


def signals(agree, total, phases):
    """agree, total: dict (axes, phi) -> counts. Returns the XY and XX signals."""
    m = {k: 2 * agree[k] / total[k] - 1 for k in agree}
    xy = np.array([(m["XY", p] - m["XY", -p]) / 2 for p in phases])
    xx = np.array([m["XX", 0.] - (m["XX", p] + m["XX", -p]) / 2 for p in phases])
    return xy, xx, m


def slope(phases, y):
    return np.polyfit(np.log(phases), np.log(y), 1)[0] if np.all(y > 0) else np.nan


def shots_needed(p0, p1):
    """Normal approximation, 5% false alarms and 90% detection, known p0."""
    if p0 == p1:
        return float("inf")
    return ((Z05 * np.sqrt(p0 * (1 - p0)) + Z10 * np.sqrt(p1 * (1 - p1))) / (p1 - p0)) ** 2


def analyse(rows, draws=4000):
    agree, total, per_block = {}, {}, {}
    for r in rows:
        k = (r["axes"], r["phi"])
        agree[k] = agree.get(k, 0) + even(r["counts"])
        total[k] = total.get(k, 0) + r["shots"]
        a, n = per_block.get((k, r["block"]), (0, 0))
        per_block[k, r["block"]] = (a + even(r["counts"]), n + r["shots"])
    phases = sorted({abs(k[1]) for k in agree} - {0.})
    xy, xx, m = signals(agree, total, phases)

    # Uncertainty: redraw every count from its own binomial distribution.
    rng = np.random.default_rng(common.SEED)
    boot = []
    for _ in range(draws):
        fake = {k: rng.binomial(total[k], agree[k] / total[k]) for k in agree}
        a, b, _ = signals(fake, total, phases)
        boot.append(np.r_[a, b, slope(phases, a), slope(phases, b)])
    boot = np.array(boot)
    se = boot.std(0, ddof=1)
    k = len(phases)

    def interval(j):
        good = boot[np.isfinite(boot[:, j]), j]
        if len(good) < .95 * draws:            # too noisy for a trustworthy slope
            return [float("nan"), float("nan")]
        return [float(v) for v in np.quantile(good, [.025, .975])]

    s, c = np.sin(phases), 1 - np.cos(phases)
    g_xy = float(np.sum(xy * s / se[:k] ** 2) / np.sum(s ** 2 / se[:k] ** 2))
    g_xx = float(np.sum(xx * c / se[k:2 * k] ** 2) / np.sum(c ** 2 / se[k:2 * k] ** 2))

    # Did the detector drift? Compare each setting between blocks.
    stat, df = 0., 0
    for key in agree:
        p = agree[key] / total[key]
        cells = [v for (kk, _), v in per_block.items() if kk == key]
        if 0 < p < 1 and len(cells) > 1:
            stat += sum((a - n * p) ** 2 / (n * p * (1 - p)) for a, n in cells)
            df += len(cells) - 1
    table = []
    zero = (1 + m["XX", 0.]) / 2
    for j, p in enumerate(phases):
        mid = (m["XY", p] + m["XY", -p]) / 2
        table.append(dict(phase=p, distance=abs(sin(p / 2)),
            xy=float(xy[j]), xy_se=float(se[j]), xy_fit=g_xy * sin(p),
            xx=float(xx[j]), xx_se=float(se[k + j]), xx_fit=g_xx * (1 - cos(p)),
            shots_xy=float(shots_needed((1 + mid) / 2, (1 + mid + xy[j]) / 2)),
            shots_xx=float(shots_needed(zero, zero - xx[j] / 2))))
    return dict(table=table, gain_xy=g_xy, gain_xx=g_xx,
        slope_xy=float(slope(phases, xy)), slope_xy_95=interval(2 * k),
        slope_xx=float(slope(phases, xx)), slope_xx_95=interval(2 * k + 1),
        ideal_slope_xy=float(slope(phases, s)), ideal_slope_xx=float(slope(phases, c)),
        drift_p=float(chi2.sf(stat, df)) if df else None)


def signed_fit(rows):
    """Fit mean = c + a cos(phi) + b sin(phi) to the signed results of each setting."""
    agree, total = {}, {}
    for r in rows:
        k = (r["axes"], r["phi"])
        agree[k] = agree.get(k, 0) + even(r["counts"])
        total[k] = total.get(k, 0) + r["shots"]
    out = {}
    for ax in ("XY", "XX"):
        phi = np.array(sorted(p for x, p in agree if x == ax))
        n = np.array([total[ax, p] for p in phi], float)
        # Add half a count to each side, so a perfect setting keeps a nonzero error bar.
        q = np.array([agree[ax, p] + .5 for p in phi]) / (n + 1)
        y = np.array([2 * agree[ax, p] / total[ax, p] - 1 for p in phi])
        w = n / (4 * q * (1 - q))
        M = np.column_stack((np.ones(len(phi)), np.cos(phi), np.sin(phi)))
        cov = np.linalg.inv(M.T @ (w[:, None] * M))
        c, a, b = cov @ M.T @ (w * y)
        se = np.sqrt(np.diag(cov))
        out[ax] = dict(offset=float(c), cosine=float(a), sine=float(b), offset_se=float(se[0]),
                       cosine_se=float(se[1]), sine_se=float(se[2]),
                       misfit_p=float(chi2.sf(np.sum(w * (y - M @ [c, a, b]) ** 2), len(phi) - 3)))
    # Appendix N: XX is mainly quadratic at phi when |b| < |a| tan(phi/2).
    # Two 97.5% bounds hold together at least 95% of the time.
    f = out["XX"]
    largest_b = abs(f["sine"]) + 2.2414 * f["sine_se"]
    smallest_a = max(abs(f["cosine"]) - 1.96 * f["cosine_se"], 0)
    out["check"] = [dict(phase=float(p), largest_b=largest_b, limit=smallest_a * float(np.tan(p / 2)),
                         passed=bool(largest_b < smallest_a * np.tan(p / 2)))
                    for p in sorted({abs(p) for x, p in agree if x == "XX"} - {0.})]
    return out


def write(root, out, plan):
    common.save(root / "summary.json", out)
    with open(root / "table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, out["table"][0].keys())
        w.writeheader()
        w.writerows(out["table"])
    source = f"{plan['backend']}, {'real chip' if plan['live'] else 'PRACTICE SIMULATION'}"
    lines = [f"% {source}, pair {plan['pair']}, {plan['created']}"]
    lines += [f"{r['phase']:.1f} & {r['distance']:.3f} & {r['xy']:.4f} $\\pm$ {r['xy_se']:.4f} & "
              f"{r['xx']:.4f} $\\pm$ {r['xx_se']:.4f} & {r['shots_xy']:,.0f} & "
              f"{r['shots_xx']:,.0f}\\\\" for r in out["table"]]
    (root / "table.tex").write_text("\n".join(lines).replace(",", "{,}", 0) + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.geomspace(.15, 1., 80)
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    for key, gain, f, col, name in (("xy", "gain_xy", np.sin, "#A54727", "XY signal"),
                                    ("xx", "gain_xx", lambda v: 1 - np.cos(v), "#006F6C", "XX signal")):
        ax.plot(x, out[gain] * f(x), color=col, lw=1.6, label=name + ", paper's formula")
        ax.errorbar([r["phase"] for r in out["table"]], [r[key] for r in out["table"]],
                    yerr=[1.96 * r[key + "_se"] for r in out["table"]], fmt="o", color=col,
                    capsize=3, label=name + ", measured")
    ax.set(xscale="log", yscale="log", xlabel="Phase (radians)", ylabel="Signal")
    ax.set_xticks([r["phase"] for r in out["table"]],
                  [f"{r['phase']:g}" for r in out["table"]])
    ax.minorticks_off()
    ax.set_title(source, fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(root / "phase.png", dpi=200)
    fig.savefig(root / "phase.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_options(parser, "phase")
    parser.add_argument("--pair", help="for example 12-13. Default: the lowest error pair")
    parser.add_argument("--blocks", type=int, default=8)
    parser.add_argument("--shots", type=int, default=4096, help="shots per circuit per block")
    args = parser.parse_args()
    if args.resume:
        root, rows = common.resume(args)
    else:
        backend = common.get_backend(args)
        pair = tuple(map(int, args.pair.split("-"))) if args.pair else common.links(backend)[0][1]
        items = schedule(PHASES, args.blocks, args.shots)
        circuits = {r["circuit"]: common.compile_on(circuit(r["axes"], r["phi"]), pair, backend)
                    for r in items}
        root = common.new_folder(args)
        rows = common.execute(root, items, circuits, backend, args,
                              dict(experiment="phase", pair="-".join(map(str, pair))))
    out = dict(analyse(rows), signed=signed_fit(rows))
    plan = common.load(root / "plan.json")
    write(root, out, plan)
    print(f"\nPhase test on {plan['backend']}, pair {plan['pair']}")
    print(" phase   XY signal          XX signal          shots to detect: XY      XX")
    for r in out["table"]:
        print(f"  {r['phase']:.1f}   {r['xy']:.4f} +/- {r['xy_se']:.4f}   {r['xx']:.4f} +/- {r['xx_se']:.4f}"
              f"   {r['shots_xy']:12,.0f} {r['shots_xx']:9,.0f}")
    for key, name in (("xy", "XY"), ("xx", "XX")):
        lo, hi = out[f"slope_{key}_95"]
        print(f"{name} slope {out['slope_' + key]:.2f} (95% interval {lo:.2f} to {hi:.2f}), "
              f"formula gives {out['ideal_slope_' + key]:.2f}")
    if not np.all(np.isfinite([out["slope_xy"], out["slope_xx"], *out["slope_xy_95"], *out["slope_xx_95"]])):
        print("nan means that a signal was too close to zero to give a slope. Report the signals as "
              "they are, and use more shots if you repeat the test.")
    if out["drift_p"] is not None:
        print(f"Drift check p = {out['drift_p']:.3f}" + ("  (below 0.05: the chip may have drifted)"
              if out["drift_p"] < .05 else "  (no sign of drift)"))
    f = out["signed"]
    print("Signed check (Appendix N): straight-line part b, expected 0 for XX")
    for ax in ("XY", "XX"):
        print(f"  {ax}  b = {f[ax]['sine']:+.4f} +/- {f[ax]['sine_se']:.4f}")
    for r in f["check"]:
        print(f"  phase {r['phase']:.1f}: |b| of XX is at most {r['largest_b']:.4f}, limit {r['limit']:.4f}  "
              + ("OK, the curve dominates" if r["passed"] else "NOT SHOWN, report it as it is"))
    print("Results:", root)


if __name__ == "__main__":
    main()
