"""Two noisy parities, one Bell target. No new processor data.

Reproduce the binomial optima, conditional calibration radii and figure.
Check the hard states and the five local settings with Qiskit Statevector.
Qiskit uses little-endian ordering. The left site in the text is wire 1.
"""
from math import sqrt
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT.parent/"tmp"/"mpl"))
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from scipy.optimize import brentq, minimize_scalar
from scipy.special import rel_entr
from scipy.stats import binom

from graph_design import read, write
from noisy_identity import minimum, power, rule, PAIRS

# Columns Phi+, Phi-, Psi+, Psi- in computational order.
BELL = np.array([[1, 1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1],
                 [1, -1, 0, 0]], dtype=complex)/sqrt(2)
TARGET = BELL[:, 0]
SETTINGS = ("XX", "ZZ", "XY", "YZ", "ZX")


def state(x, z):
    """Pure state with ideal XX, ZZ failure probabilities x, z."""
    return BELL @ np.sqrt([max(0., 1-x-z), x, z, 0.])


def observables(psi):
    """First sign and product, by measuring each of the five bases."""
    signs = {}
    for bases in SETTINGS:
        qc = QuantumCircuit(2)
        for axis, wire in zip(bases, (1, 0)):
            if axis == "Y":
                qc.sdg(wire)
            if axis != "Z":
                qc.h(wire)
        p = Statevector(psi).evolve(qc).probabilities()
        signs[bases[0]+"I"] = p @ [1, 1, -1, -1]
        signs[bases] = p @ [1, -1, -1, 1]
    return signs


def verify_settings():
    check = np.testing.assert_allclose
    for delta in (.03, .15, .30, .80, 1.):
        psi = state(delta**2/2, delta**2/2)
        means = observables(psi)
        check([means["XX"], means["ZZ"]], 1-delta**2, atol=1e-13)
        check(sqrt(1-abs(psi.conj() @ TARGET)**2), delta, atol=1e-13)

    # The angle experiment in the conclusion uses the same input phase
    # convention as the section on interference.
    for angle in (-.2, -.1, 0., .1, .2):
        psi = np.array([1, 0, 0, np.exp(1j*angle)])/sqrt(2)
        means = observables(psi)
        check([means["XX"], means["XY"], means["ZZ"]],
              [np.cos(angle), np.sin(angle), 1.], atol=1e-13)

    # The response matrix is exactly linear in the cross term. Differences
    # at opposite signed amplitudes cancel the quadratic part.
    eps = .15
    def tangent(u):
        f = sqrt(1-eps**2)
        pos = observables(f*TARGET+eps*u)
        neg = observables(f*TARGET-eps*u)
        keys = ["ZI", "XY", "XI", "YZ", "ZX", "YI", "XX", "ZZ"]
        return [(pos[k]-neg[k])/(4*f*eps) for k in keys]

    response = np.array([tangent(c*col) for col in BELL[:, 1:].T
                         for c in (1, 1j)]).T
    check(response[:6], np.diag([1, -1, 1, 1, 1, -1]), atol=1e-13)
    check(response[6:], 0, atol=1e-13)
    print("Qiskit verified balanced failures, six independent slopes and two zero slopes.")


def finite(delta):
    a, b = .04, .94
    u = delta**2/2
    row = dict(delta=delta)
    for label, p, r in (("replacement", a, a+(b-a)*delta),
                        ("all_noisy", a, a+(b-a)*u), ("all_ideal", 0., u)):
        n = minimum(p, r)
        k, coin = rule(n, p)
        # Independent summation over the acceptance region at the solution.
        fail = binom.cdf(k-1, n, r)+(1-coin)*binom.pmf(k, n, r)
        np.testing.assert_allclose(fail, 1-power(n, p, r), atol=1e-10)
        assert fail <= .10+1e-12 and power(n-1, p, r) < .90
        row[label] = n
    row["all_at_replacement_N"] = power(row["replacement"], a, a+(b-a)*u)
    return row


def cost(channel, f):
    a, upper, b = channel
    q = a+(b-a)*f
    if q <= upper:
        return 0.
    return float(rel_entr(upper, q)+rel_entr(1-upper, 1-q))


def slope(channel, f):
    a, upper, b = channel
    q = a+(b-a)*f
    return (b-a)*max(0., q-upper)/(q*(1-q))


def design(channels, delta):
    """Cost when settings can be unequal. Assumes classical parity channels."""
    X, Z = channels
    s = delta**2
    c, d = [(upper-a)/(b-a) for a, upper, b in channels]
    if s <= c+d:
        return None
    x = brentq(lambda h: cost(X, h)-cost(Z, s-h), c, s-d)
    z = s-x
    w = slope(Z, z)/(slope(X, x)+slope(Z, z))
    v = cost(X, x)
    np.testing.assert_allclose(v, cost(Z, z), atol=1e-13)

    def score(h):
        return w*cost(X, h)+(1-w)*cost(Z, s-h)
    direct = minimize_scalar(score, bounds=(0, s), method="bounded",
                             options={"xatol": 1e-13})
    np.testing.assert_allclose(direct.fun, v, atol=1e-13)
    return w, v


def calibration(pair):
    data = {(r["axis"], r["label"]): r for r in read("torino_intervals")
            if r["pair"] == pair}
    def intervals(j):
        return (float(data[j, "0"]["low"]), float(data[j, "0"]["high"]),
                float(data[j, "1"]["low"]))
    channels = list(map(intervals, "XZ"))
    c, d = [(upper-a)/(b-a) for a, upper, b in channels]
    radius = sqrt(min(1., c+d))
    # Choose a pure-state witness and check the two matching records.
    for s in (.15**2, radius**2):
        x = min(c, s)
        means = observables(state(x, s-x))
        for j, (a, upper, b) in zip(("XX", "ZZ"), channels):
            r = a+(b-a)*(1-means[j])/2
            assert a-1e-13 <= r <= upper+1e-13
    assert design(channels, .15) is None
    w, rate = design(channels, .30)
    return dict(pair=pair, c_X=c, c_Z=d, mixture_floor=min(c,d),
                all_state_radius=radius, weight_X_at_030=w, exponent_at_030=rate)


def plot(rows):
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "text.color": "#15324a",
                         "xtick.color": "#15324a", "ytick.color": "#15324a"})
    fig, ax = plt.subplots(figsize=(6.1, 3.1))
    fig.subplots_adjust(left=.15, bottom=.2, top=.92, right=.96)
    xs = [r["delta"] for r in rows]
    ax.set(xscale="log", yscale="log", xlabel="Minimum trace distance",
           ylabel="Preparations required", xlim=(.03, .305), ylim=(10, 3.2e6))
    for key, color, name, style, label_pos in [
        ("all_noisy", "#ac4425", "Any fault, noisy", "-", (.034, 1.52e6)),
        ("all_ideal", "#365785", "Any fault, ideal", "--", (.034, 5200)),
        ("replacement", "#00766f", "Replacement, noisy", "-.", (.034, 88))]:
        ax.plot(xs, [r[key] for r in rows], color=color, lw=1.8, ls=style)
        ax.text(*label_pos, name, color=color, va="bottom", weight="bold", fontsize=8.5)
        y = next(r[key] for r in rows if r["delta"] == .15)
        ax.scatter(.15, y, s=26, color=color, zorder=3)
        ax.annotate(f"{y:,}", (.15, y), (6, 4), textcoords="offset points",
                    color=color, weight="bold", fontsize=8.5)
    ax.set_xticks([.03, .05, .075, .1, .15, .2, .3],
                  [".03", ".05", ".075", ".10", ".15", ".20", ".30"])
    ax.set_yticks([10**i for i in range(1, 7)])
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.minorticks_off()
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    ax.grid(color="#dbe4e9", linewidth=.6)
    for side in ax.spines.values():
        side.set_visible(False)
    for ext in ["pdf", "png"]:
        fig.savefig(ROOT/"figures"/("graph_resolution."+ext), dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    verify_settings()
    gaps = sorted(set(np.geomspace(.03, .30, 65)) | {.05, .075, .10, .15, .20})
    rows = [finite(delta) for delta in gaps]
    radii = [calibration(pair) for pair in PAIRS]
    example = next(r for r in rows if r["delta"] == .15)
    assert (example["replacement"], example["all_noisy"], example["all_ideal"]) == (41, 3569, 199)
    print(example)
    for r in radii:
        print(r)
    write("bell_resolution", rows)
    write("bell_radius", radii)
    plot(rows)
