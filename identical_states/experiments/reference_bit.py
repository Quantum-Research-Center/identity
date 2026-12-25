"""Compare a single classical reference bit, a discarded bit and direct Pauli reads.

The input state is supplied at the analyzer. The reference and the measurement
gates are noisy. Fit the two-site response from four inputs and use disjoint
pairs. No sampling of the alternatives enters the schedule. All rejection
probabilities are binomial sums, not Monte Carlo estimates.
"""
from itertools import product

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix
from scipy.stats import binom

from chip import Chip, Region, MODELS, RANKS, DEVICES, ids
from circuits import rotate, signs
from simulate import write_csv
from plot import plt, FIG, DARK, RUST, BLUE, TEAL, read

AXES = "IXYZ"
TESTS = "01+r"  # |0>, |1>, |+>, |+i> at the candidate input, wire 0
SIZE = 5
PER_AXIS = 240
ALT = .30  # (I + .30 P)/d, trace distance .15 from I/d
ALPHA = .05


def build(axis, bit):
    """If bit is None, the direct control measures the same product locally."""
    qc = QuantumCircuit(2, 2 if bit in (0, 1) else 1)
    if bit == "relay":
        rotate(qc, 0, axis)
        qc.cx(0, 1)
        qc.measure(1, 0)
        return qc
    if bit is None:
        rotate(qc, 0, axis)
        qc.measure(0, 0)
        return qc
    if bit:
        qc.x(1)
    if axis in "XY":
        qc.h(1)
    if axis == "Y":
        qc.s(1)
    qc.barrier()
    qc.cx(0, 1)
    qc.h(0)
    qc.measure([0, 1], [0, 1])
    return qc


def response(chip, pair, relay=False):
    region = Region(chip, pair)
    circuits, meta, audit = [], [], []
    for axis, bit in product("XYZ", ("relay", None) if relay else (0, 1, None)):
        compiled, order, info = region.compile(build(axis, bit), (0, 1))
        assert info["gates"] == (bit is not None)
        # X uses Bell bit a, Z uses b, and Y uses minus their parity.
        mask = 1 if bit in ("relay", None) else dict(X=1, Y=3, Z=2)[axis]
        score = signs(2**len(order), [mask])[:, 0]
        if bit in (0, 1) and axis == "Y":
            score *= -1
        assignment = chip.assignment[order[0]]
        if len(order) == 2:
            assignment = np.kron(chip.assignment[order[1]], assignment)
        meta.append((axis, bit, score, assignment))
        audit.append(dict(chip=chip.name, axis=axis, bit="direct" if bit is None else bit, **info))
        for state in TESTS:
            job = QuantumCircuit(2)
            job.set_density_matrix(DensityMatrix.from_label("0" + state))
            job.compose(compiled, inplace=True)
            circuits.append(job)
    means = {key: {} for key in MODELS}
    for key, engine in region.engines.items():
        result = engine.run(circuits, shots=1).result()
        if not result.success:
            raise RuntimeError(result.status)
        for i, (axis, bit, score, assignment) in enumerate(meta):
            prob = np.stack([result.data(4*i+j)["probabilities"] for j in range(4)])
            np.testing.assert_allclose(prob.sum(axis=1), 1.)
            assert prob.min() >= -1e-10
            for mode in (("ideal", "readout") if key == "ideal" else (key,)):
                val = prob @ (assignment @ score if mode in ("readout", "snapshot") else score)
                z, o, x, y = val
                b = (z + o) / 2
                means[mode][axis, bit] = np.array([b, x-b, y-b, z-b])
    tables = {}
    for mode in MODELS:
        choices = means[mode]
        for rule in (("relay", "direct") if relay else ("keep", "erase", "direct")):
            C = np.eye(4)
            for j, axis in enumerate("XYZ", 1):
                if rule == "relay":
                    C[j] = choices[axis, "relay"]
                elif rule == "direct":
                    C[j] = choices[axis, None]
                else:
                    # Save the product of reference eigenvalues, just one bit
                    # for the whole register. Erasure uses the same raw parity.
                    sign = -1 if rule == "keep" else 1
                    C[j] = (choices[axis, 0] + sign * choices[axis, 1])/2
            if mode == "ideal":
                goal = np.diag([1, 0, 0, 0]) if rule == "erase" else np.eye(4)
                np.testing.assert_allclose(C, goal, atol=1e-11)
            C[abs(C) < 1e-13] = 0
            tables[mode, rule] = C
    return tables, audit


def allocate(weights, budget):
    real = budget * weights / weights.sum()
    m = np.floor(real).astype(int)
    m[np.argsort(-(real-m), kind="stable")[:budget-m.sum()]] += 1
    assert m.min() > 0 and m.sum() == budget
    return m


def exact_power(bias, A, m):
    """Test each sign against its calibrated null with two exact binomial tails."""
    k = len(m)
    prob = (1 + bias)/2
    alpha = ALPHA / (2*k)
    # Reject strictly outside the integer interval [lo, hi].
    lo = binom.ppf(alpha, m, prob).astype(int)
    hi = binom.isf(alpha, m, prob).astype(int)
    false = binom.cdf(lo-1, m, prob) + binom.sf(hi, m, prob)
    assert false.max() <= 2*alpha + 1e-12
    null = 1 - np.prod(1-false)
    # Each column is a different state, each row an independent setting.
    # Almost all off-axis entries are exactly zero for the archived models.
    i, j = np.nonzero(A)
    alt = prob[i] + ALT*A[i, j]/2
    hit = binom.cdf(lo[i]-1, m[i], alt) + binom.sf(hi[i], m[i], alt)
    miss = np.full(k, 1-null)
    np.multiply.at(miss, j, (1-hit)/(1-false[i]))
    return null, 1-miss


def evaluate(C, config, schedule, tag_error=0.):
    k = len(C)-1
    n = config["n"]
    words = ["".join(s) for s in product(AXES, repeat=n)][1:]
    scale = 1 - 2*tag_error   # the entire product bit is sent through one binary channel
    bias, A = C[1:, 0]*scale, C[1:, 1:]*scale
    assert np.max(abs(bias)) < 1
    R = A/np.sqrt(1-bias[:, None]**2)
    if schedule == "weighted":
        weights = np.diag(R)**-2
    else:
        weights = np.ones(k)
    m = allocate(weights, PER_AXIS*k)
    W = np.sqrt(m[:, None]/m.sum()) * R
    # Certify the smallest singular value by the operator-norm perturbation
    # bound. Upper bound from the weakest column. Both include off-axis terms.
    off = W.copy()
    np.fill_diagonal(off, 0.)
    err = np.sqrt(np.linalg.norm(off, 1)*np.linalg.norm(off, np.inf))
    lower = max(0., abs(np.diag(W)).min() - err)**2
    upper = np.min(np.sum(W*W, axis=0))
    if n <= 3:
        truth = np.linalg.svd(W, compute_uv=False)[-1]**2
        assert lower-1e-12 <= truth <= upper+1e-12
    null, powers = exact_power(bias, A, m)
    worst = np.argmin(powers)
    summary = dict(**config, schedule=schedule, tag_error=tag_error, budget=m.sum(),
                   least=m.min(), most=m.max(), min_gain_lower=lower, min_gain_upper=upper,
                   false_alarm=null, min_power=powers[worst], mean_power=powers.mean(),
                   max_power=powers.max(), weakest=words[worst])
    if config["profile"] == "ideal":
        expect = 0. if config["rule"] == "erase" else scale**2/k
        np.testing.assert_allclose([lower, upper], expect, atol=1e-12)
        assert np.ptp(powers) < 1e-11
    detail = [dict(**config, schedule=schedule, tag_error=tag_error, axis=word, shots=m[h],
                   bias=bias[h], own_response=A[h, h], power=powers[h])
              for h, word in enumerate(words)] if n <= 3 or (
                  config["profile"] == "snapshot" and tag_error == 0.) else []
    return summary, detail


def experiment():
    runs, results, calibration, circuits = [], [], [], []
    for name in DEVICES:
        chip = Chip(name)
        for rank in RANKS:
            path, = chip.select(rank, SIZE*2)
            maps = []
            for a, b in zip(path[::2], path[1::2]):
                fit, audit = response(chip, (a, b))
                maps.append(fit)
                circuits.extend([dict(placement=rank, **r) for r in audit])
                for (profile, rule), mat in fit.items():
                    for j, axis in enumerate("XYZ", 1):
                        calibration.append(dict(chip=name, placement=rank, pair=ids((a, b)),
                                                profile=profile, rule=rule, axis=axis,
                                                **dict(zip(AXES, mat[j]))))
            for profile, rule in maps[0]:
                C = np.ones((1, 1))
                for n, fit in enumerate(maps, 1):
                    C = np.kron(C, fit[profile, rule])
                    config = dict(chip=name, placement=rank, path=ids(path[:2*n]), profile=profile,
                                  rule=rule, n=n)
                    plans = [("uniform", 0.)]
                    if rule != "erase":
                        plans.append(("weighted", 0.))
                    if rule == "keep":
                        plans.append(("weighted", .10))
                    for schedule, tag_error in plans:
                        row, details = evaluate(C, config, schedule, tag_error)
                        runs.append(row)
                        results.extend(details)
            print(name, rank, "verified disjoint pairs", ids(path), flush=True)
    write_csv("reference_bit_circuits.csv", circuits)
    write_csv("reference_bit_response.csv", calibration)
    write_csv("reference_bit.csv", runs)
    write_csv("reference_bit_axes.csv", results)


def draw():
    data = read("reference_bit")
    fig, axes = plt.subplots(1, 2, figsize=(6.48, 2.77), sharey=True)
    fig.subplots_adjust(left=.102, right=.99, bottom=.18, top=.68, wspace=.14)
    for ax, chip in zip(axes, DEVICES):
        subset = [x for x in data if x["chip"] == chip and x["profile"] == "snapshot"
                  and x["placement"] == "high"]
        for method, alloc, loss, label, col, marker in [
            ("direct", "weighted", 0., "Direct, weighted", DARK, "o"),
            ("keep", "uniform", 0., "One bit, equal runs", BLUE, "s"),
            ("keep", "weighted", 0., "One bit, weighted", TEAL, "^"),
            ("keep", "weighted", .1, "Weighted, 10% bit flips", RUST, "d"),
            ("erase", "uniform", 0., "Bit discarded", "#82778b", "x")]:
            rows = [x for x in subset if x["rule"] == method and x["schedule"] == alloc
                    and float(x["tag_error"]) == loss]
            assert len(rows) == SIZE
            ax.plot([int(x["n"]) for x in rows], [100*float(x["min_power"]) for x in rows],
                    marker=marker, color=col, ms=4, lw=1.55, label=label)
        ax.set_title(chip.title(), fontsize=9)
        ax.set(xticks=range(1,SIZE+1), ylim=(-2,103), yticks=[0,25,50,75,100], xlabel="Candidate qubits")
        ax.grid(axis="y", color="#d8e4e9", lw=.6)
        ax.tick_params(length=0)
    axes[0].set_ylabel("Lowest detection rate (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3,
               frameon=False, fontsize=8, columnspacing=1.1, handlelength=1.7)
    for ext in ("pdf", "png"):
        fig.savefig(FIG/f"reference_bit.{ext}", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    experiment()
    draw()
