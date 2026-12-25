"""Exact finite-shot RMSE for the original product states, including routing."""
from itertools import product

import numpy as np
from qiskit import QuantumCircuit

from circuits import BASES, analyzer, swap_sign
from hardware import Hardware, PROFILES
from simulate import write_csv

THETA = (np.pi / 3, 5 * np.pi / 6)
TRUTH = .25


def moments(a, b, kernel):
    """Variance is leading/M + interaction/M**2 for all M^2 pairs."""
    row, column = kernel @ b, a @ kernel
    mean = a @ row
    leading = a @ (row - mean)**2 + b @ (column - mean)**2
    interaction = a @ (kernel - row[:, None] - column + mean)**2 @ b
    return mean, leading, interaction


def shadow_kernel():
    # Order matches concatenation of the four possible outcomes per basis.
    records = list(product(BASES, range(4)))
    return np.array([[np.prod([
        (1 + 9 * (u[k] == v[k]) * (-1)**(((i ^ j) >> k) & 1)) / 2
        for k in range(2)]) for v, j in records] for u, i in records])


def compute(hw):
    rows = []
    for label, layout in [("routed", (0, 1, 2, 3)), ("adjacent", (0, 2, 1, 3))]:
        qc = QuantumCircuit(4, 4)
        for i in range(4):
            qc.ry(THETA[i // 2], i)
        qc.barrier()
        analyzer(qc, "bell", "")
        qc.measure(range(4), range(4))
        probs, (ecr, depth) = hw.probabilities(qc, layout)
        for key, p in probs.items():
            mu = p @ swap_sign()
            rows.append(dict(protocol=label, profile=key, mean=mu, bias=mu-TRUTH,
                             leading=1-mu**2, interaction=0., ecr=ecr, max_depth=depth))
    # A and B occupy disjoint wires with independent noise. The joint law factors.
    arms = []
    depths = []
    for theta, layout in zip(THETA, [(0, 1), (2, 3)]):
        arm = {key: [] for key in PROFILES}
        for axes in BASES:
            qc = QuantumCircuit(2, 2)
            qc.ry(theta, [0, 1])
            qc.barrier()
            analyzer(qc, "pauli", axes)
            qc.measure([0, 1], [0, 1])
            probs, (ecr, depth) = hw.probabilities(qc, layout)
            assert ecr == 0
            depths.append(depth)
            for key, p in probs.items():
                arm[key].extend(p / len(BASES))
        arms.append(arm)
    for key in PROFILES:
        mu, leading, interaction = moments(*(np.array(a[key]) for a in arms), shadow_kernel())
        rows.append(dict(protocol="shadows", profile=key, mean=mu, bias=mu-TRUTH,
                         leading=leading, interaction=interaction, ecr=0, max_depth=max(depths)))
    return rows


def rmse(row, shots):
    return np.sqrt(float(row["bias"])**2 + float(row["leading"]) / shots
                   + float(row["interaction"]) / shots**2)


if __name__ == "__main__":
    data = compute(Hardware())
    write_csv("crossover.csv", data)
    for key in PROFILES:
        routed, adjacent, shadows = [r for r in data if r["profile"] == key]
        for bell in [routed, adjacent]:
            roots = np.roots([bell["bias"]**2 - shadows["bias"]**2,
                              bell["leading"] - shadows["leading"], -shadows["interaction"]])
            print(key, bell["protocol"], [r.real for r in roots if np.isreal(r) and r.real >= 1])
