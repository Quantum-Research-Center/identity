"""Check stored results against independent circuit and statistical identities."""
import csv
from pathlib import Path

import numpy as np
from qiskit.quantum_info import Statevector

from circuits import Setting, build, swap_sign
from compare_states import read_state
from simulate import DATA, METHODS, BUDGETS, PROFILES, REFERENCE, CASES
from statistics_test import amplification


def read(name):
    with (DATA / (name + ".csv")).open() as source:
        return list(csv.DictReader(source))


def validate():
    examples = Path(__file__).resolve().parents[1] / "examples"
    target, alt, coherent = [read_state(examples / (f + ".json"))
                             for f in ("target", "population", "coherence")]
    np.testing.assert_allclose([np.trace(x @ target) for x in (target, alt, coherent)], .39)
    np.testing.assert_allclose([np.linalg.norm(x - target, ord="nuc") / 2
                                for x in (alt, coherent)], [.15, .18])
    basis = np.array([[1,0,0,1], [1,0,0,-1], [0,1,1,0], [0,1,-1,0]]) / np.sqrt(2)
    for weights, matrix in zip(CASES.values(), [target, alt, coherent]):
        mixture = basis.T @ np.diag(weights[:4]) @ basis
        mixture[0, 0] += weights[4]
        np.testing.assert_allclose(mixture, matrix, atol=1e-12)
    # Test the same/cross score for all four Bell labels plus the coherence control.
    bell = np.zeros((5, 5))
    for i, j in np.ndindex(bell.shape):
        c = build(Setting(0, "bell", (0, 1, 2, 3), ()), i, j)
        c.remove_final_measurements()
        bell[i, j] = Statevector.from_instruction(c).probabilities() @ swap_sign()
    for state, expected in zip(CASES.values(), [0., .015, .0324]):
        delta = state - REFERENCE
        np.testing.assert_allclose(delta @ bell @ delta / 2, expected, atol=1e-12)

    hadamard = np.array([[1,-1,1,-1], [1,1,-1,-1], [1,-1,-1,1]])
    for method in ["inverse", "destructive", "hybrid", "controlled"]:
        response = np.array([[float(row["label" + str(i)]) for i in range(4)]
                             for row in read(method + "_response") if row["profile"] == "ideal"])
        if method == "controlled":
            expected = np.vstack((np.eye(4), (np.eye(4)[0] + np.eye(4)[1:]) / 2))
        elif method == "hybrid":
            expected = np.vstack((hadamard, hadamard, hadamard[0], -hadamard[2], hadamard[1]))
        else:
            expected = np.tile(hadamard, (3, 1))
        np.testing.assert_allclose(response, expected, atol=1e-10)
    # One occurrence of each axis cannot survive arbitrary block loss.
    assert np.isinf(amplification(hadamard, np.arange(3)))
    np.testing.assert_allclose(amplification(np.tile(hadamard, (3, 1)), np.repeat(range(3), 3)), .75)

    for r in read("crossover"):
        if r["profile"] == "ideal":
            np.testing.assert_allclose([float(r[k]) for k in ("mean", "leading", "interaction")],
                                       [.25, 1.875, 47.0625] if r["protocol"] == "shadows"
                                       else [.25, .9375, 0.])
    for method in METHODS:
        rows = read(method)
        assert len(rows) == len(PROFILES) * len(CASES) * len(BUDGETS)
        for r in rows:
            assert 0 <= float(r["masked"]) <= float(r["reject"]) <= float(r["inflated"]) <= 1
            if r["case"] == "same":
                assert float(r["inflated"]) < .05
            if r["case"] == "different" and method != "paired":
                assert float(r["close"]) < .05
    print("Verified state distances, ideal circuit responses, deletion bounds, overlap variance and trial summaries.")


if __name__ == "__main__":
    validate()
