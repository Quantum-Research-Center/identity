"""Compare guaranteed and observed 90% detection budgets for Study II."""
from math import floor, log, sqrt

import numpy as np

from hardware import PROFILES
from plot import FIG, read
from simulate import CASES, METHODS, REFERENCE, write_csv
from statistics_test import amplification, radius

ALPHA, BETA = .05, .10
NAMES = {
    "inverse": "Inverse decoder", "destructive": "Bell syndromes",
    "hybrid": "Hybrid", "repeat": "Repeated local control",
    "matched": "Matched axes", "stabilizers": "Local and tilted axes",
    "shadows": "Balanced shadows", "tomography": "Full Pauli scan",
    "controlled": "Controlled SWAP",
}


def sufficient(features, settings, gap):
    """Smallest equal-allocation budget satisfying the strict tail bound."""
    factor = sqrt(log(2*features/ALPHA)) + sqrt(log(2*features/BETA))
    m = 1 + floor(4 * factor**2 / gap**2)
    assert radius(features, m, ALPHA) + radius(features, m, BETA) < gap
    if m > 1:
        assert radius(features, m-1, ALPHA) + radius(features, m-1, BETA) >= gap
    return 2 * settings * m


def run():
    assert set(NAMES) == set(METHODS) - {"paired"}  # the quadratic design has no K
    change = (CASES["different"] - REFERENCE)[:4]
    delta = np.linalg.norm(change, ord=1) / 2
    rows, tex = [], []
    for method, name in NAMES.items():
        results, response = read(method), read(method + "_response")
        for profile in PROFILES:
            trial = [r for r in results if r["profile"] == profile and r["case"] == "different"]
            signs = [r for r in response if r["profile"] == profile]
            A = np.array([[float(r[f"label{i}"]) for i in range(4)] for r in signs])
            blocks = np.array([int(r["block"]) for r in signs])
            K = amplification(A, blocks)
            gaps = abs(A @ change)
            third = sorted([max(gaps[blocks == g]) for g in np.unique(blocks)], reverse=True)[2]
            F, S = len(signs), int(trial[0]["budget"]) // (2*int(trial[0]["shots_per_arm"]))
            for r in trial:
                assert F == int(r["features"]) and 2*S*int(r["shots_per_arm"]) == int(r["budget"])
                assert np.isclose(K, float(r["K"]))
            assert third + 1e-12 >= delta / K
            uniform = sufficient(F, S, delta / K)
            fixed = sufficient(F, S, third)
            observed = min((int(r["budget"]) for r in trial if float(r["masked"]) >= 1-BETA),
                           default=None)
            rows.append(dict(method=method, profile=profile, F=F, S=S, K=K,
                             alpha=ALPHA, beta=BETA, distance=delta, third_gap=third,
                             sufficient_uniform=uniform, sufficient_fixed=fixed,
                             first_observed_masked=observed))
            if profile == "snapshot":
                value = f"{observed:,}" if observed is not None else "--"
                tex.append(f"{name} & {third:.4f} & {uniform:,} & {fixed:,} & {value}" + r"\\")
    write_csv("power_budgets.csv", rows)
    (FIG / "power_budgets.tex").write_text(
        "\\newcommand{\\budgetrows}{%\n" + "\n".join(tex) + "%\n}\n")
    print(f"Verified {len(rows)} designs and profiles at distance {delta:.2f}.")


if __name__ == "__main__":
    run()
