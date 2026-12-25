"""Compile the circuits once, then perform independent finite-shot trials."""
import csv
from importlib import import_module
from pathlib import Path

import numpy as np

import paired
from circuits import signs
from hardware import Hardware, PROFILES, SEED
from statistics_test import amplification, radius, summarize

DATA = Path(__file__).resolve().parents[1] / "data"
METHODS = ("inverse", "stabilizers", "controlled", "destructive", "shadows",
           "matched", "tomography", "hybrid", "paired", "repeat")
REFERENCE = np.array([.55, .25, .15, .05, 0.])
CASES = {"same": REFERENCE, "different": np.array([.60, .10, .20, .10, 0.]),
         "coherence": np.array([.37, .07, .15, .05, .36])}
BUDGETS = [3780 * 2**k for k in range(10)]
TRIALS = 2000
TOLERANCE = .10


def write_csv(name, rows):
    DATA.mkdir(exist_ok=True)
    with (DATA / name).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def compile_settings(hw, settings, method):
    cost, models = [], {profile: [] for profile in PROFILES}
    for i, s in enumerate(settings):
        rows = {profile: [] for profile in PROFILES}
        for a in range(5):
            entries = []
            for b in s.probes or (None,):
                prob, (ecr, depth) = hw.bell_probabilities(s.kind, s.axes, s.layout, a, b)
                entries.append(prob)
                cost.append(dict(setting=i, block=s.block, axes=s.axes, kind=s.kind,
                                 layout="-".join(map(str, s.layout)), input=a,
                                 probe=b, ecr=ecr, depth=depth))
            for key in PROFILES:
                rows[key].append([e[key] for e in entries])
        for key in PROFILES:
            array = np.array(rows[key])
            models[key].append(array if method == "paired" else array.mean(axis=1))
    write_csv(method + "_circuits.csv", cost)
    return models


def distributions(method, settings, tables, candidate):
    for s, table in zip(settings, tables):
        if not s.masks:
            continue
        if method == "paired":
            a, b, scores = paired.arms(table, candidate, REFERENCE)
        else:
            a, b = candidate @ table, REFERENCE @ table
            scores = signs(table.shape[-1], s.masks)
        yield s.block, a, b, scores


def evaluate(method, settings, models):
    results, matrices = [], []
    rng = np.random.default_rng([SEED, METHODS.index(method)])
    for profile, tables in models.items():
        factor = None
        if method != "paired":
            rows, labels = [], []
            for i, (s, table) in enumerate(zip(settings, tables)):
                for mask in s.masks:
                    coeff = table @ signs(table.shape[-1], [mask])
                    rows.append(coeff[:4, 0])
                    labels.append(s.block)
                    matrices.append(dict(profile=profile, setting=i, block=s.block, mask=mask,
                                         **{f"label{j}": x for j, x in enumerate(coeff[:, 0])}))
            factor = amplification(np.array(rows), np.array(labels))
        print(f"{method:12} {profile:9} K={factor}", flush=True)
        for case, candidate in CASES.items():
            arms = list(distributions(method, settings, tables, candidate))
            features = sum(score.shape[1] for _, _, _, score in arms)
            for budget in BUDGETS:
                m, rem = divmod(budget, 2 * len(settings))
                if rem:
                    raise ValueError("Budget must divide evenly among settings and arms")
                tau = radius(features, m)
                blocks = np.zeros((1 + max(s.block for s in settings), TRIALS))
                for group, a, b, score in arms:
                    counts = rng.multinomial(m, a, size=TRIALS) - rng.multinomial(m, b, size=TRIALS)
                    gap = np.abs(counts @ score / m).max(axis=1)
                    blocks[group] = np.maximum(blocks[group], gap)
                # The off-model control and the quadratic test get no TV interval.
                bound = factor if case != "coherence" else None
                stats = summarize(blocks, tau, bound, TOLERANCE)
                results.append(dict(profile=profile, case=case, budget=budget, trials=TRIALS,
                                    shots_per_arm=m, features=features, threshold=tau,
                                    K=bound, **stats))
    write_csv(method + ".csv", results)
    if matrices:
        write_csv(method + "_response.csv", matrices)


def run(method=None):
    hw = Hardware()
    for name in (method,) if method else METHODS:
        settings = import_module(name).settings()
        evaluate(name, settings, compile_settings(hw, settings, name))


if __name__ == "__main__":
    run()
