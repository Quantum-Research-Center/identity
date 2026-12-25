"""Run every Phase II circuit on disjoint physical paths, with one changed pair."""
from importlib import import_module

import numpy as np

from chip import Chip, Region, DEVICES, RANKS, MODELS, ids
from circuits import build
from simulate import CASES, METHODS, TRIALS, SEED, distributions, write_csv
from statistics_test import radius

BUDGETS = (3780, 15120, 60480, 967680)
TILES = 6


def compile_tile(region, plans, tag, audit):
    """A circuit is shared only if basis, layout and both input labels agree."""
    def keys(setting):
        return [(setting.kind, setting.axes, setting.layout, a, b)
                for a in range(4) for b in setting.probes or (None,) if b != 4]

    jobs = {}
    for settings in plans.values():
        for s in settings:
            for key in keys(s):
                if key not in jobs:
                    jobs[key] = (build(s, key[-2], key[-1]), s.layout)
    output = dict(zip(jobs, region.run(jobs.values())))
    for name, settings in plans.items():
        tables = {model: [] for model in MODELS}
        for index, s in enumerate(settings):
            entries = [output[k] for k in keys(s)]
            for key, (_, info) in zip(keys(s), entries):
                audit.append(dict(**tag, method=name, setting=index, block=s.block,
                                  input=key[-2], probe=key[-1], **info))
            for model in MODELS:
                rows = np.array([law[model] for law, _ in entries]).reshape(4, -1, len(entries[0][0][model]))
                # The fifth label |00> in Phase II has zero mass in this sweep.
                if name == "paired":
                    table = np.pad(rows, ((0, 1), (0, 1), (0, 0)))
                else:
                    table = np.pad(rows.mean(axis=1), ((0, 1), (0, 0)))
                tables[model].append(table)
        yield name, tables


def tile_samples(settings, name, tables, seed):
    """Draw both null and changed records once. Reuse them across nested sizes."""
    rng = np.random.default_rng(seed)
    groups = 1 + max(s.block for s in settings)
    data = np.zeros((2, len(BUDGETS), groups, TRIALS))
    for change, case in enumerate(("same", "different")):
        for group, p, q, scores in distributions(name, settings, tables, CASES[case]):
            for j, budget in enumerate(BUDGETS):
                m = budget // (2 * len(settings))
                a = rng.multinomial(m, p, size=TRIALS)
                b = rng.multinomial(m, q, size=TRIALS)
                gap = np.abs((a-b) @ scores).max(axis=1) / m
                data[change, j, group] = np.maximum(data[change, j, group], gap)
    return data


def aggregate(samples, settings, tag):
    """Max across pairs within each block, then second largest across blocks."""
    F = sum(len(s.masks) for s in settings)
    for j, budget in enumerate(BUDGETS):
        m, rem = divmod(budget, 2 * len(settings))
        assert not rem
        for k in range(1, len(samples) + 1):
            tau = radius(k * F, m)
            clean = samples[:k, 0, j]
            null = np.sort(clean.max(axis=0), axis=0)
            for fault in range(k):
                current = clean.copy()
                current[fault] = samples[fault, 1, j]
                scores = np.sort(current.max(axis=0), axis=0)
                yield dict(**tag, n=2*k, reserved_sites=5*k, budget=budget, m=m,
                           contrasts=k*F, threshold=tau, changed_pair=fault, trials=TRIALS,
                           false_alarm=(null[-2] > tau).mean(), inflated=(null[-1] > tau).mean(),
                           power=(scores[-2] > tau).mean(), masked=(scores[-3] > tau).mean())


def run():
    plans = {name: import_module(name).settings() for name in METHODS}
    results, paths, audit = [], [], []
    for c, name in enumerate(DEVICES):
        chip = Chip(name)
        for r, rank in enumerate(RANKS):
            tag = dict(chip=name, placement=rank)
            samples = {(key, profile): [] for key in METHODS for profile in MODELS}
            for t, path in enumerate(chip.select(rank, 5, TILES)):
                tile = dict(**tag, tile=t, sites=ids(path))
                print(tile, flush=True)
                paths.append(dict(**tile, score=chip.cost(path)))
                region = Region(chip, path)
                for method, tables in compile_tile(region, plans, tile, audit):
                    for model, column in tables.items():
                        seed = [SEED, 12, c, r, t, METHODS.index(method), MODELS.index(model)]
                        samples[method, model].append(tile_samples(plans[method], method, column, seed))
            for (key, profile), data in samples.items():
                results.extend(aggregate(np.array(data), plans[key],
                                         dict(**tag, method=key, profile=profile)))
    write_csv("pair_paths.csv", paths)
    write_csv("pair_circuits.csv", audit)
    write_csv("pair_scaling.csv", results)


if __name__ == "__main__":
    run()
