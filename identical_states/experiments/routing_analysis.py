"""A path-specific routing control with the same product inputs and placements."""
import csv
from collections import defaultdict

import numpy as np
from qiskit import QuantumCircuit

from chip import Chip, Region, ids
from crossover import rmse
from scale_global import OVERLAP, crossings
from simulate import DATA, write_csv


def interleave(n, delta):
    """Move B_i left to physical position 2*i+1 before the Bell layer."""
    qc = QuantumCircuit(2*n, 2*n)
    for i in range(n):
        qc.ry(np.pi / 3, i)
        qc.ry(np.pi / 3 + delta, n+i)
    qc.barrier()
    for i in range(n):
        for j in range(n+i, 2*i+1, -1):
            qc.swap(j-1, j)
    if n > 1:
        qc.barrier()
    for i in range(n):
        qc.cx(2*i, 2*i+1)
        qc.h(2*i)
        qc.measure(2*i, i)
        qc.measure(2*i+1, i+n)
    return qc


def run():
    # Use the saved paths and shadow moments so the only change is routing.
    with (DATA / "overlap_scaling.csv").open() as source:
        groups = defaultdict(dict)
        for row in csv.DictReader(source):
            key = row["chip"], row["placement"], row["path"], int(row["n"])
            groups[key][row["profile"], row["protocol"]] = row
    results = []
    chip = region = None
    for (name, placement, path, n), rows in groups.items():
        if chip is None or chip.name != name:
            chip, region = Chip(name), None
        if region is None or ids(region.path) != path:
            region = Region(chip, tuple(map(int, path.split("-"))))
            print(name, placement, path, flush=True)
        delta = float(rows["ideal", "routed"]["delta"])
        qc = interleave(n, delta)
        (laws, info), = region.run([(qc, list(range(2*n)))])
        swap_count = qc.count_ops().get("swap", 0)
        assert swap_count == n*(n-1)//2 and info["gates"] == n + 3*swap_count
        assert info["initial"] == rows["ideal", "routed"]["initial"]
        signs = np.array([(-1)**sum(((x >> i) & 1) * ((x >> (n+i)) & 1)
                                   for i in range(n)) for x in range(4**n)])
        for model, p in laws.items():
            mu = float(signs @ p)
            if model == "ideal":
                np.testing.assert_allclose(mu, OVERLAP, atol=1e-10)
            coeff = dict(mean=mu, bias=mu-OVERLAP, leading=1-mu**2, interaction=0.)
            shadow = {k: float(rows[model, "shadows"][k]) for k in coeff}
            roots = crossings(coeff, shadow) + ["", ""]
            results.append(dict(chip=name, placement=placement, path=path, n=n,
                                delta=delta, protocol="interleaved", profile=model,
                                swaps=swap_count, **info, **coeff,
                                rmse_10000=rmse(coeff, 10000), crossing_1=roots[0],
                                crossing_2=roots[1]))
    write_csv("routing_control.csv", results)


if __name__ == "__main__":
    run()
