"""Whole-register tests and a fixed-overlap comparison on the same chip paths."""
import numpy as np
from qiskit import QuantumCircuit
from scipy.stats import binom

from chip import Chip, Region, DEVICES, MODELS, RANKS, ids
from circuits import rotate
from crossover import rmse
from simulate import write_csv
from statistics_test import radius

LENGTH = 10
BUDGETS = (3780, 15120, 60480)
OVERLAP = .25


def ghz(n, minus, method):
    """Measure the GHZ phase sign either locally or by reversing the chain."""
    local = method == "parity"
    qc = QuantumCircuit(n, n if local else 1)
    qc.h(0)
    if minus:
        qc.z(0)
    for q in range(n-1):
        qc.cx(q, q+1)
    qc.barrier()
    if local:
        qc.h(range(n))
        qc.measure(range(n), range(n))
    else:
        for q in reversed(range(n-1)):
            qc.cx(q, q+1)
        qc.h(0)
        qc.measure(0, 0)
    return qc


def tail(m, a, b, tau):
    """Exactly sum the two disjoint tails of |2(X-Y)/m| > tau."""
    limit = int(np.floor(tau * m / 2))
    x = np.arange(m+1)
    first = binom.pmf(x, m, np.clip(a, 0, 1))
    upper = binom.sf(x + limit, m, np.clip(b, 0, 1))
    lower = binom.cdf(x - limit - 1, m, np.clip(b, 0, 1))
    return float(np.clip(first @ (lower + upper), 0., 1.))


def majority(p):
    return p**2 * (3 - 2*p)


def phase_rows(region, n, tag):
    for order in ("chain", "scrambled"):
        natural = list(range(n))
        layout = natural if order == "chain" else natural[::2] + natural[1::2]
        for method in ("parity", "inverse"):
            pair = region.run([(ghz(n, minus, method), layout) for minus in (False, True)])
            for profile in MODELS:
                def positive(law):
                    p = law[profile]
                    return sum(x for i, x in enumerate(p) if i.bit_count() % 2 == 0)
                plus, minus = [positive(law) for law, _ in pair]
                a, b = [.85 * plus + .15 * minus, .70 * plus + .30 * minus]
                for budget in BUDGETS:
                    m = budget // 6
                    tau = radius(3, m)
                    p0, p1 = tail(m, a, a, tau), tail(m, a, b, tau)
                    yield dict(**tag, n=n, order=order, method=method, profile=profile,
                               **pair[0][1], minus_depth=pair[1][1]["depth"],
                               minus_gates=pair[1][1]["gates"], budget=budget, m=m,
                               threshold=tau, plus=plus, minus=minus, contrast=2*abs(a-b),
                               false_alarm=majority(p0), inflated=1-(1-p0)**3,
                               power=majority(p1), masked=p1**3)


def swap(n, delta):
    qc = QuantumCircuit(2*n, 2*n)
    for i in range(2*n):
        qc.ry(np.pi / 3 + (i >= n) * delta, i)
    qc.barrier()
    for i in range(n):
        qc.cx(i, i+n)
        qc.h(i)
    qc.measure(range(2*n), range(2*n))
    return qc


def shadows(region, n, delta):
    # Independent product inputs, local gates, no correlated readout or crosstalk.
    # The moment of a product of local kernels is a product of moments.
    jobs = []
    for site in range(2*n):
        for axis in "XYZ":
            qc = QuantumCircuit(1, 1)
            qc.ry(np.pi/3 + (site >= n)*delta, 0)
            qc.barrier()
            rotate(qc, 0, axis)
            qc.measure(0, 0)
            jobs.append((qc, [site]))
    outputs = region.run(jobs)
    kernel = (1 + 9 * np.kron(np.eye(3), [[1,-1],[-1,1]])) / 2
    data = {}
    for model in MODELS:
        laws = np.array([p[model] for p, _ in outputs]).reshape(2*n, 6) / 3
        moments = []
        for a, b in zip(laws[:n], laws[n:]):
            moments.append([a @ kernel @ b, a @ (kernel @ b)**2,
                            b @ (a @ kernel)**2, a @ (kernel**2) @ b])
        mu, row2, col2, h2 = np.prod(moments, axis=0)
        data[model] = dict(mean=mu, bias=mu-OVERLAP, leading=row2+col2-2*mu**2,
                           interaction=h2-row2-col2+mu**2)
    physical = region.path[:2*n]
    info = dict(initial=ids(physical), measured=ids(physical), native=region.chip.gate,
                gates=0, depth=max(x["depth"] for _, x in outputs), links="", sum_gate_error=0.,
                sum_readout=sum(region.chip.nodes[q]["readout"] for q in physical))
    return data, info


def crossings(bell, shadow):
    diff = [bell["bias"]**2 - shadow["bias"]**2,
            bell["leading"] - shadow["leading"], -shadow["interaction"]]
    if abs(diff[0]) < 1e-20:
        diff[0] = 0.
    return sorted(float(x.real) for x in np.roots(diff) if np.isreal(x) and x.real >= 1)


def overlap_rows(region, n, tag):
    delta = 2*np.arccos(OVERLAP**(1/(2*n)))
    local, info = shadows(region, n, delta)
    for model in MODELS:
        yield dict(**tag, n=n, delta=delta, protocol="shadows", profile=model, **info,
                   **local[model], rmse_10000=rmse(local[model], 10000), crossing_1="", crossing_2="")
    layouts = {"routed": list(range(2*n)), "adjacent": list(range(0, 2*n, 2)) + list(range(1, 2*n, 2))}
    outcomes = region.run([(swap(n, delta), layout) for layout in layouts.values()])
    signs = np.array([(-1)**((x & (x >> n) & ((1 << n)-1)).bit_count()) for x in range(4**n)])
    for method, (laws, info) in zip(layouts, outcomes):
        for model in MODELS:
            mu = float(laws[model] @ signs)
            coeff = dict(mean=mu, bias=mu-OVERLAP, leading=max(0., 1-mu**2), interaction=0.)
            roots = crossings(coeff, local[model]) + ["", ""]
            yield dict(**tag, n=n, delta=delta, protocol=method, profile=model, **info,
                       **coeff, rmse_10000=rmse(coeff, 10000), crossing_1=roots[0], crossing_2=roots[1])


def run():
    nodes, edges, paths, phases, overlaps = [], [], [], [], []
    for name in DEVICES:
        chip = Chip(name)
        nodes.extend(chip.nodes.values())
        edges.extend(chip.edges.values())
        for rank in RANKS:
            path, = chip.select(rank, LENGTH)
            tag = dict(chip=name, placement=rank, path=ids(path))
            print(tag, flush=True)
            paths.append(dict(**tag, score=chip.cost(path), candidates=len(chip.paths(LENGTH))))
            region = Region(chip, path)
            for n in range(1, LENGTH // 2 + 1):
                overlaps.extend(overlap_rows(region, n, tag))
            for n in range(2, LENGTH + 1):
                phases.extend(phase_rows(region, n, tag))
                print(f"  GHZ n={n}", flush=True)
    for filename, rows in [("chip_nodes",nodes), ("chip_edges",edges), ("chip_paths",paths),
                           ("ghz_scaling",phases), ("overlap_scaling",overlaps)]:
        write_csv(filename + ".csv", rows)


if __name__ == "__main__":
    run()
