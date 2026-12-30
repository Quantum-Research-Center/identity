"""Experiment 2: do two pairs disturb each other? (hardware check from Section IX)

The paper assumes that pairs measured at the same time behave independently.
We prepare a Bell pair on two neighbouring pairs, A and B, and compare
  A alone, B alone, and A and B together.
Test 1: when run together, are the results of A and B independent?
Test 2: do the results of A (and of B) change when the other pair is active?

  python block_check.py                      practice on this laptop
  python block_check.py --submit --backend ibm_kingston     real chip
"""
import argparse
import csv

import numpy as np
from qiskit import QuantumCircuit
from scipy.stats import chi2

import common

KEYS = ("00", "01", "10", "11")


def circuit(which, axis):
    """Four wires: 0,1 are pair A and 2,3 are pair B. Bits follow the same order."""
    wires = {"A": [(0, 1)], "B": [(2, 3)], "both": [(0, 1), (2, 3)]}[which]
    qc = QuantumCircuit(4, 2 * len(wires))
    for a, b in wires:
        qc.h(a)
        qc.cx(a, b)
    qc.barrier()
    flat = [q for pair in wires for q in pair]
    if axis == "X":
        qc.h(flat)
    qc.measure(flat, range(len(flat)))
    return qc


def schedule(blocks, shots):
    rng = np.random.default_rng(common.SEED)
    items = []
    for b in range(blocks):
        block = [dict(circuit=f"{w}_{ax}", which=w, axis=ax, block=b, shots=shots)
                 for w in ("A", "B", "both") for ax in "XZ"]
        rng.shuffle(block)
        items += block
    return items


def gtest(table):
    """Likelihood ratio test that rows and columns of a count table are independent."""
    table = np.asarray(table, float)
    table = table[table.sum(1) > 0][:, table.sum(0) > 0]
    expected = np.outer(table.sum(1), table.sum(0)) / table.sum()
    seen = table > 0
    stat = 2 * np.sum(table[seen] * np.log(table[seen] / expected[seen]))
    df = (table.shape[0] - 1) * (table.shape[1] - 1)
    return float(stat), df, float(chi2.sf(stat, df)) if df else 1.


def analyse(rows):
    total = {}
    for r in rows:
        store = total.setdefault((r["which"], r["axis"]), {})
        for k, v in r["counts"].items():
            store[k] = store.get(k, 0) + v
    out = []
    for ax in "XZ":
        # Qiskit prints the last bit first, so "dcba": pair A is the right half.
        joint = np.array([[total["both", ax].get(b + a, 0) for b in KEYS] for a in KEYS])
        alone = {w: np.array([total[w, ax].get(k, 0) for k in KEYS]) for w in "AB"}
        together = dict(A=joint.sum(1), B=joint.sum(0))
        n = joint.sum()
        product = np.outer(alone["A"] / alone["A"].sum(), alone["B"] / alone["B"].sum())
        gap = float(np.abs(joint / n - product).sum() / 2)
        # Size of the gap that chance alone would give.
        rng = np.random.default_rng(common.SEED)
        chance = []
        for _ in range(1000):
            j = rng.multinomial(n, product.ravel()).reshape(4, 4) / n
            fa, fb = [rng.multinomial(v.sum(), v / v.sum()) / v.sum() for v in alone.values()]
            chance.append(np.abs(j - np.outer(fa, fb)).sum() / 2)
        tests = [("independent when together", gtest(joint))]
        for w in "AB":
            tests.append((f"pair {w}: alone = together", gtest([alone[w], together[w]])))
        for name, (stat, df, p) in tests:
            out.append(dict(axis=ax + ax, test=name, statistic=stat, df=df, p=p,
                            distance_from_product=gap, chance_95=float(np.quantile(chance, .95))))
    # Holm correction: we run six tests, so ask for stronger evidence.
    order = sorted(range(len(out)), key=lambda j: out[j]["p"])
    running = 0.
    for rank, j in enumerate(order):
        running = max(running, min(1., (len(out) - rank) * out[j]["p"]))
        out[j]["p_adjusted"] = running
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_options(parser, "blocks")
    parser.add_argument("--pairs", nargs=2, help="for example 12-13 14-15")
    parser.add_argument("--blocks", type=int, default=8)
    parser.add_argument("--shots", type=int, default=4096)
    args = parser.parse_args()
    if args.resume:
        root, rows = common.resume(args)
    else:
        backend = common.get_backend(args)
        pairs = [tuple(map(int, p.split("-"))) for p in args.pairs] if args.pairs \
            else common.neighbours(backend)
        sites = [q for p in pairs for q in p]
        assert len(set(sites)) == 4, "The two pairs must not share a qubit"
        items = schedule(args.blocks, args.shots)
        circuits = {r["circuit"]: common.compile_on(circuit(r["which"], r["axis"]), sites, backend)
                    for r in items}
        root = common.new_folder(args)
        rows = common.execute(root, items, circuits, backend, args,
                              dict(experiment="blocks", pairs=["-".join(map(str, p)) for p in pairs]))
    out = analyse(rows)
    plan = common.load(root / "plan.json")
    common.save(root / "summary.json", out)
    with open(root / "table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, out[0].keys())
        w.writeheader()
        w.writerows(out)
    print(f"\nNeighbour check on {plan['backend']}, pairs {' and '.join(plan['pairs'])}")
    for r in out:
        verdict = "DIFFERENCE FOUND" if r["p_adjusted"] < .05 else "no difference found"
        print(f"  {r['axis']}  {r['test']:28s} adjusted p = {r['p_adjusted']:.3f}  {verdict}")
    for r in out[::3]:
        print(f"  {r['axis']}  distance from independence {r['distance_from_product']:.4f} "
              f"(chance alone stays below {r['chance_95']:.4f} in 95% of cases)")
    print("Results:", root)


if __name__ == "__main__":
    main()
