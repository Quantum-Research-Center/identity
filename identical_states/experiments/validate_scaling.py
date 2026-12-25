"""Check routing, calibrated channel mapping, analytical controls and state ordering."""
from itertools import product
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel

from chip import Chip, Region, DEVICES, RANKS, MODELS, SEED
from compare_states import analyzer_signs, local_model, outcome_law, placements, read_state
from scale_global import ghz, overlap_rows, tail
from scale_pairs import METHODS, BUDGETS, TILES
from validate import read


def check_saved_data():
    edges = {(r["chip"],r["src"]+"-"+r["dst"]) for r in read("chip_edges") if r["eligible"] == "True"}
    for name in ("ghz_scaling", "overlap_scaling", "pair_circuits", "routing_control"):
        for row in read(name):
            links = row["links"].split()
            assert len(links) == int(row["gates"])
            assert all((row["chip"], link) in edges for link in links)
            if row.get("profile") == "ideal":
                if name == "ghz_scaling":
                    np.testing.assert_allclose(float(row["contrast"]), .3, atol=1e-10)
                else:
                    np.testing.assert_allclose(float(row["mean"]), .25, atol=1e-10)
    for row in read("ghz_scaling"):
        assert 0 <= float(row["masked"]) <= float(row["power"]) <= 1
        assert float(row["inflated"]) <= .05
    paths = read("pair_paths")
    for c, rank in product(DEVICES, RANKS):
        sites = [q for p in paths if (p["chip"],p["placement"]) == (c,rank)
                 for q in p["sites"].split("-")]
        assert len(set(sites)) == 5*TILES
    samples = read("pair_scaling")
    assert len(samples) == (len(DEVICES)*len(RANKS)*len(METHODS)*len(MODELS)
                            *len(BUDGETS)*TILES*(TILES+1)//2)
    for row in samples:
        assert 0 <= float(row["masked"]) <= float(row["power"]) <= 1
        assert float(row["inflated"]) < .05
    # Directly sum a small discrete distribution, including the strict cutoff.
    np.testing.assert_allclose(tail(2, .5, .5, 1), 2/16)


def check_physical(chip):
    if chip.name == "sherbrooke":
        old = read("crossover")
        for row in overlap_rows(Region(chip, range(5)), 2, {}):
            tag = "ecr" if row["profile"] == "twoq" else row["profile"]
            ref = next(x for x in old if (x["protocol"],x["profile"]) == (row["protocol"],tag))
            for key in ("mean", "leading", "interaction"):
                np.testing.assert_allclose(float(ref[key]), row[key], atol=1e-9)

    # Expand the compiled experiment back to the original device wire numbers.
    # Use an independent Aer measurement, including built-in readout errors.
    path, = chip.select("high", 5)
    region = Region(chip, path)
    qc, layout = ghz(5, False, "parity"), [0,2,4,1,3]
    compiled, order, _ = region.compile(qc, layout)
    predicted = region.run([(qc,layout)])[0][0]["snapshot"]
    assert compiled.data[-1].operation.name == "save_probabilities"
    compiled.data.pop()
    original = DEVICES[chip.name]()
    full = QuantumCircuit(original.num_qubits,5)
    full.compose(compiled, qubits=path, inplace=True)
    full.measure(order, range(5))
    engine = AerSimulator(noise_model=NoiseModel.from_backend(original),
                          method="density_matrix", max_parallel_threads=1)
    shots = 200000
    counts = engine.run(full, shots=shots, seed_simulator=SEED).result().get_counts()
    observed = np.array([counts.get(format(i,"05b"),0)/shots for i in range(32)])
    tv = abs(observed-predicted).sum()/2
    print(f"{chip.name} compact vs full model at {shots} shots: TV {tv:.5f}")
    assert tv < .015


def check_custom(chip):
    # Y and unequal wire states catch basis transposes and endian mistakes.
    path = placements(chip, 3, "low", None)[0]
    obs = analyzer_signs(chip, [path], "ideal")
    state = Statevector.from_label("r+1")
    expected = np.zeros(8)
    expected[1] = 1
    factors = [local_model(obs,i)[0] for i in path]
    np.testing.assert_allclose(outcome_law(state.to_operator().data, factors)[list(
        product("XYZ", repeat=3)).index(("Y","X","Z"))], expected, atol=1e-10)
    examples = Path(__file__).resolve().parents[1] / "examples"
    a, b = (read_state(examples / f"ghz_{key}.json") for key in ("candidate","target"))
    np.testing.assert_allclose(np.linalg.norm(a-b, ord="nuc") / 2, .15)


if __name__ == "__main__":
    check_saved_data()
    for key in DEVICES:
        device = Chip(key)
        check_physical(device)
        check_custom(device)
    print("Verified physical routes, baseline, detector controls and input ordering.")
