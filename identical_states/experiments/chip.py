"""Map circuits to physical IBM paths and remap their noise to a compact simulator."""
from functools import cache

import numpy as np
from qiskit import transpile
from qiskit.transpiler import CouplingMap
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, QuantumError, depolarizing_error
from qiskit_ibm_runtime.fake_provider import FakeSherbrooke, FakeTorino

from hardware import SEED

DEVICES = {"sherbrooke": FakeSherbrooke, "torino": FakeTorino}
RANKS = {"low": 0., "middle": .50, "high": .90}
MODELS = ("ideal", "readout", "twoq", "snapshot")


def ids(path):
    return "-".join(map(str, path))


class Chip:
    def __init__(self, name, *, backend=None):
        # The original studies iterate over DEVICES. Extra snapshots can be
        # supplied explicitly without changing the historical experiment grid.
        self.name = name
        if backend is None:
            backend = DEVICES[name]()
        self.gate = "ecr" if "ecr" in backend.operation_names else "cz"
        self.stamp = backend.properties().last_update_date.isoformat()
        self.coords = backend.configuration().coords
        self.nodes = {}
        for i, (x, y) in enumerate(self.coords):
            prop = backend.target.qubit_properties[i]
            self.nodes[i] = dict(chip=name, stamp=self.stamp, site=i, x=x, y=y,
                                 readout=backend.target["measure"][i,].error,
                                 sx=backend.target["sx"][i,].error,
                                 t1_us=None if prop.t1 is None else prop.t1 * 1e6,
                                 t2_us=None if prop.t2 is None else prop.t2 * 1e6)
        self.edges = {}
        self.neighbors = {i: set() for i in self.nodes}
        for (a, b), prop in backend.target[self.gate].items():
            good = (prop.error < .15 and max(self.nodes[i]["readout"] for i in (a, b)) < .25
                    and all(self.nodes[i][t] is not None for i in (a,b) for t in ("t1_us","t2_us")))
            self.edges[a, b] = dict(chip=name, gate=self.gate, src=a, dst=b,
                                    error=prop.error, duration_ns=prop.duration * 1e9, eligible=good)
            if good:
                self.neighbors[a].add(b)
                self.neighbors[b].add(a)
        self.errors = {}
        self.assignment = {}
        for entry in NoiseModel.from_backend(backend).to_dict()["errors"]:
            wires, = entry["gate_qubits"]
            if entry["type"] == "roerror":
                self.assignment[wires[0]] = np.asarray(entry["probabilities"])
            elif entry["operations"][0] in (self.gate, "x", "sx", "rz"):
                self.errors[entry["operations"][0], tuple(wires)] = entry

    def cost(self, path):
        # One readout per qubit and one native gate per link. Used only to rank.
        total = sum(self.nodes[q]["readout"] for q in path)
        for a, b in zip(path, path[1:]):
            total += min(self.edges[e]["error"] for e in [(a,b), (b,a)] if e in self.edges)
        return total

    @cache
    def paths(self, length):
        def extend(path):
            if len(path) == length:
                if (length == 1 and self.nodes[path[0]]["readout"] < .25) or path[0] < path[-1]:
                    yield path
                return
            for nxt in sorted(self.neighbors[path[-1]]):
                if nxt not in path:
                    yield from extend((*path, nxt))
        return sorted((p for i in self.nodes for p in extend((i,))),
                      key=lambda p: (self.cost(p), p))

    def select(self, rank, length, count=1):
        options = self.paths(length)
        selected = []
        for _ in range(count):
            if not options:
                raise ValueError(f"No suitable {length}-site path remains on {self.name}")
            pick = options[round((len(options)-1) * RANKS[rank])]
            selected.append(pick)
            options = [p for p in options if set(pick).isdisjoint(p)]
        return selected


class Region:
    """Retain the actual directed edges between selected sites, including chords."""
    def __init__(self, chip, path):
        self.chip, self.path = chip, tuple(path)
        if len(set(path)) != len(path):
            raise ValueError("Physical sites must be distinct")
        local = {site: i for i, site in enumerate(path)}
        links = [(local[a], local[b]) for (a, b), edge in chip.edges.items()
                 if a in local and b in local and edge["eligible"]]
        self.graph = CouplingMap(links)
        if self.graph.size() != len(path) or not self.graph.is_connected():
            raise ValueError("Region is disconnected or has excluded qubits")
        snapshot = NoiseModel()
        for (gate, sites), error in chip.errors.items():
            if all(q in local for q in sites):
                snapshot.add_quantum_error(QuantumError.from_dict(error), gate, [local[q] for q in sites])
        twoq = NoiseModel()
        twoq.add_all_qubit_quantum_error(depolarizing_error(.02, 2), chip.gate)
        self.engines = {key: AerSimulator(method="density_matrix", noise_model=model,
                                          max_parallel_threads=1, seed_simulator=SEED)
                        for key, model in (("ideal", None), ("snapshot", snapshot), ("twoq", twoq))}

    def compile(self, circuit, layout):
        compiled = transpile(circuit, basis_gates=["rz", "sx", "x", self.chip.gate],
                             coupling_map=self.graph, initial_layout=list(layout),
                             routing_method="basic", optimization_level=1, seed_transpiler=SEED)
        order = [None] * circuit.num_clbits
        edges = []
        for op in compiled.data:
            q = tuple(compiled.find_bit(bit).index for bit in op.qubits)
            if op.name == "measure":
                order[compiled.find_bit(op.clbits[0]).index] = self.path[q[0]]
            if op.name == self.chip.gate:
                physical = tuple(self.path[i] for i in q)
                if not self.chip.edges[physical]["eligible"]:
                    raise ValueError(f"Invalid link {physical}")
                edges.append(physical)
        info = dict(initial=ids(self.path[i] for i in layout), measured=ids(order),
                    native=self.chip.gate, gates=len(edges), depth=compiled.depth(),
                    links=" ".join(ids(edge) for edge in edges),
                    sum_gate_error=sum(self.chip.edges[e]["error"] for e in edges),
                    sum_readout=sum(self.chip.nodes[q]["readout"] for q in order))
        compiled.remove_final_measurements()
        compiled.save_probabilities([self.path.index(i) for i in order])
        return compiled, order, info

    def run(self, circuits, models=MODELS):
        """Batch density matrix calculations and apply readout on the final wires."""
        compiled, orders, metrics = zip(*(self.compile(qc, layout) for qc, layout in circuits))
        results = [{} for _ in compiled]
        for model, engine in self.engines.items():
            if model not in models and not (model == "ideal" and "readout" in models):
                continue
            result = engine.run(list(compiled), shots=1).result()
            if not result.success:
                raise RuntimeError(result.status)
            for i, order in enumerate(orders):
                p = np.asarray(result.data(i)["probabilities"])
                if p.min() < -1e-10 or not np.isclose(p.sum(), 1):
                    raise ValueError("Invalid probability distribution")
                p = np.maximum(p, 0) / np.maximum(p, 0).sum()
                if model in models and model != "snapshot":
                    results[i][model] = p
                if model == "snapshot" or (model == "ideal" and "readout" in models):
                    # One factor per physical wire. Avoid the 4**width assignment matrix.
                    for j, site in enumerate(order):
                        cube = p.reshape(-1, 2, 2**j)
                        p = np.einsum("ijk,jl->ilk", cube, self.chip.assignment[site]).reshape(-1)
                    results[i]["readout" if model == "ideal" else model] = p
        return list(zip(results, metrics))
