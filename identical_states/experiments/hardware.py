"""Exact gate-noisy probabilities from Aer plus final readout assignment."""
from functools import lru_cache

import numpy as np
from qiskit import transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error
from qiskit_ibm_runtime.fake_provider import FakeSherbrooke

PROFILES = ("ideal", "readout", "ecr", "snapshot")
SEED = 241219
PATH = [0, 1, 2, 3, 4]


class Hardware:
    def __init__(self):
        backend = FakeSherbrooke()
        self.graph = backend.coupling_map.reduce(PATH)
        snapshot = NoiseModel.from_backend(backend)
        self.assignment = {err["gate_qubits"][0][0]: np.array(err["probabilities"])
                           for err in snapshot.to_dict()["errors"]
                           if err["type"] == "roerror"}
        gates = NoiseModel()
        gates.add_all_qubit_quantum_error(depolarizing_error(0.02, 2), ["ecr"])
        self.engines = {name: AerSimulator(method="density_matrix", noise_model=noise,
                                           max_parallel_threads=1, seed_simulator=SEED)
                        for name, noise in [("ideal", None), ("ecr", gates),
                                            ("snapshot", snapshot)]}
        print(f"{backend.name}, {backend.properties().last_update_date}, path {PATH}")

    def probabilities(self, circuit, layout, *, calibration_state=None):
        compiled = transpile(circuit, coupling_map=self.graph, initial_layout=list(layout),
                             basis_gates=["rz", "sx", "x", "ecr"], optimization_level=1,
                             seed_transpiler=SEED, routing_method="basic")
        counts = (compiled.count_ops().get("ecr", 0), compiled.depth())
        # Follow the *final* permutation, including any routing swaps.
        wires = {compiled.find_bit(op.clbits[0]).index: compiled.find_bit(op.qubits[0]).index
                 for op in compiled.data if op.name == "measure"}
        order = [wires[i] for i in range(circuit.num_clbits)]
        assignment = np.array([[1.]])
        for q in order:
            assignment = np.kron(self.assignment[q], assignment)
        compiled.remove_final_measurements()
        if calibration_state is not None:
            # Supply one ideal calibration qubit at the analyzer input. No
            # preparation gates contribute to this separate tomography model.
            from qiskit import QuantumCircuit
            if len(layout) != 1:
                raise ValueError("Expected one logical calibration wire")
            init = QuantumCircuit(len(PATH))
            vector = np.zeros(2**len(PATH), complex)
            vector[[0, 1 << layout[0]]] = calibration_state
            init.set_density_matrix(np.outer(vector, vector.conj()))
            compiled = init.compose(compiled)
        compiled.save_probabilities(order)
        probs = {}
        for key, engine in self.engines.items():
            result = engine.run(compiled, shots=1).result()
            if not result.success:
                raise RuntimeError(result.status)
            data = np.asarray(result.data(0)["probabilities"])
            # save_probabilities precedes readout. Apply the snapshot assignment once.
            probs[key] = data @ assignment if key == "snapshot" else data
        probs["readout"] = probs["ideal"] @ assignment
        for key, p in probs.items():
            if p.min() < -1e-10 or not np.isclose(p.sum(), 1):
                raise ValueError((key, p))
            probs[key] = p.clip(0) / p.clip(0).sum()
        return probs, counts

    @lru_cache(maxsize=None)
    def bell_probabilities(self, kind, axes, layout, candidate, probe):
        from circuits import Setting, build
        circuit = build(Setting(0, kind, layout, (), axes), candidate, probe)
        return self.probabilities(circuit, layout)
