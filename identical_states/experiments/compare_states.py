"""Compare one to six qubits using complete local Pauli scans on three placements.

Inputs are states *at* the analyzer. Local measurement effects include calibrated
single-qubit operations and readout. No preparation or two-qubit operations occur.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import DensityMatrix, Pauli
from qiskit_aer.noise import QuantumError

from chip import Chip, DEVICES, RANKS, MODELS
from circuits import PAIRS, rotate, signs
from hardware import SEED
from statistics_test import radius

PAULIS = np.array([Pauli(label).to_matrix() for label in "IXYZ"])


def read_state(path):
    state = np.array(json.loads(path.read_text()), dtype=complex)
    if (state.ndim != 2 or state.shape[0] != state.shape[1] or
            state.shape[0] not in (2, 4, 8, 16, 32, 64) or not np.isfinite(state).all()
            or not DensityMatrix(state).is_valid(atol=1e-10, rtol=1e-10)):
        raise ValueError(f"{path} must contain a positive Hermitian matrix of trace one on 1 to 6 qubits")
    return state


def placements(chip, n, rank, requested):
    if requested:
        paths = [tuple(map(int, s.split(","))) for s in requested]
        if len(paths) != 3 or any(len(p) != n or len(set(p)) != n or
                                  not set(p).issubset(chip.nodes) for p in paths):
            raise ValueError(f"Supply three --sites arguments each with {n} distinct physical IDs")
        return paths
    if rank is None and n == 2 and chip.name == "sherbrooke":
        return PAIRS
    return chip.select(rank or "low", n, 3)


def analyzer_signs(chip, paths, profile):
    """Calibrate the noisy sign E from responses to |0>, |1>, |+>, |+i>."""
    states = [DensityMatrix.from_label(s) for s in ["0", "1", "+", "r"]]
    result = {}
    for axis in "XYZ":
        qc = QuantumCircuit(1)
        rotate(qc, 0, axis)
        circuit = transpile(qc, basis_gates=["rz", "sx", "x"], optimization_level=1)
        for site in sorted({q for path in paths for q in path}):
            inputs = states.copy()
            for op in circuit.data:
                inputs = [state.evolve(op.operation) for state in inputs]
                error = chip.errors.get((op.name, (site,)))
                if profile == "snapshot" and error is not None:
                    channel = QuantumError.from_dict(error).to_quantumchannel()
                    inputs = [state.evolve(channel) for state in inputs]
            assignment = chip.assignment[site] if profile in ("snapshot","readout") else np.eye(2)
            zero, one, plus, plus_i = [state.probabilities() @ assignment @ [1., -1.]
                                        for state in inputs]
            c = (zero + one) / 2
            result[site, axis] = np.einsum("i,ijk->jk", [c, plus-c, plus_i-c, zero-c], PAULIS)
    return result


def local_model(obs, site):
    # A 6 x 4 map from Pauli coefficients to [identity, sign] on each axis.
    rotations = np.array([obs[site, key] for key in "XYZ"])
    model = np.stack([np.broadcast_to(PAULIS[0], rotations.shape), rotations], axis=1)
    response = np.einsum("abij,kji->abk", model, PAULIS).real.reshape(6, 4) / 2
    effects = (PAULIS[0] + rotations[:, None] * np.array([1,-1])[None,:,None,None]) / 2
    return effects, np.linalg.svd(response, compute_uv=False)[-1]


def outcome_law(state, factors):
    """Trace against local effects, keeping bit 0 least significant in each outcome."""
    n = len(factors)
    tensor = state.reshape((2,) * (2*n))
    for i, effects in enumerate(reversed(factors)):
        tensor = np.tensordot(tensor, effects, axes=([0, n-i], [3, 2]))
    axes = list(range(0, 2*n, 2)) + list(range(1, 2*n, 2))
    law = tensor.transpose(axes).real.reshape(3**n, 2**n)
    if law.min() < -1e-9 or not np.allclose(law.sum(axis=1), 1.):
        raise ValueError("Invalid outcome probabilities")
    law = law.clip(0)
    return law / law.sum(axis=1, keepdims=True)


def compare(rho, sigma, observables, m, seed, tolerance, paths=PAIRS):
    n = len(paths[0])
    features = 3**n * (2**n - 1)
    parities = signs(2**n, range(1, 2**n))
    rng = np.random.default_rng(seed)
    gaps, sensitivity = [], 1.
    for path in paths:
        factors, singular = zip(*(local_model(observables, site) for site in path))
        sensitivity = min(sensitivity, float(np.prod(singular)))
        samples = [rng.multinomial(m, outcome_law(state, factors)) for state in (rho, sigma)]
        gaps.append(float(np.abs((samples[0] - samples[1]) @ parities).max() / m))
    t = float(np.median(gaps))
    tau = float(radius(3 * features, m))
    lower = max(0., (t - tau) / 2)
    upper = (min(1., np.sqrt(features) * (t + tau) / (2 * sensitivity))
             if sensitivity > 1e-10 else 1.)
    return dict(n=n, layouts=paths, executions=6 * 3**n * m, block_gaps=gaps, threshold=tau,
                min_response=sensitivity, reject_equality=t > tau, distance_interval=[lower, upper],
                proximity="within tolerance" if upper <= tolerance else
                "outside tolerance" if lower > tolerance else "inconclusive",
                tolerance=tolerance, confidence=.95,
                reference_distance=float(np.abs(np.linalg.eigvalsh(rho - sigma)).sum() / 2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rho", type=Path, help="candidate JSON in computational order")
    parser.add_argument("sigma", type=Path, help="target JSON in computational order")
    parser.add_argument("--chip", choices=DEVICES, default="sherbrooke")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--placement", choices=RANKS)
    layout.add_argument("--sites", action="append", help="comma-separated IDs in logical order, supply three times")
    parser.add_argument("--profile", choices=(*MODELS, "ecr"), default="snapshot")
    parser.add_argument("--shots", type=int, default=10000, help="per basis, arm and layout")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--tolerance", type=float, default=.10)
    args = parser.parse_args()
    if args.shots < 1 or not 0 <= args.tolerance <= 1:
        parser.error("Use positive shots and tolerance in [0,1]")
    first, second = read_state(args.rho), read_state(args.sigma)
    if first.shape != second.shape:
        parser.error("Both states must have the same number of qubits")
    backend = Chip(args.chip)
    selected = placements(backend, len(first).bit_length()-1, args.placement, args.sites)
    obs = analyzer_signs(backend, selected, args.profile)
    report = compare(first, second, obs, args.shots, args.seed, args.tolerance, selected)
    print(json.dumps(dict(chip=args.chip, snapshot=backend.stamp, profile=args.profile, **report), indent=2))
