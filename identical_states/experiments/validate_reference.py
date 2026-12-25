"""Independent checks for the one-bit reference and the counts in Study IV."""
from itertools import product

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, Pauli, Statevector
from scipy.stats import binom

from chip import Chip, Region, MODELS, DEVICES, ids
from circuits import bell
from reference_bit import AXES, build, read, exact_power, ALPHA

close = np.testing.assert_allclose
I, X, Y, Z = (Pauli(p).to_matrix() for p in AXES)


def known_target():
    basis = []
    for i in range(4):
        circuit = QuantumCircuit(2)
        bell(circuit, 0, i)
        basis.append(Statevector.from_instruction(circuit).data)
    V = np.array(basis).T
    sigma = V @ np.diag([.55, .25, .15, .05]) @ V.conj().T
    rho = sigma + .18*(np.outer(V[:, 0], V[:, 1]) + np.outer(V[:, 1], V[:, 0]))
    u = (I + (X+Y+Z)/np.sqrt(3))/2
    phi = np.kron(u, u)
    other = (sigma-.20*phi)/.80
    assert DensityMatrix(other).is_valid() and DensityMatrix(rho).is_valid()
    close(1/np.trace(np.linalg.solve(sigma, phi)), 99/412)
    close(.20*phi+.80*other, sigma, atol=1e-13)
    circuit = QuantumCircuit(4)
    for i in (0, 1):
        circuit.cx(i, i+2)
        circuit.h(i)
    def law(state, probe):
        return DensityMatrix(np.kron(probe, state)).evolve(circuit).probabilities()
    close(law(rho, sigma), law(sigma, sigma))
    responses = [np.trace(np.kron(v, w) @ phi) for v, w in product([I, X, Y, Z], repeat=2)]
    close(min(abs(t) for t in responses), 1/3)
    diff = law(rho, phi)-law(sigma, phi)
    close(diff @ np.array([(-1)**((j >> 2) & 1) for j in range(16)]), .36/np.sqrt(3))
    print("Verified the 20% reference, its maximum weight and the hidden coherence change.")


def separation():
    """Check the sharp value from full probabilities on anisotropic Bell detectors."""
    circuit = QuantumCircuit(4)
    for i in (0, 1):
        circuit.cx(i, i+2)
        circuit.h(i)
    dim = 4
    unit = np.eye(dim)
    products = [np.kron(a, b) for a, b in product([I, X, Y, Z], repeat=2)][1:]
    flips = [.02, .13, .08, .04]  # loss rates on the four output bits, low bit first
    channel = np.array([[1.]])
    for e in flips:
        channel = np.kron([[1-e, e], [e, 1-e]], channel)
    # Compute attenuation from the parity masks independently of the circuit.
    def relative_mask(i):
        return [0, 1, 5, 4][i % 4] + 2*[0, 1, 5, 4][i // 4]
    gain = [np.prod([1-2*e for j, e in enumerate(flips) if relative_mask(i) & (1 << j)])
            for i in range(1, 16)]
    weights = np.array(gain)**-2
    total = weights.sum()
    weights /= total
    f = .10
    for Q in products:
        rho = (unit+.30*Q)/dim
        cost = 0.
        for w, P in zip(weights, products):
            conditional = [DensityMatrix(np.kron((unit+t*P)/dim, rho)).evolve(circuit)
                           .probabilities() @ channel for t in [1, -1]]
            for j in (0, 1):
                observed = (1-f)*conditional[j] + f*conditional[1-j]
                cost += .5*w*16*np.sum((observed-1/16)**2)
        close(cost, .30**2*(1-2*f)**2/total, atol=1e-13, rtol=0)
    print("Verified the sharp separation on all 15 two-qubit alternatives.")


def full_circuit(name):
    """Compare a four-wire Aer simulation to two fitted two-site responses."""
    chip = Chip(name)
    path, = chip.select("high", 10)
    region = Region(chip, path[:4])
    rows = [x for x in read("reference_bit_response")
            if x["chip"] == name and x["placement"] == "high"]
    rho = QuantumCircuit(4)
    rho.h(0)
    rho.cx(0, 2)
    rho.ry(.71, 2)
    rho.rz(-.38, 0)
    start = DensityMatrix.from_instruction(rho)
    state = start.probabilities()
    close(state.sum(), 1.)
    ops = [I, X, Y, Z]
    tensor = np.array([[np.trace(start.data @ np.kron(np.kron(I, b), np.kron(I, a))).real
                        for b in ops] for a in ops])
    maximum = 0.
    for axes in ("YY", "ZX", "XY"):
        for rule in ("keep", "erase", "direct"):
            expected = {}
            for model in MODELS:
                vectors = []
                for j, axis in enumerate(axes):
                    row, = (r for r in rows if (r["profile"], r["rule"], r["axis"], r["pair"])
                            == (model, rule, axis, ids(path[2*j:2*j+2])))
                    vectors.append(np.array([float(row[p]) for p in AXES]))
                expected[model] = vectors[0] @ tensor @ vectors[1]
            scores = dict.fromkeys(MODELS, 0.)
            choices = [(None, None)] if rule == "direct" else list(product(range(2), repeat=2))
            for bits in choices:
                k = (1 if rule == "direct" else 2)
                circuit = QuantumCircuit(4, 2*k)
                for j, (axis, bit) in enumerate(zip(axes, bits)):
                    local = build(axis, bit)
                    circuit.compose(local, [2*j, 2*j+1], list(range(j*k, (j+1)*k)), inplace=True)
                compiled, order, _ = region.compile(circuit, range(4))
                qc = QuantumCircuit(4)
                qc.set_density_matrix(start)
                qc.compose(compiled, inplace=True)
                factor = (-1)**sum(bits) if rule == "keep" else 1
                sign = np.ones(4**k) * factor
                for j, axis in enumerate(axes):
                    val = np.arange(4**k) >> (k*j)
                    x, z = 1-2*(val & 1), 1-2*((val >> 1) & 1)
                    sign *= x if rule == "direct" else {"X": x, "Z": z, "Y": -x*z}[axis]
                readout = np.array([[1.]])
                for q in order:
                    readout = np.kron(chip.assignment[q], readout)
                for key, engine in region.engines.items():
                    prob = engine.run(qc, shots=1).result().data(0)["probabilities"]
                    for mode in (("ideal", "readout") if key == "ideal" else (key,)):
                        adjusted = readout @ sign if mode in ("snapshot", "readout") else sign
                        scores[mode] += prob @ adjusted / len(choices)
            for model in MODELS:
                maximum = max(maximum, abs(expected[model]-scores[model]))
                close(expected[model], scores[model], atol=1e-10, rtol=0)
    print(name, "maximum entangled-input sign discrepancy", maximum)


def check_power():
    # Enumerate all binomial counts independently of the vectorized calculation.
    m = np.array([120, 211, 240])
    b = np.array([.01, -.023, .081])
    A = np.array([[.81, .01, 0.], [.02, .77, -.03], [0., .02, .59]])
    null, power = exact_power(b, A, m)
    accept = np.ones(4)
    for i, n in enumerate(m):
        q = np.arange(n+1)
        probs = (1+b[i]+.30*np.r_[0., A[i]])/2
        pmfs = binom.pmf(q[None, :], n, probs[:, None])
        lower = pmfs[0].cumsum()
        upper = pmfs[0, ::-1].cumsum()[::-1]
        accept *= pmfs[:, np.minimum(lower, upper) > ALPHA/6].sum(axis=1)
    close(1-accept, np.r_[null, power], atol=1e-12)
    rows = read("reference_bit")
    assert len(rows) == 720 and max(float(r["false_alarm"]) for r in rows) < .045
    summary = {}
    for r in rows:
        assert int(r["budget"]) == 240*(4**int(r["n"])-1)
        if r["profile"] == "snapshot" and float(r["tag_error"]) == 0:
            key = r["chip"], r["placement"], int(r["n"])
            summary.setdefault(key, {})[r["rule"], r["schedule"]] = r
    lost, exceptions = 0, []
    for key, data in summary.items():
        a, w, d = (data[key] for key in [("keep", "uniform"), ("keep", "weighted"),
                                         ("direct", "weighted")])
        assert float(a["min_power"]) < float(w["min_power"])
        if float(w["min_power"]) >= float(d["min_power"]):
            exceptions.append(key)
        assert float(w["min_gain_lower"]) >= .998*float(w["min_gain_upper"])
        lost += float(w["mean_power"]) < float(a["mean_power"])
    assert len(summary) == 30 and lost == 14
    assert sorted(exceptions) == [("torino", "middle", n) for n in range(1,5)]
    print("Verified binomial tails, 720 configurations and 30 matched comparisons.")
    extra = read("relay")
    assert len(extra) == 240
    for r in extra:
        if r["profile"] == "snapshot":
            summary[r["chip"], r["placement"], int(r["n"])][r["rule"], "weighted"] = r
    scores = np.array([[float(g[rule, "weighted"]["min_power"])
                        for rule in ("keep", "direct", "relay", "select")]
                       for g in summary.values()])
    keep, direct, relay, selected = scores.T
    assert np.sum(relay > direct) == 5 and np.all(selected > keep)
    assert np.sum(selected > direct+1e-10) == 12
    assert np.sum(abs(selected-direct) < 1e-10) == 18
    print("Verified the additional 240 detector controls.")


if __name__ == "__main__":
    known_target()
    separation()
    check_power()
    for name in DEVICES:
        full_circuit(name)
