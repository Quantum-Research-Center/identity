"""Small Qiskit circuits. Bit 0 is the least significant bit throughout."""
from dataclasses import dataclass
from itertools import product

import numpy as np
from qiskit import QuantumCircuit

BASES = tuple("".join(pair) for pair in product("XYZ", repeat=2))
PAIRS = [(0, 1), (2, 3), (3, 4)]
REGISTERS = [(0, 1, 2, 3), (4, 3, 2, 1), (1, 0, 3, 2)]


@dataclass(frozen=True)
class Setting:
    block: int
    kind: str
    layout: tuple
    masks: tuple  # each score is (-1)**parity(outcome & mask)
    axes: str = ""
    probes: tuple = ()  # equally weighted Bell labels of the second register


def bell(circuit, start, label):
    """0,1,2,3 = Phi+, Phi-, Psi+, Psi-. Label 4 is a coherence control."""
    if label == 4:
        return  # |00>
    circuit.h(start)
    circuit.cx(start, start + 1)
    if label & 1:
        circuit.z(start)
    if label & 2:
        circuit.x(start + 1)


def rotate(circuit, wire, axis):
    if axis == "Y":
        circuit.sdg(wire)
    if axis in "XY":
        circuit.h(wire)


def analyzer(circuit, kind, axes):
    if kind == "inverse":
        circuit.cx(0, 1)
        circuit.h(0)
    elif kind == "controlled":
        circuit.h(4)
        for i in range(2):
            circuit.cswap(4, i, i + 2)
        circuit.h(4)
    elif kind == "bell":
        for i in range(2):
            circuit.cx(i, i + 2)
            circuit.h(i)
    elif kind == "tilt":
        for wire, signs in enumerate(("+++", axes)):
            x, y, z = [1 if s == "+" else -1 for s in signs]
            circuit.rz(-np.arctan2(y, x), wire)
            circuit.ry(-np.arccos(z / np.sqrt(3)), wire)
    elif kind == "pauli":
        for i, axis in enumerate(axes):
            rotate(circuit, i, axis)
    else:
        raise ValueError(kind)


def build(setting, candidate, probe=None):
    size = len(setting.layout)
    wires = [4] if setting.kind == "controlled" else list(range(size))
    circuit = QuantumCircuit(size, len(wires))
    bell(circuit, 0, candidate)
    if probe is not None:
        bell(circuit, 2, probe)
    circuit.barrier()  # keep the analyzer separate from preparation
    analyzer(circuit, setting.kind, setting.axes)
    circuit.measure(wires, range(len(wires)))
    return circuit


def signs(outcomes, masks):
    return np.array([[(-1)**((x & mask).bit_count()) for mask in masks]
                     for x in range(outcomes)], dtype=float)


def swap_sign():
    """Outcome 11 on either transverse pair contributes a minus sign."""
    return np.array([(-1)**((x & (x >> 2) & 3).bit_count()) for x in range(16)])
