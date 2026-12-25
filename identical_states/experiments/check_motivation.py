"""Exact, noiseless checks for the introductory four-qubit example.

Paper sites 1 and 3 are Qiskit wires 0 and 2. Probabilities use no sampling.
The one-control circuit is the downstream use of the state. It is separate
from the single-layer measurements available to the laboratory.
"""
from itertools import product
from math import ceil, log
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, Pauli, partial_trace
from scipy.stats import binom

close = np.testing.assert_allclose


def copied_sign_source(copy_probability):
    """On a fraction of runs, wire 2 inherits the X sign of wire 0."""
    rotation = QuantumCircuit(4)
    rotation.h(range(4))
    p = np.zeros(16)
    for j in range(16):
        p[j] += (1-copy_probability)/16
        with_copy = (j & ~(1 << 2)) | ((j & 1) << 2)
        p[with_copy] += copy_probability/16
    return DensityMatrix(np.diag(p)).evolve(rotation)


def bell_law(rho, pairs, cycles):
    qc = QuantumCircuit(4)
    for (a,b), k in zip(pairs, cycles):
        for _ in range(k):
            qc.sdg(b)
            qc.h(b)
        qc.cx(a,b)
        qc.h(a)
    return rho.evolve(qc).probabilities()


def trace_readout(rho):
    # The right tensor factor supplies the least significant qubit (the control).
    joint = rho.tensor(DensityMatrix.from_label("0"))
    qc = QuantumCircuit(5)
    qc.h(0)
    qc.cx(0,1)
    qc.cx(0,3)
    qc.h(0)
    return joint.evolve(qc).probabilities([0])[0]


def best_output_bit(rho, sigma):
    """Rotate the largest half of the difference spectrum onto output bit zero."""
    d = len(rho)
    n = d.bit_length() - 1
    assert d == 2**n and n > 0
    eigenvalues, columns = np.linalg.eigh(rho - sigma)
    circuit = QuantumCircuit(n)
    circuit.unitary(columns[:, ::-1].conj().T, range(n))

    def prob_zero(matrix):
        # Reading Qiskit's most significant bit selects the first d/2 rows.
        return DensityMatrix(matrix).evolve(circuit).probabilities([n - 1])[0]

    baseline, actual = prob_zero(sigma), prob_zero(rho)
    close(actual - baseline, eigenvalues[d//2:].sum(), atol=1e-12)
    close(actual - baseline, np.abs(eigenvalues - np.median(eigenvalues)).sum()/2,
          atol=1e-12)
    return baseline, actual


def check_one_bit_identity():
    """Finite matrix checks of the median identity, including a case with R < D."""
    rng = np.random.default_rng(241219)
    for d in [2, 4, 8, 16, 32]:
        def draw_state():
            a = rng.normal(size=(d,d)) + 1j*rng.normal(size=(d,d))
            return (a@a.conj().T) / np.linalg.norm(a, "fro")**2

        sigma = np.eye(d)/d
        pure = np.zeros_like(sigma)
        pure[0,0] = 1
        close(best_output_bit(pure, sigma), [.50, 1.])
        for _ in range(20):
            best_output_bit(draw_state(), draw_state())
    print("Checked the median formula with 100 random state pairs and five pure inputs.")


def check_study_states():
    """Each alternative changes the weight of a different rank-eight projector."""
    from graph_aer import reflections
    from pooling import mixed_direction, vector
    from validate_pooling import state
    single = np.zeros(255)
    single[3*4**3-1] = .30
    candidates = [single, vector(4,4), mixed_direction(4), *reflections()]
    assert len(candidates) == 19
    I = np.eye(16)
    for coefficients in candidates:
        rho = state(coefficients)
        Q = (16*rho-I)/.30
        close(Q, Q.conj().T, atol=1e-12)
        close(Q @ Q, I, atol=1e-12)
        level = (I+Q)/2
        close(np.trace(level)/16, .5, atol=1e-12)
        close(np.trace(level@rho), .65, atol=1e-12)
        close(best_output_bit(rho, I/16), [.50, .65], atol=1e-12)
    print(f"Verified a separate 50% to 65% event for each of {len(candidates)} study alternatives.")


def verify():
    P = Pauli("IXIX").to_matrix()
    I = np.eye(16)
    sigma = DensityMatrix(I/16)
    rho = copied_sign_source(.30)
    close(rho.data,(I+.30*P)/16,atol=1.e-14)
    close(np.linalg.eigvalsh(P),np.repeat([-1,1],8))
    close(np.abs(np.linalg.eigvalsh(rho.data-sigma.data)).sum()/2,.15)
    for state, p in [(sigma,.50),(rho,.65)]:
        close(state.probabilities(),np.ones(16)/16)
        for traced in [(0,1),(2,3)]:
            close(partial_trace(state,traced).data,np.eye(4)/4,atol=1.e-14)
        for rotations in product(range(3),repeat=2):
            close(bell_law(state,[(0,1),(2,3)],rotations),np.ones(16)/16)
        close(bell_law(state,[(0,2),(1,3)],(0,0))[::2].sum(),p)
        qc = QuantumCircuit(4)
        qc.h([0,2])
        xx = state.evolve(qc).probabilities([0,2])
        close(xx[0]+xx[3],p)
        close(np.trace(state.data @ ((I+P)/2)),p)
        close(trace_readout(state),p)
        print(f"Probability of +1 energy and probability of control zero: {p:.2f}")
    print("Checked all 16 strings, both reduced pairs, nine paired-basis settings and the trace circuit.")
    for gain in (1.,.9**2):
        delta=.15
        m=ceil(2*log(40)/(gain*delta)**2)
        counts=np.arange(m+1)
        reject=np.abs(2*counts/m-1)>=gain*delta
        false_alarm=binom.pmf(counts[reject],m,.5).sum()
        detection=binom.pmf(counts[reject],m,.5+gain*delta).sum()
        assert false_alarm<=.05 and detection>=.90
        print(f"Known product, gain {gain:.2f}, {m} copies. False alarms {false_alarm:.6f}, detection {detection:.6f}.")


if __name__=="__main__":
    verify()
    check_one_bit_identity()
    check_study_states()
