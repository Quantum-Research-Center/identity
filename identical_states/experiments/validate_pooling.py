"""Independent numerical checks for the fixed-schedule study. No datasets overwritten."""
from itertools import product
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, Pauli
from chip import Chip, Region
from reference_bit import build
from pooling import (read, known_bell, mixed_direction, vector, Design, jobs, make,
                     AX, CHIPS, hardware, response, exact_peak, TEST, CAL)

close = np.testing.assert_allclose


def state(r):
    n = (len(r)+1).bit_length()//2
    matrix = np.eye(2**n, dtype=complex)
    words = list(product(AX, repeat=n))[1:]
    for c, word in zip(r, words):
        if c:
            matrix += c*Pauli("".join(word[::-1])).to_matrix()
    return matrix/(2**n)


def alternatives():
    for n in range(1, 6):
        for r in [vector(n,k) for k in range(n+1)]+[mixed_direction(n)]:
            rho = state(r)
            assert DensityMatrix(rho).is_valid()
            close(np.linalg.eigvalsh(rho)*(2**n), np.repeat([.7,1.3], 2**(n-1)))
    q, alts = known_bell()
    close(np.linalg.eigvalsh(state(q)), [.05,.15,.25,.55])
    for name, dist in (("coherence",.18),("population",.15)):
        close(abs(np.linalg.eigvalsh(state(q)-state(alts[name]))).sum()/2, dist)
    print("Verified all state spectra, Bell recipe and distances.")


def check_laws(chip, rank):
    # Compare all 4 recorded probabilities with one noisy, four-wire Aer
    # simulation. Include the asymmetric detector and the recentering coin.
    _, paths = hardware()
    path = list(map(int, paths[chip,rank][:4]))
    region = Region(Chip(chip), path)
    mat = np.zeros((16,16), dtype=complex)
    pos = [0,1,4,5]
    r = mixed_direction(2)
    mat[np.ix_(pos, pos)] = state(r)
    worst = 0.
    for route in ["direct", "select"]:
        D = Design(response(2, chip, rank, "snapshot", route)[0])
        theory = D.laws(r)
        for k, basis in enumerate(D.settings):
            circuit = QuantumCircuit(4, 2)
            coin = np.array([[1.]])
            for j, axis in enumerate(basis):
                pair = "-".join(map(str,path[2*j:2*j+2]))
                def row(name):
                    x, = (x for x in read(name+"_response") if x["chip"]==chip and
                          x["placement"]==rank and x["pair"]==pair and x["axis"]==AX[axis]
                          and x["profile"]=="snapshot" and x.get("rule","direct")=="direct")
                    return x
                direct, relay = row("reference_bit"), row("relay")
                def strength(x):
                    return float(x[AX[axis]])/(1+abs(float(x["I"])))
                copy = route=="select" and strength(relay)>strength(direct)+1e-12
                bit = "relay" if copy else None
                circuit.compose(build(AX[axis], bit), [2*j,2*j+1], [j], inplace=True)
                b = float((relay if copy else direct)["I"])
                prob0 = (1+(np.array([1.,-1.])-b)/(1+abs(b)))/2
                coin = np.kron(np.column_stack([prob0,1-prob0]), coin)
            compiled, order, _ = region.compile(circuit, range(4))
            test = QuantumCircuit(4)
            test.set_density_matrix(mat)
            test.compose(compiled, inplace=True)
            p = region.engines["snapshot"].run(test, shots=1).result().data(0)["probabilities"]
            # The archived Aer channels can lose <1e-9 of numerical trace.
            # Check the loss separately before comparing normalized laws.
            close(p.sum(), 1., atol=1e-9, rtol=0)
            physical = (p / p.sum()) @ np.kron(*[region.chip.assignment[q] for q in order[::-1]]) @ coin
            close(physical, theory[k], atol=1e-10, rtol=0)
            worst = max(worst, abs(physical-theory[k]).max())
    print(chip, "maximum full-record discrepancy", worst)


def math_checks():
    for n in range(1,6):
        g = response(n,"none","none","stress","none")[0]
        D = Design(g)
        weights = (g**(-4/3))
        weights = weights/weights.sum(axis=1,keepdims=True)
        p = weights[np.arange(n), D.settings-1].prod(axis=1)
        cover = (D.combine @ np.repeat(p, D.d-1))
        close(np.sum(1/(D.visibility**4*cover**2)), D.limit**2)
        # Every partial derivative of the convex criterion is identical.
        grad = (-2/(D.visibility**4*cover**3))[D.ids].reshape(len(p),-1).sum(axis=1)
        close(grad, -2*D.limit**2)
        ideal = Design(np.ones_like(g))
        close(ideal.limit**2,28**n-1)
        close((3**n)**2*np.sum(1/ideal.reps),30**n-3**n)
    # Enumerate all signs for n=1, four observations per axis. Compare
    # the quadratic estimate with its literal off-diagonal pair sum.
    g = np.array([.8,.7,.6])
    rho = np.array([.15,.3,.45])
    sig = np.array([-.1,.11,0])
    signs = np.array(list(product([-1.,1.], repeat=12))).reshape(-1,3,4)
    null = np.repeat(1/4096, 4096)
    S = signs.sum(axis=-1)
    U = ((S*S-4)/(12*g*g)).sum(axis=1)
    close(null @ (U*U),np.sum(2/(12*g**4)))
    centered = signs/g[None,:,None]-sig[None,:,None]
    brute = sum((centered[:,:,i]*centered[:,:,j]).sum(axis=1)
                for i in range(4) for j in range(i))/6
    mass = np.prod((1+signs*(rho*g)[None,:,None])/2,axis=(1,2))
    close(brute @ mass, np.sum((rho-sig)**2))
    close(brute, U-(S*sig/(2*g)).sum(axis=1)+sig@sig, atol=1e-12)
    print("Verified the optimal fractions, ideal constants, pair sums and exact null variance.")


def reports():
    data = read("pooled_trials")
    layouts = read("pooled_layouts")
    assert len(layouts)==720
    assert len(set(int(x["job"]) for x in data))==len(jobs())
    for x in data:
        assert int(x["calibration"])==CAL and int(x["trials"])==TEST
        assert abs(float(x["mean_energy"])-float(x["expected_energy"])) < (
            6*float(x["sd_energy"])/np.sqrt(TEST)+1e-12)
        if x["target"]=="uniform" and x["case"]=="null":
            assert abs(float(x["sd_energy"])/float(x["null_sd_mixed"])-1)<.15
    for x in read("distributed_exact"):
        close(float(x["power"]),exact_peak(int(x["n"]),int(x["tilted"]))["power"])
    old = [x for x in read("reference_bit") if x["profile"]=="ideal" and
           x["tag_error"]=="0.0" and x["schedule"]=="uniform" and x["rule"]=="direct"]
    for x in old:
        close(float(x["min_power"]),exact_peak(int(x["n"]),0)["power"])
    print("Checked",len(data),"trial summaries, 720 model designs and the prior single-axis results.")


if __name__ == "__main__":
    alternatives()
    math_checks()
    for chip in CHIPS:
        check_laws(chip, "middle")
    reports()
