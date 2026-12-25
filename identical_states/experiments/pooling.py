"""Fixed Pauli schedules for state identity. Requires the archived Qiskit response CSVs.

Run with OPENBLAS_NUM_THREADS=1. Rows of 'settings' are in physical path order.
Only the data generator receives the alternative. Thresholds use a separate null pool.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import product
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import binom

from plot import read
from simulate import write_csv, SEED
from reference_bit import allocate
from circuits import signs

AX = "IXYZ"
CAL, TEST, CHUNK = 3999, 2000, 96
CHIPS = ("sherbrooke", "torino")
RANKS = ("low", "middle", "high")
SCORES = ("peak", "within", "split", "all_pairs", "within_pairs")
METHODS = SCORES + ("combined",)


@lru_cache(None)
def hardware():
    table = {}
    for r in read("reference_bit_response") + read("relay_response"):
        route = r.get("rule", "relay")
        if route not in ("relay", "direct"):
            continue
        assert all(abs(float(r[x])) < 1e-11 for x in "XYZ" if x != r["axis"])
        # Map raw sign Y to a fresh sign with mean (Y-b)/(1+abs(b)).
        # This physically valid classical channel exactly removes the offset.
        table[r["chip"], r["placement"], r["profile"], r["pair"], r["axis"], route] = (
            float(r[r["axis"]]) / (1 + abs(float(r["I"]))))
    paths = {(r["chip"], r["placement"]): r["path"].split("-") for r in read("chip_paths")}
    return table, paths


def response(n, chip, rank, mode, route):
    if mode in ("ideal", "stress"):
        return np.tile(([1.]*3 if mode == "ideal" else [.95, .95, .60]), (n, 1)), 0
    table, paths = hardware()
    path = paths[chip, rank]
    g = np.empty((n, 3))
    relays = 0
    for i in range(n):
        pair = "-".join(path[2*i:2*i+2])
        for a, axis in enumerate("XYZ"):
            k = (chip, rank, mode, pair, axis)
            u, v = table[k+("direct",)], table[k+("relay",)]
            use = route == "select" and v > u + 1e-12
            g[i, a] = v if use else u
            relays += int(use)
    return g, relays


class Design:
    def __init__(self, gains, exponent=4/3, per=240, parity=False):
        self.g = gains
        n = self.n = len(gains)
        self.parity = parity
        self.L = 4**n-1
        self.d = 2**n
        gp = np.concatenate((np.ones((n, 1)), gains), axis=1)
        self.words = np.array(list(product(range(4), repeat=n))[1:])
        self.visibility = gp[np.arange(n), self.words].prod(axis=1)
        self.limit = np.sqrt(np.prod(1 + (gains**(-4/3)).sum(axis=1)**3) - 1)
        self.budget = per*self.L
        if parity:
            self.count = allocate(self.visibility**(-exponent), self.budget//2)
            self.m = self.count
            self.limit = np.sum(self.visibility**(-4/3))**1.5
        else:
            self.settings = np.array(list(product(range(1, 4), repeat=n)))
            prob = gp[np.arange(n), self.settings].prod(axis=1)**(-exponent)
            self.count = allocate(prob, self.budget//2)
            self.masks = ((np.arange(self.d)[:, None] >> np.arange(n)) & 1)
            self.walsh = signs(self.d, range(self.d))
            # One row per setting x nonempty subset. Each matches one Pauli.
            self.ids = ((self.settings[:, None, :]*self.masks[None, 1:, :])
                        @ (4**np.arange(n-1, -1, -1)) - 1).flatten()
            self.combine = csr_matrix((np.ones(len(self.ids)), (self.ids, np.arange(len(self.ids)))),
                                      shape=(self.L, len(self.ids)))
            self.m = self.combine @ np.repeat(self.count, self.d-1)
            self.reps = np.bincount(self.ids)
            self.within_weights = 1/(self.reps[self.ids]*self.visibility[self.ids]**2 *
                                    np.repeat(self.count.astype(float)**2, self.d-1))
            self.local_count = 2*np.repeat(self.count, self.d-1)
            self.pair_weights = 1/(self.reps[self.ids]*self.visibility[self.ids]**2 *
                                    self.local_count*(self.local_count-1))
        self.V = np.linalg.norm(1/(2*self.m*self.visibility**2))
        self.std = np.sqrt(np.sum(2/(2*self.m*(2*self.m-1)*self.visibility**4)))
        assert self.count.min() >= 1 and 2*sum(self.count) == self.budget
        assert self.V*self.budget >= self.limit*(1-1e-9)

    def laws(self, r):
        # r gives all nonidentity Pauli means in lexicographic order.
        obs = r*self.visibility
        if self.parity:
            return (1+obs)/2
        means = np.column_stack((np.ones(len(self.count)), obs[self.ids].reshape(-1, self.d-1)))
        p = (means @ self.walsh.T)/self.d
        assert p.min() > -1e-11 and np.max(abs(p.sum(axis=1)-1)) < 1e-10
        return p.clip(0., 1.) / p.clip(0., 1.).sum(axis=1)[:, None]

    def draw(self, rng, p, size):
        if self.parity:
            v = 2*rng.binomial(self.count, p, size=(size, self.L)) - self.count
            return v, v
        c = rng.multinomial(self.count, p, size=(size, len(self.count)))
        v = (c @ self.walsh[:, 1:]).reshape(size, -1)
        return v, (self.combine @ v.T).T

    def scores(self, rng, r, target, trials):
        p = self.laws(r)
        out = []
        t = self.visibility*target
        for start in range(0, trials, CHUNK):
            size = min(CHUNK, trials-start)
            a, x = self.draw(rng, p, size)
            b, y = self.draw(rng, p, size)
            u = x - self.m*t
            v = y - self.m*t
            peak = (abs(u+v)/np.sqrt(2*self.m*(1-t*t))).max(axis=1)
            split = (u*v/(self.m*self.visibility)**2).sum(axis=1)
            if self.parity:
                within = split
            else:
                shift = np.repeat(self.count, self.d-1)*t[self.ids]
                within = ((a-shift)*(b-shift)) @ self.within_weights
            # Sum products of distinct shots after subtracting the null mean.
            diag = 2*self.m*(1+t*t) - 2*t*(x+y)
            all_pairs = (((u+v)**2-diag)/(2*self.m*(2*self.m-1)*self.visibility**2)).sum(axis=1)
            if self.parity:
                within_pairs = all_pairs
            else:
                # Use every distinct pair within each setting, then average
                # across settings. This isolates the effect of pooling.
                local = a+b
                local_diag = self.local_count*(1+t[self.ids]**2)-2*t[self.ids]*local
                within_pairs = ((local-2*shift)**2-local_diag) @ self.pair_weights
            out.append(np.column_stack((peak, within, split, all_pairs, within_pairs)))
        return np.vstack(out)


def vector(n, k):
    # B on the first k sites, Z on the rest. Orthogonal operator coefficients.
    a = np.ones(1)
    for i in range(n):
        a = np.kron(a, np.array([0,1,1,1])/np.sqrt(3) if i < k else [0.,0.,0.,1.])
    return .30*a[1:]


def known_bell():
    # Table 1 and the coherence change from the earlier study.
    q = np.zeros(15)
    q[[4,9,14]] = [.40,-.20,.60]
    p = np.zeros(15)
    p[[4,9,14]] = [.60,-.40,.40]
    c = q.copy()
    c[[2,11]] += .36
    return q, {"population": p, "coherence": c}


def exact_peak(n, k):
    L, m = 4**n-1, 240
    lo, hi = binom.ppf(.025/L, m, .5), binom.isf(.025/L, m, .5)
    def miss(delta):
        p = (1+delta)/2
        return binom.cdf(hi, m, p) - binom.cdf(lo-1, m, p)
    return dict(n=n, tilted=k, support=3**k, budget=m*L, lo=int(lo), hi=int(hi),
                null=1-miss(0)**L, power=1-miss(.30/np.sqrt(3**k))**(3**k)*miss(0)**(L-3**k))


def config(n, profile="ideal", chip="none", rank="none", route="direct", plan="pool",
           per=240, target="uniform"):
    return dict(n=n, profile=profile, chip=chip, placement=rank, route=route,
                plan=plan, per=per, target=target)


def make(cfg):
    g, relays = response(cfg["n"], cfg["chip"], cfg["placement"], cfg["profile"], cfg["route"])
    plan = cfg["plan"]
    exponent = {"pool": 4/3, "equal": 0., "weakest": 2., "parity": 0.}[plan]
    return Design(g, exponent, cfg["per"], plan=="parity"), relays


def calibrate(scores, rate):
    # With R reference replicates, reject strictly above the k-th largest.
    # Exchangeability gives unconditional size <= k/(R+1), including ties.
    k = int(round((len(scores)+1)*rate))
    assert k and k <= (len(scores)+1)*rate+1e-8
    return np.sort(scores, axis=0)[-k]


def job(arg):
    index, cfg = arg
    n = cfg["n"]
    D, relays = make(cfg)
    target = np.zeros(D.L)
    if cfg["target"] == "bell":
        target, alts = known_bell()
    else:
        tilts = list(range(n+1)) if cfg["profile"]=="ideal" else [0, n]
        alts = {f"tilt{k}": vector(n,k) for k in tilts}
        # A precomputed non-product alternative from a fixed, independent seed.
        if n >= 2:
            alts["multi"] = mixed_direction(n)
    def simulate(r, reps, key):
        return D.scores(np.random.default_rng([SEED, 515, index, key]), r, target, reps)
    control = simulate(target, CAL, 0)
    levels = calibrate(control, .05)
    joint = calibrate(control, .025)
    rows = []
    for i, (case, alt) in enumerate({"null":target, **alts}.items(), 1):
        scores = simulate(alt, TEST, i)
        reject = np.column_stack((scores > levels,
                                  (scores[:, 0] > joint[0]) | (scores[:, 3] > joint[3])))
        row = dict(**cfg, job=index, case=case, budget=D.budget, minimum=2*min(D.count),
                   maximum=2*max(D.count), relay_axes=relays, calibration=CAL, trials=TEST,
                   V=D.V, optimum=D.limit, null_sd_mixed=D.std, mean_energy=np.mean(scores[:,3]),
                   expected_energy=np.sum((alt-target)**2), sd_energy=np.std(scores[:,3], ddof=1),
                   **dict(zip(METHODS, reject.mean(axis=0))),
                   **dict(zip(("cut_"+k for k in SCORES), levels)),
                   peak025=joint[0], energy025=joint[3],
                   paired_se=np.std(reject[:,3].astype(float)-reject[:,1],ddof=1)/np.sqrt(TEST),
                   pooling_se=np.std(reject[:,3].astype(float)-reject[:,4],ddof=1)/np.sqrt(TEST))
        rows.append(row)
    print(index, cfg["profile"], cfg["plan"], n, cfg["chip"], cfg["placement"], cfg["route"],
          round(rows[-1]["all_pairs"], 3), flush=True)
    return rows


@lru_cache(None)
def mixed_direction(n):
    # Haar conjugate of a traceless reflection. No tuning to layout or test.
    from qiskit.quantum_info import Pauli
    d = 2**n
    rng = np.random.default_rng([SEED, 516, n])
    z = rng.normal(size=(d, d))+1j*rng.normal(size=(d, d))
    U = np.linalg.qr(z)[0]
    H = .3*(2*U[:, :d//2]@U[:, :d//2].conj().T-np.eye(d))
    np.testing.assert_allclose(np.linalg.eigvalsh(H), np.repeat([-.30, .30], d//2))
    coeff = np.array([np.vdot(Pauli("".join(w)).to_matrix(), H).real/d
                      for w in product(AX, repeat=n)])[1:]
    np.testing.assert_allclose(coeff @ coeff, .09)
    return coeff


def jobs():
    tasks = [config(n, plan=p) for n in range(1,6) for p in ["parity","pool"]]
    tasks += [config(n, "snapshot", c, rank, route)
              for n in (3, 5) for c in CHIPS for rank in RANKS for route in ("direct", "select")]
    tasks += [config(4,"stress",plan=p,per=per)
              for p in ("equal","pool","weakest") for per in (240,720)]
    tasks += [config(3, mode, c, "middle", route)
              for mode in ("readout","twoq") for c in CHIPS for route in ("direct","select")]
    tasks += [config(2,mode,c,rank,route,per=per,target="bell")
              for mode,c,rank in [("ideal","none","none"),("snapshot","sherbrooke","high"),
                                  ("snapshot","torino","middle")]
              for route in (["direct"] if mode=="ideal" else ["direct","select"]) for per in (32,240)]
    return tasks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(job, enumerate(jobs())))
    write_csv("pooled_trials.csv",[r for block in results for r in block])
    write_csv("distributed_exact.csv", [exact_peak(n,k) for n in range(1,6) for k in range(n+1)])
    write_csv("pooled_directions.csv", [dict(n=n, word="".join(w), coefficient=r)
        for n in range(2,6) for w,r in zip(list(product(AX,repeat=n))[1:],mixed_direction(n))])
    summaries = []
    for n in range(1, 6):
        for c, rank, route, mode, plan in product(CHIPS, RANKS, ("direct","select"),
                                                    ("ideal","readout","twoq","snapshot"),
                                                    ("pool","equal","weakest")):
            cfg = config(n, mode, c, rank, route, plan)
            D, relays = make(cfg)
            summaries.append(dict(**cfg, budget=D.budget, relay_axes=relays, optimum=D.limit,
                                  V=D.V, null_sd=D.std, ratio=D.V*D.budget/D.limit,
                                  gains=" ".join(f"{v:.12g}" for v in D.g.flat),
                                  settings=3**n, least=2*min(D.count), most=2*max(D.count)))
    write_csv("pooled_layouts.csv",summaries)


if __name__ == "__main__":
    main()
