"""Finite-shot identification under uncertain binary detectors.

The default analysis uses extracted parity totals from Pal et al.'s public
ibm_torino records. No network or QPU is used. Study labels 0 and 1 specify
ideal Phi+ and Psi- preparation commands. Site pairs are analyzed separately.
"""
from itertools import product
from pathlib import Path
import csv
import hashlib
import io
import json
import zipfile
import numpy as np
from scipy.stats import beta, binom, hypergeom
from graph_design import read, write

SOURCES = {
    "bell_counts_torino.csv": "4a98d2238b90337e370acd8c6c0369cda536d90c580cad0befabdfcc7e95b63b",
    "psi_minus_bell_counts_torino_new.csv": "e4dee3766ee9d735b36bae1b842691f3de3dafa2d0e16d5ffbbc909cb45047f8",
}
PAIRS = ["12-18", "80-92", "87-88"]


def check_source(path):
    """Check the two original CSVs inside the pinned public zip, if provided."""
    data = []
    with zipfile.ZipFile(path) as archive:
        for label, (name, digest) in enumerate(SOURCES.items()):
            key, = [s for s in archive.namelist() if s.endswith("/" + name)]
            raw = archive.read(key)
            assert hashlib.sha256(raw).hexdigest() == digest
            for r in csv.DictReader(io.StringIO(raw.decode())):
                pair = r["q0"] + "-" + r["q1"]
                if pair not in PAIRS or r["basis0"] != r["basis1"] or r["basis0"] not in ["X","Z"]:
                    continue
                assert r["backend"] == "ibm_torino"
                assert r["bell_state"] == ["phi_plus", "psi_minus"][label]
                counts = json.loads(r["counts_json"])
                assert sum(counts.values()) == int(r["shots"]) == 2048
                data.append(dict(date=r["timestamp"].split("T")[0], pair=pair, axis=r["basis0"],
                                 label=str(label), repeat=r["repeat_id"], shots=r["shots"],
                                 odd=str(counts["01"] + counts["10"])))
    assert data == read("torino_parities")
    print("Verified the parity extraction from both original CSVs.")


def exact_bounds(k, n, tail):
    low = np.where(k == 0, 0., beta.ppf(tail, k, n-k+1))
    high = np.where(k == n, 1., beta.isf(tail, k+1, n-k))
    return low, high


def rule(n, p, alpha=.05):
    """Reject for K>k, or for K=k with independent probability coin."""
    k = int(binom.isf(alpha, n, p))
    coin = (alpha-binom.sf(k, n, p))/binom.pmf(k, n, p)
    assert -1e-8 <= coin <= 1+1e-8
    return k, float(np.clip(coin, 0., 1.))


def rejection(n, cutoff, q):
    k, coin = cutoff
    return binom.sf(k, n, q) + coin*binom.pmf(k, n, q)


def power(n, u, l):
    return .05 if u >= l or n == 0 else rejection(n, rule(n, u), l)


def minimum(u, l):
    if u >= l:
        return float("inf")
    a, b = 0, 1
    while power(b, u, l) < .90:
        a, b = b, 2*b
        if b > 2**35:
            raise ArithmeticError("Gap too close to the boundary for this search.")
    while a+1 < b:
        mid = (a+b)//2
        if power(mid, u, l) < .90:
            a = mid
        else:
            b = mid
    assert power(b-1, u, l) < .90 <= power(b, u, l)
    return b


def replay(n, cutoff, t, odd, shots):
    """Average over all random subsets without replacement from two holdout banks.

    The number of alternate labels is binomial. Conditional on that number,
    the distinct records drawn from each bank give two hypergeometric laws.
    """
    k, coin = cutoff
    assert min(shots) >= n
    j = np.arange(n+1)
    f = np.arange(k+1)
    a = hypergeom.pmf(f[None,:], shots[0], odd[0], (n-j)[:,None])
    b = hypergeom.pmf(f[None,:], shots[1], odd[1], j[:,None])
    below = np.sum(a * np.cumsum(b, axis=1)[:,::-1], axis=1)
    tied = np.sum(a * b[:,::-1], axis=1)
    return float(np.clip(binom.pmf(j,n,t) @ (1.-below+coin*tied), 0., 1.))


def summarize(data, delta=.15):
    """Only the first three repeats enter the design, even for choosing axes."""
    pairs = sorted({r['pair'] for r in data})
    tail = .05/(2*len(pairs)*2*2)
    summary, endpoints, curves = [], [], []
    for pair in pairs:
        rows = [r for r in data if r["pair"] == pair]
        obs = {(r["axis"],int(r["label"]),int(r["repeat"])): (int(r["odd"]),int(r["shots"])) for r in rows}
        assert len(rows) == len(obs) == 20
        array = np.array([obs[key] for key in product("XZ",range(2),range(5))]).reshape(2,2,5,2)
        assert np.all((array[:,:,:,0] >= 0) & (array[:,:,:,0] <= array[:,:,:,1]))
        counts, total = array[:,:,:3].sum(2).transpose(2,0,1)
        held, size = array[:,:,3:].sum(2).transpose(2,0,1)
        low, high = exact_bounds(counts, total, tail)
        vlo, vhi = exact_bounds(held, size, tail)
        assert (low[:,1] > high[:,0]).all(), "No separation of label intervals"
        for i, a in enumerate("XZ"):
            for s in range(2):
                endpoints.append(dict(pair=pair,axis=a,label=s,fit=counts[i,s],m=total[i,s],
                         low=low[i,s],high=high[i,s],check=held[i,s],m_check=size[i,s],
                         check_low=vlo[i,s],check_high=vhi[i,s]))
        u = high[:,0]
        l = low @ [1-delta, delta]
        floor = (u-low[:,0])/(low[:,1]-low[:,0])
        budgets = [minimum(*v) for v in zip(u,l)]
        # A channel with parameters min u, max l can simulate both endpoints
        # by randomization. A single dominating real axis is still sharper.
        optimistic = minimum(u.min(), l.max())
        if not np.isfinite(min(budgets)):
            raise ValueError("Gap falls below this calibration floor.")
        for i, a in enumerate("XZ"):
            if not np.isfinite(budgets[i]):
                continue
            n = budgets[i]
            cut = rule(n, u[i])
            np.testing.assert_allclose(rejection(n, cut, u[i]), .05, atol=1.e-12)
            # Inactive actions can be made uninformative at a common probability.
            endpoints_l = np.maximum(l,u)
            rates = np.linalg.solve([[1-u[i],u[i]], [1-l[i],l[i]]], np.stack([u,endpoints_l]))
            dominant = bool(np.all((rates >= -1e-12) & (rates <= 1+1e-12)))
            if dominant:
                assert n == min(budgets)
                optimistic = n
            q = held[i]/size[i]
            results = dict(pair=pair,axis=a,floor=floor[i],delta=delta,u=u[i],l=l[i],
                no_uncertainty=minimum(counts[i,0]/total[i,0], (counts[i]/total[i]) @ [1-delta,delta]),
                shots=n,threshold=cut[0],coin=cut[1],prev_power=power(n-1,u[i],l[i]),
                power=power(n,u[i],l[i]),dominant=int(dominant),
                thin0=rates[0,1-i],thin1=rates[1,1-i],
                null_replay=replay(n,cut,0,held[i],size[i]),
                mixed_replay=replay(n,cut,delta,held[i],size[i]),
                alt_replay=replay(n,cut,1.,held[i],size[i]),
                null_fit=rejection(n,cut,q[0]),mix_fit=rejection(n,cut,q @ [1-delta,delta]),
                null_low=rejection(n,cut,vlo[i,0]),null_high=rejection(n,cut,vhi[i,0]),
                mix_low=rejection(n,cut,vlo[i] @ [1-delta,delta]),
                mix_high=rejection(n,cut,vhi[i] @ [1-delta,delta]))
            summary.append(results)
            for m in range(1,301):
                curves.append(dict(pair=pair,axis=a,n=m,power=power(m,u[i],l[i])))
        for row in summary:
            if row['pair']==pair:
                row.update(lower=optimistic,upper=min(budgets),chosen=int(row['axis']=="XZ"[np.argmin(budgets)]))
    return summary, endpoints, curves


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-archive", type=Path)
    args = parser.parse_args()
    if args.check_archive:
        check_source(args.check_archive)
    summary, endpoints, curves = summarize(read("torino_parities"))
    for row in summary:
        assert row['upper'] == row['lower']
        print(row['pair'],row['axis'],row['shots'],row['chosen'],row['dominant'])
    write("torino_tests",summary)
    write("torino_intervals",endpoints)
    write("torino_curves",curves)
