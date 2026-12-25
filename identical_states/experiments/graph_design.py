"""Optimize fixed one-layer matching schedules. All reported optima have dual bounds.

The path model uses a scalar contraction per site and per measured edge.
The separate graph_aer study fits complete outcome probabilities instead.
"""
from math import comb, sqrt
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

DATA = Path(__file__).resolve().parents[1]/"data"


def write(stem, rows):
    with (DATA / (stem+".csv")).open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def read(stem):
    with (DATA / (stem+".csv")).open() as stream:
        return list(csv.DictReader(stream))


def matchings(edges):
    yield ()
    for j, e in enumerate(edges):
        for m in matchings([f for f in edges[j+1:] if not set(e).intersection(f)]):
            yield (e,) + m


def layout(chip, rank, n, model):
    path, = [r["path"] for r in read("chip_paths") if r["chip"] == chip and r["placement"] == rank]
    path = tuple(map(int, path.split("-")[:n]))
    sites = {int(r["site"]):float(r["readout"]) for r in read("chip_nodes") if r["chip"] == chip}
    edges = {}
    for r in read("chip_edges"):
        if r["chip"] != chip or r["eligible"] != "True":
            continue
        a,b = int(r["src"]),int(r["dst"])
        if a in path and b in path:
            e = tuple(sorted((path.index(a),path.index(b))))
            edges[e] = min(edges.get(e,1.), float(r["error"]))
    # Proxies, not an inversion of gate infidelity into a physical channel.
    gains = {e:1-4*err/3 if model == "proxy" else 1. for e,err in sorted(edges.items())}
    eta = [1-2*sites[i] if model == "proxy" else 1. for i in path]
    return path, np.array(eta), gains


def columns(eta, gains):
    n = len(eta)
    mask = ((np.arange(1, 2**n)[:,None] >> np.arange(n)) & 1).astype(bool)
    multiplicity = 3.**mask.sum(1)
    local = np.prod(np.where(mask, eta[None,:]**2, 1.), axis=1)/multiplicity
    choices = list(matchings(list(gains)))
    V = np.tile(local[:,None], (1,len(choices)))
    for j, m in enumerate(choices):
        for e in m:
            u,v = mask[:,e[0]], mask[:,e[1]]
            V[u != v,j] = 0.
            V[u & v,j] *= 3*gains[e]**2
    return multiplicity, V, choices


def optimum(mult, V, start=None):
    # Column scaling per row and a log objective keep small probabilities stable.
    mx = V.max(axis=1)
    V = V/mx[:,None]
    logu = np.log(mult)-2*np.log(mx)
    def objective(p):
        h = np.maximum(V @ p, 1.e-85)
        t = logu - 2*np.log(h)
        l = logsumexp(t)
        return .5*l, -(V.T @ (np.exp(t-l)/h))
    k = V.shape[1]
    p = np.ones(k)/k if start is None else start
    r = minimize(objective, p, jac=True, method="SLSQP", bounds=[(0,1)]*k,
                 constraints=dict(type="eq",fun=lambda x:x.sum()-1,jac=lambda x:np.ones(k)),
                 options=dict(maxiter=2000,ftol=3.e-14))
    p = np.maximum(r.x, 0.)
    p[p<1e-13]=0.
    p /= p.sum()
    L,g = objective(p)
    W = np.exp(L)
    # For any feasible h', Hölder implies W(h') >= W(h)^3 / sum mult*h'/h^3.
    ratio = max(-g)
    assert np.isfinite(W) and V.shape[1] == len(p) and (V @ p).min()>0
    assert .999999 < ratio < 1.0001, (ratio,r.message)
    return W, max(ratio,1.), p


def fixed(eta, gains, choices):
    # Best static pairing can use an arbitrary subset of those edges on each shot.
    A = 27*eta**(-4)
    gain, prob = {}, {}
    for e, strength in gains.items():
        i,j = e
        c = 3*strength**2-1
        r = (max(0.,c)*A[i]*A[j]/(A[i]+A[j]))**(1/3)
        t = (r-1)/(r+c) if r>1 else 0.
        prob[e] = t
        block = 1+(A[i]+A[j])/(1-t)**2+A[i]*A[j]/(1+c*t)**2
        gain[e] = (1+A[i])*(1+A[j])/block
    keep = max(choices, key=lambda m:np.prod([gain[e] for e in m]))
    p = np.array([np.prod([prob[e] if e in m else 1-prob[e] for e in keep])
                  if set(m).issubset(keep) else 0 for m in choices])
    return np.sqrt(np.prod(1+A)/np.prod([gain[e] for e in keep])-1),p,keep


def complete(n, gamma=1.):
    # Average uniformly over all labels of a matching with j pairs.
    # Polynomial coefficients count total information at each support size.
    dim = np.array([float(comb(n,k)*3**k) for k in range(1,n+1)])
    V = []
    for j in range(n//2+1):
        a = np.array([float(comb(n-2*j,k)) for k in range(n-2*j+1)])
        b = np.zeros(2*j+1)
        b[::2] = [float(comb(j,k))*(3*gamma**2)**k for k in range(j+1)]
        V.append(np.convolve(a,b)[1:]/dim)
    return dim, np.array(V).T


def designs(eta,gains):
    mult, V, choices = columns(eta,gains)
    W, err, p = optimum(mult,V)
    F, q, keep = fixed(eta,gains,choices)
    assert abs(np.sqrt(np.sum(mult/(V@q)**2))/F-1)<1e-9
    assert W <= F*1.00001
    single = np.sqrt(np.sum(mult/V[:,0]**2))
    e0=np.zeros_like(p)
    e0[0]=1.
    return choices, {"single":e0, "fixed":q, "switch":p}, (single,F,W,err,keep)


def encode(m):
    return " ".join(str(a)+"-"+str(b) for a,b in m) or "single"


def main():
    path_data, weights, dense = [],[],[]
    for n in [2,4,6,8,10]:
        for chip in ["sherbrooke","torino"]:
            for rank in ["low","middle","high"]:
                for model in ["ideal","proxy"]:
                    path,eta,g = layout(chip,rank,n,model)
                    ms,plans,(s,f,w,gap,best)=designs(eta,g)
                    cfg=dict(n=n, chip=chip, placement=rank, model=model)
                    path_data.append(dict(**cfg,sites="-".join(map(str,path)),edges=len(g),
                                        matchings=len(ms),single=s,fixed=f,switch=w,
                                        lower=w/gap,certificate=gap,fixed_edges=encode(best)))
                    for m,q,p in zip(ms,plans["fixed"],plans["switch"]):
                        weights.append(dict(**cfg,matching=encode(m),fixed=q,switch=p))
    for n in list(range(2,33,2))+[40,48,64,80,96,128]:
        for gamma in [1.,.98,.90,.75,.58]:
            dim,V = complete(n,gamma)
            W,gap,p = optimum(dim,V)
            simple = np.sqrt(np.sum(dim/((V[:,-1]+V[:,-2])/2)**2))
            eta = np.ones(2)
            b = fixed(eta,{(0,1):gamma},[(),((0,1),)])[0]
            d=2.**n
            dense.append(dict(n=n, gamma=gamma, single=sqrt(28.**n-1),
                              fixed=sqrt((1+b*b)**(n//2)-1), switch=W, lower=W/gap,
                              certificate=gap, unrestricted=(d+1)*sqrt(d*d-1),
                              simple=simple, mean_edges=p@np.arange(len(p)),
                              probabilities=" ".join(f"{v:.14g}" for v in p)))
    write("graph_paths",path_data)
    write("graph_weights",weights)
    write("graph_dense",dense)
    print("Maximum ratio of feasible objective to dual lower bound",
          max(r["certificate"] for r in path_data+dense))


if __name__ == "__main__":
    main()
