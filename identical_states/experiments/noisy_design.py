"""Compare the graph criteria and solve a finite family using full Aer responses."""
import numpy as np
from scipy.optimize import linprog
from graph_design import layout, columns, designs, encode, read, write
from graph_aer import settings, tensor


def game(A):
    """Rows are alternatives, columns are settings. Return primal and dual."""
    scale = np.min(np.max(A,axis=1))
    assert scale > 0
    B = A/scale
    r = linprog(np.ones(B.shape[1]), A_ub=-B, b_ub=-np.ones(B.shape[0]),
                method="highs", options={"dual_feasibility_tolerance":1e-9,
                                        "primal_feasibility_tolerance":1e-9})
    assert r.success, r.message
    w = np.maximum(0,r.x)
    w /= w.sum()
    y = np.maximum(0,-r.ineqlin.marginals)
    y /= y.sum()
    lo, hi = (A @ w).min(), (y @ A).max()
    assert lo > 0 and hi/lo < 1.000001
    return w, y, lo, hi


def on_path(cfg):
    path, eta, gains = layout(cfg["chip"],cfg["placement"],cfg["n"],cfg["model"])
    dim, V, ms = columns(eta,gains)
    _, plans, _ = designs(eta,gains)
    w, y, val, upper = game(V)
    v = plans["switch"]
    if len(eta) == 2:
        g, = gains.values()
        c = 3*g*g-1
        a = max(eta)**2
        expected = (3-a)/(3+c*a) if c > 0 else 0.
        np.testing.assert_allclose(w[1],expected,atol=1.e-9)
    item = dict(**cfg,sites="-".join(map(str,path)),separate=V[:,0].min(),optimal=val,
                upper=upper,rate_at_W=(V@v).min(),W_opt=np.sqrt(np.sum(dim/(V@v)**2)),
                W_at_rate=np.sqrt(np.sum(dim/(V@w)**2)),
                active=int((w>1e-9).sum()),bottleneck=int(np.argmax(y))+1)
    weights = [dict(**cfg,matching=encode(m),p_rate=t,p_W=q) for m,t,q in zip(ms,w,v)]
    return item, weights


def calibrated(chip,rank,profile):
    # One Pauli word of unknown support and sign. The setting probabilities
    # account for all outcomes, including asymmetric readout and axis mixing.
    data = {}
    for r in read("graph_aer_fits"):
        if (r["chip"],r["placement"],r["profile"]) == (chip,rank,profile):
            sites = tuple(map(int,r["sites"].split("-")))
            data[sites,int(r["k"])]=np.fromstring(r["values"],sep=" ").reshape(2**len(sites),-1)
    path,eta,g = layout(chip,rank,4,"ideal" if profile=="ideal" else "proxy")
    choices, plans, _ = designs(eta,g)
    _, V, _ = columns(eta,g)
    local, _, val, _ = game(V)
    plans["local"] = local
    fractions = {label:np.concatenate([np.repeat(t/3**(4-len(m)),3**(4-len(m)))
                        for m,t in zip(choices,p)]) for label,p in plans.items()}
    codes, maps = [], []
    for m in choices:
        for s in settings(m):
            codes.append(" ".join("-".join(map(str,q))+":"+str(k) for q,k in s))
            maps.append(tensor(data,s))
    F = np.stack(maps)
    p, C = F[:,:,:1], F[:,:,1:]
    assert p.min()>0 and p.shape==(171,16,1)
    np.testing.assert_allclose(p.sum(axis=1),1,atol=1.e-12)
    np.testing.assert_allclose(C.sum(axis=1),0,atol=1.e-12)
    R = C/p
    assert np.abs(R).max()<1.0000001
    gap=.15
    alt = np.concatenate([2*gap*R,-2*gap*R],axis=2)
    K = -(p*np.log1p(alt)).sum(axis=1).T
    K[np.abs(K)<1.e-14]=0.
    assert K.shape==(510,171) and K.min()>=0
    w, y, lo, hi = game(K)
    # Finite alternative family. The sum of Bhattacharyya distances suffices
    # for a simultaneous level-.05 test with miss probability at most .10.
    H = -np.log(np.sum(p*np.sqrt(1+alt),axis=1)).T
    H[np.abs(H)<1.e-14]=0.
    h, _, hmin, hmax = game(H)
    required = .5*np.log(len(K)/(.05*.10))
    allocation = np.ceil((required/hmin)*h).astype(int)
    assert np.min(H@allocation) >= required-1.e-10
    kl_test = .05*np.log(.05/.9)+.95*np.log(.95/.1)
    finite_lower = int(np.ceil(kl_test/hi))
    finite_upper = int(allocation.sum())
    assert finite_lower <= finite_upper
    finite_W = int(np.ceil(required/(H@fractions["switch"]).min()*fractions["switch"]).sum())
    if profile=="ideal":
        np.testing.assert_allclose(lo, -np.log1p(-4*gap**2)/2*val,rtol=1.e-8)
    cfg = dict(chip=chip,placement=rank,profile=profile)
    item = dict(**cfg,delta=gap,sites="-".join(map(str,path)),optimal=lo,upper=hi,
                necessary=finite_lower,sufficient=finite_upper,W_sufficient=finite_W,
                affinity=hmin,affinity_upper=hmax,
                active=int(np.sum(w>1.e-9)),**{label:(K@t).min() for label,t in fractions.items()})
    return item,[dict(**cfg,setting=c,weight=t,shots=n) for c,t,n in zip(codes,w,allocation)],[
        dict(**cfg,word=1+j%255,sign=1 if j<255 else -1,mass=t) for j,t in enumerate(y) if t>0]


def main():
    paths,weights,cal,settings_data,dual=[],[],[],[],[]
    for chip in ["sherbrooke","torino"]:
        for rank in ["low","middle","high"]:
            for n in [2,4,6,8,10]:
                for model in ["ideal","proxy"]:
                    row,detail=on_path(dict(chip=chip,placement=rank,n=n,model=model))
                    paths.append(row)
                    weights.extend(detail)
            for profile in ("ideal","snapshot"):
                row,fractions,adversary=calibrated(chip,rank,profile)
                cal.append(row)
                settings_data.extend(fractions)
                dual.extend(adversary)
    for name,rows in [("noise_paths",paths),("noise_weights",weights),("noise_menu",cal),
                      ("noise_schedule",settings_data),("noise_alternatives",dual)]:
        write(name,rows)
    print("Worst relative LP bracket",max(r["upper"]/r["optimal"]-1 for r in paths+cal))


if __name__=="__main__":
    main()
