"""Independent checks on the proofs, saved design certificates and Aer experiments.

These tests do not replace a proof. Running this script never rewrites the data.
"""
from itertools import product, combinations
from math import comb
import numpy as np
from scipy.linalg import null_space
from graph_design import read, layout, columns, complete, encode
from graph_aer import Fixed, settings, tensor
from qiskit.quantum_info import Pauli

close=np.testing.assert_allclose


def certificate(mult,V,p):
    close(p.sum(),1.,atol=1.e-10)
    assert p.min()>=0.
    h=V @ p
    assert h.min()>0
    W=np.sqrt(np.sum(mult/h**2))
    R=max((mult/h**3) @ V)/(W**2)
    assert 1-1.e-9 <= R <= 1+1.e-6
    return W,W/R


def check_paths():
    rows=read("graph_paths")
    weights=read("graph_weights")
    assert len(rows)==60
    for row in rows:
        n=int(row["n"])
        path,eta,g=layout(row["chip"],row["placement"],n,row["model"])
        assert "-".join(map(str,path))==row["sites"]
        mult,V,ms=columns(eta,g)
        block=[x for x in weights if all(x[k]==row[k] for k in ["model","chip","n","placement"])]
        assert [x["matching"] for x in block]==[encode(m) for m in ms]
        W,lo=certificate(mult,V,np.array([float(x["switch"]) for x in block]))
        close([W,lo],[float(row["switch"]),float(row["lower"])],rtol=2e-9)
        fixed=V @ [float(x["fixed"]) for x in block]
        close(np.sqrt(np.sum(mult/fixed**2)),float(row["fixed"]))
        if row["model"]=="ideal":
            close(float(row["single"])**2+1,28.**n)
            close(float(row["fixed"])**2+1,376.**(n//2))
    print("Checked all 60 path optimizations against the directional derivative certificates.")


def check_dense():
    rows=read("graph_dense")
    assert len(rows)==110
    for row in rows:
        n,g=int(row["n"]),float(row["gamma"])
        dim,V=complete(n,g)
        p=np.fromstring(row["probabilities"],sep=" ")
        W,lo=certificate(dim,V,p)
        close(W,float(row["switch"]),rtol=1e-9)
        close(lo,float(row["lower"]),rtol=1e-8)
        # Independent enumerations including all labels and all matchings.
        if n<=6:
            mult,U,ms=columns(np.ones(n),{e:g for e in combinations(range(n),2)})
            for k in range(1,n+1):
                ids=mult==3**k
                for j in range(n//2+1):
                    close(U[ids][:,[len(m)==j for m in ms]].mean(),V[k-1,j],atol=1e-14)
        t=2/max(2/27,3*g*g-1)
        b=(1+3*t**(2/3))**1.5/(1+t)
        assert np.hypot(W,1) >= b**n*(1-1e-10)
        if t==27:
            close(np.hypot(W,1),28.**(n/2))
        else:
            # Explicit matching distribution from Appendix C, reserving two singles.
            s=t/(1+t)
            r=3*g*g*t*t/(1+t)**2
            x=3*t**(2/3)/(1+3*t**(2/3))
            u=(x-s)/(r-s)
            m=n//2-1
            mass=np.array([comb(m,j)*u**j*(1-u)**(m-j) for j in range(m+1)]+[0.])
            h=V@mass
            k=np.arange(1,n+1)
            mu=dim*h*t**k/(1+t)**n
            nu=dim*t**(2*k/3)/(1+3*t**(2/3))**n
            assert np.min(mu/nu)>.001
            upper=np.sqrt(np.sum(dim/h**2))
            assert W<=upper*1.000001
    print("All 110 dense designs, tilted bounds and explicit constructions checked.")


def check_filter():
    # Independent realization of the compression proof, including badly
    # aligned eigenvectors, rank deficiency, and coordinates on different scales.
    rng=np.random.default_rng(2719)
    for trial in range(24):
        n=96
        j=rng.integers(0,13,n)
        D=2.**j*rng.uniform(1,1.999,n)
        A=rng.normal(size=(n,1+trial%15))
        if trial%2==0:
            A /= D[:,None]**.5
        B=A@A.T
        W=np.linalg.norm(D)
        B*=W**2/(D@B.diagonal())
        T=B/D[:,None]/D[None,:]
        K=np.zeros_like(B)
        for b in np.unique(j):
            idx=np.flatnonzero(j==b)
            high=np.flatnonzero((j>b)&((j-b)%5==0))
            w,V=np.linalg.eigh(B[np.ix_(idx,idx)])
            V=V[:,w<=256*2.**b]
            if not V.size:
                continue
            if high.size:
                V=V @ null_space(B[np.ix_(high,idx)]@V)
            P=V@V.T
            K[np.ix_(idx,idx)]=P*np.outer(D[idx],D[idx])
        assert K.trace()>=.98*W**2
        K/=K.trace()
        assert np.linalg.eigvalsh(K)[0]>-1e-11
        assert np.linalg.eigvalsh(np.diag(D**2/(.98*W**2))-K)[0]>-1.e-10
        assert np.trace((K@T)@(K@T))*W**2<40**2
    print("Checked the matrix truncation construction on 24 nondiagonal examples.")


def check_circuits_and_trials():
    fits=read("graph_aer_fits")
    checks=read("graph_aer_checks")
    trials=read("graph_aer_trials")
    assert len(checks)==6 and sum(int(x["settings"]) for x in checks)==1026
    assert max(float(x["max_error"]) for x in checks)<1e-12
    assert len(fits)==504 and len(trials)==216
    assert len(read("graph_rotations"))==288
    for row in trials:
        for key,sd in (("mean","sd"),("pair_mean","pair_sd")):
            assert abs(float(row[key])-float(row["expectation"]))<6*float(row[sd])/np.sqrt(2000)
        if row["case"]=="null":
            for pref in ("","pair_"):
                assert abs(float(row[pref+"sd"])/float(row[pref+"sd_null"])-1)<.14
        assert int(row["min_runs"])>=2
    # Test all ideal blocks via explicit projectors on the Pauli basis.
    # The fitted outcome coefficients encode E/d in normalized Pauli coordinates.
    table={}
    for x in fits:
        if x["profile"]!="ideal" or x["chip"]!="torino" or x["placement"]!="middle":
            continue
        sites=tuple(map(int,x["sites"].split("-")))
        d=2**len(sites)
        F=np.fromstring(x["values"],sep=" ").reshape(d,d*d)
        basis=np.array([Pauli("".join(w)).to_matrix() for w in product("IXYZ",repeat=len(sites))])
        effects=np.einsum("ap,pij->aij",F,basis)
        close(effects.sum(0),np.eye(d),atol=1e-12)
        close(effects@effects,effects,atol=1e-12)
        table[sites,int(x["k"])]=F
    mult,V,ms=columns(np.ones(4),{(i,i+1):1 for i in range(3)})
    for j,m in enumerate(ms):
        T=np.zeros((255,255))
        allsettings=list(settings(m))
        for s in allsettings:
            F=tensor(table,s)
            T+=F[:,1:].T@(F[:,1:]/F[:,0,None])/len(allsettings)
        expected=[V[sum(2**i for i,t in enumerate(w) if t)-1,j]
                  for w in list(product(range(4),repeat=4))[1:]]
        close(T,np.diag(expected),atol=1e-12)
    # Literal ordered distinct-pair sum versus the fast sample-variance formula.
    D=Fixed(table,ms,np.ones(len(ms))/len(ms),1620)
    rng=np.random.default_rng(5117)
    zblocks=[]
    for b in range(len(D.count)):
        Z=(D.scores[:,16*b:16*b+16].T.toarray() @ D.inv)/1620
        zblocks.append(Z[rng.choice(16,2*D.count[b],p=D.base[b])])
    z=np.vstack(zblocks)
    R=z@z.T
    np.fill_diagonal(R,0.)
    pos=0
    correction=0.
    for u in zblocks:
        k=len(u)
        R[pos:pos+k,pos:pos+k]*=k/(k-1)
        correction+=(k*(u*u).sum()-np.linalg.norm(u.sum(0))**2)/(k-1)
        pos+=k
    close(R.sum(),np.linalg.norm(z.sum(0))**2-correction,atol=1e-11)
    print("Validated fitted projectors, Pauli coverage, distinct-pair score and all trial summaries.")


if __name__=="__main__":
    check_paths()
    check_dense()
    check_filter()
    check_circuits_and_trials()
