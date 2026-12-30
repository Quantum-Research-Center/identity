"""Qiskit Aer calibration and four-qubit tests for one layer of paired readout.

Each block returns the full affine output law in Pauli coordinates.
All schedules are fixed before looking at candidate records. Use one BLAS thread.
"""
from itertools import product
from functools import reduce
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.sparse import csr_matrix
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix
from graph_design import layout, designs, write
from chip import Chip, Region, MODELS
from circuits import rotate
from pooling import vector, mixed_direction, SEED, calibrate
from validate_pooling import state

N = 4
CAL, TEST = 3999, 2000
PROBES = np.array([[1.,0,0,1],[1.,0,0,-1],[1.,1,0,0],[1.,0,1,0]])
BITS = np.array(list(product(range(2), repeat=N)))
ALL_R = np.array([0.]*(4**N-1))


def circuit(parts):
    order = sum((sites for sites, _ in parts), ())
    qc = QuantumCircuit(N,len(order))
    for sites, k in parts:
        if len(sites)==1:
            rotate(qc, sites[0], "XYZ"[k])
        else:
            u,v = sites
            # The local Clifford cycles the three axes. Three Bell bases
            # therefore cover all nine weight-two products once.
            for _ in range(k):
                qc.sdg(v)
                qc.h(v)
            qc.cx(u,v)
            qc.h(u)
    qc.measure(list(order),range(len(order)))
    return qc


def response(region, sites, k):
    compiled,order,info = region.compile(circuit([(sites,k)]),range(N))
    assert info["gates"] == len(sites)-1 and tuple(order) == tuple(region.path[i] for i in sites)
    # Tensor products ordered with the lowest numbered position first.
    probes = list(product(range(4),repeat=len(sites)))
    jobs = []
    for x in probes:
        label = ["0"]*N
        for i, a in zip(sites,x):
            label[i]="01+r"[a]
        job = QuantumCircuit(N)
        job.set_density_matrix(DensityMatrix.from_label("".join(label[::-1])))
        job.compose(compiled,inplace=True)
        jobs.append(job)
    design = reduce(np.kron, [PROBES]*len(sites))
    A = reduce(np.kron, [region.chip.assignment[i] for i in order])
    perm = [int(format(j,"0%db"%len(sites))[::-1],2) for j in range(2**len(sites))]
    fits = {}
    for mode,engine in region.engines.items():
        result = engine.run(jobs, shots=1).result()
        y = np.stack([result.data(i)["probabilities"] for i in range(len(jobs))])[:,perm]
        np.testing.assert_allclose(y.sum(1),1.,rtol=0,atol=1.e-8)
        y /= y.sum(1,keepdims=True)
        for key in (("ideal","readout") if mode=="ideal" else (mode,)):
            z = y @ A if key in ("readout","snapshot") else y
            fits[key]=np.linalg.solve(design,z).T
    return fits, info


def settings(m):
    others = [(i,) for i in range(N) if not any(i in e for e in m)]
    parts = sorted(list(m)+others)
    for k in product(range(3),repeat=len(parts)):
        yield tuple(zip(parts,k))


def tensor(table,parts):
    # On the four-site path each measured pair consists of consecutive sites.
    assert sum((sites for sites,_ in parts),())==tuple(range(N))
    return reduce(np.kron,[table[key] for key in parts])


def check_joint(region, table, choices, r):
    # Independent joint density-matrix simulations for all distinct settings.
    parts = [s for m in choices for s in settings(m)]
    jobs, assignments = [],[]
    rho=state(r)
    for s in parts:
        c,order,info = region.compile(circuit(s),range(N))
        assert info["gates"]==N-len(s) and tuple(order)==tuple(region.path)
        job = QuantumCircuit(N)
        job.set_density_matrix(rho)
        job.compose(c,inplace=True)
        jobs.append(job)
        assignments.append(reduce(np.kron,[region.chip.assignment[i] for i in order]))
    results = region.engines["snapshot"].run(jobs,shots=1).result()
    worst = 0.
    for i,s in enumerate(parts):
        p = results.data(i)["probabilities"][BITS @ (2**np.arange(N))]
        np.testing.assert_allclose(p.sum(),1.,rtol=0,atol=2e-8)
        observed = (p/p.sum()) @ assignments[i]
        calculated = tensor(table,s) @ np.r_[1.,r]
        worst=max(worst,abs(observed-calculated).max())
    assert worst<1.e-8,worst
    return len(parts),worst


def fits_for_chip(chip, rank, r, out, checks, *, placement=None):
    path,eta,gains=layout(chip.name,rank,N,"proxy") if placement is None else placement
    choices,plans,_=designs(eta,gains)
    assert set(gains)=={(0,1),(1,2),(2,3)}
    region=Region(chip,path)
    table = {key:{} for key in MODELS}
    for sites in [(i,) for i in range(N)]+list(gains):
        for k in range(3):
            fits,info=response(region,sites,k)
            for profile,F in fits.items():
                table[profile][sites,k]=F
                out.append(dict(chip=chip.name,placement=rank,sites="-".join(map(str,sites)),
                                k=k,profile=profile,**info,
                                values=" ".join("%.17g"%x for x in F.ravel())))
    count,worst=check_joint(region,table["snapshot"],choices,r)
    checks.append(dict(chip=chip.name,placement=rank,settings=count,max_error=worst))
    print("Verified",chip.name,rank,count,"four-site laws",worst,flush=True)
    return table


class Fixed:
    def __init__(self,table,choices,w,copies):
        laws,frac=[],[]
        for m,u in zip(choices,w):
            if u<1.e-12:
                continue
            for s in settings(m):
                laws.append(tensor(table,s))
                frac.append(u/3**(N-len(m)))
        self.half=copies//2
        counts = self.half*np.array(frac)/sum(frac)
        a=np.floor(counts).astype(int)
        a[np.argsort(a-counts,kind="stable")[:self.half-a.sum()]]+=1
        self.count=a
        F=np.stack(laws)
        self.base=F[:,:,0]
        self.F=F[:,:,1:]
        assert self.base.min()>0 and a.min()>0
        np.testing.assert_allclose(F.sum(1)[:,0],1.,atol=1.e-12)
        np.testing.assert_allclose(self.F.sum(1),0.,atol=1.e-10)
        R=self.F/self.base[:,:,None]
        X=R.reshape(-1,len(ALL_R))
        weighted=self.F*a[:,None,None]/self.half
        T=X.T @ weighted.reshape(X.shape)
        self.inv=np.linalg.inv(T)
        self.W=np.linalg.norm(self.inv)
        self.sd=self.W/self.half
        np.testing.assert_allclose(T @ self.inv,np.eye(len(ALL_R)),atol=1e-9)
        assert np.linalg.eigvalsh(T)[0]>0
        X[np.abs(X)<1.e-12]=0
        self.scores=csr_matrix(X.T)
        # z is the contribution of one outcome to the fitted coefficient vector.
        z=(X @ self.inv/(2*self.half)).reshape(R.shape)
        self.kernel=z @ z.transpose(0,2,1)
        self.sq=np.diagonal(self.kernel,axis1=1,axis2=2)
        m=2*a
        tr2=np.sum(self.kernel**2*self.base[:,:,None]*self.base[:,None,:],axis=(1,2))
        self.pair_sd=np.sqrt(2*(self.W/(2*self.half))**2 + 2*np.sum(m*m/(m-1)*tr2))

    def simulate(self,r,key,count):
        rng=np.random.default_rng([SEED,820,*key])
        p=self.base+self.F @ r
        assert p.min()>0 and np.max(abs(p.sum(1)-1))<1.e-10
        p=p/p.sum(1,keepdims=True)
        out=[]
        for start in range(0,count,96):
            b=min(96,count-start)
            observed=rng.multinomial(self.count,p,size=(2*b,len(p)))
            X=(observed-self.base*self.count[:,None]).reshape(2*b,-1)
            estimates=(self.scores @ X.T).T @ self.inv/self.half
            split=np.einsum("ij,ij->i",estimates[:b],estimates[b:])
            c=(observed[:b]+observed[b:]).astype(float)
            m=2*self.count
            diag=np.sum(c*self.sq,axis=-1)
            norm=np.einsum("bsi,sij,bsj->bs",c,self.kernel,c,optimize=True)
            correction=np.sum((m*diag-norm)/(m-1),axis=1)
            pair=np.sum(((estimates[:b]+estimates[b:])/2)**2,axis=1)-correction
            out.append(np.column_stack([split,pair]))
        return np.concatenate(out)


def run(job):
    index,meta,D,alternatives=job
    cal=D.simulate(ALL_R,(index,0),CAL)
    threshold,cut2=calibrate(cal,.05)
    data=[]
    for j,(name,r) in enumerate(alternatives.items(),1):
        raw=D.simulate(r,(index,j),TEST)
        s,pair=raw.T
        mean=s.mean()
        assert abs(mean-r@r)<6*s.std()/np.sqrt(TEST)
        assert abs(pair.mean()-r@r)<6*pair.std()/np.sqrt(TEST)
        if name=="null":
            assert abs(s.std()/D.sd-1)<.14
            assert abs(pair.std()/D.pair_sd-1)<.14
        data.append(dict(**meta,job=index,case=name,settings=len(D.count),min_runs=2*D.count.min(),
                         W=D.W,sd_null=D.sd,mean=mean,sd=s.std(ddof=1),expectation=r@r,
                         calibration=CAL,trials=TEST,cut=threshold,rate=(s>threshold).mean(),
                         pair_mean=pair.mean(),pair_sd=pair.std(ddof=1),pair_sd_null=D.pair_sd,
                         pair_cut=cut2,pair_rate=(pair>cut2).mean()))
    rotated=[]
    if meta["copies"]==32768 and meta["profile"]=="snapshot":
        for j,r in enumerate(reflections()):
            raw=D.simulate(r,(index,10,j),125)
            rotated.append(dict(**meta,job=index,orientation=j,trials=125,
                                rate=(raw[:,0]>threshold).mean(),pair_rate=(raw[:,1]>cut2).mean()))
    print("Completed",index,meta,round(data[1]["rate"],3),flush=True)
    return data,rotated


def reflections():
    # Common orientations across designs, independent of all detector fits and tests.
    from qiskit.quantum_info import Pauli
    d=2**N
    U=np.array([Pauli("".join(w)).to_matrix() for w in product("IXYZ",repeat=N)])[1:]
    for j in range(16):
        rng=np.random.default_rng([SEED,821,j])
        Q=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0][:,:d//2]
        H=.30*(2*Q@Q.conj().T-np.eye(d))
        vec=np.einsum("ijk,kj->i",U,H).real/d
        np.testing.assert_allclose(np.linalg.eigvalsh(state(vec))*d,np.repeat([.70,1.30],d//2))
        yield vec


def main():
    out,checks,tasks=[],[],[]
    r=mixed_direction(N)
    one=np.zeros_like(r)
    one[3*4**(N-1)-1]=.30
    alternatives=dict(null=ALL_R,spread=vector(N,N),single_site=one,rotation=r)
    for name in ["sherbrooke","torino"]:
        chip=Chip(name)
        for rank in ["low","middle","high"]:
            tables=fits_for_chip(chip,rank,r,out,checks)
            for mode in (MODELS if (name,rank)==("torino","middle") else ["snapshot"]):
                path,eta,gains=layout(name,rank,N,"proxy" if mode=="snapshot" else "ideal")
                choices,plans,_=designs(eta,gains)
                for copies in [32768,65536]:
                    for label,w in plans.items():
                        meta=dict(chip=name,placement=rank,profile=mode,copies=copies,plan=label)
                        tasks.append((len(tasks),meta,Fixed(tables[mode],choices,w,copies),alternatives))
    write("graph_aer_fits",out)
    write("graph_aer_checks",checks)
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(run,tasks))
    write("graph_aer_trials",[r for block,_ in rows for r in block])
    write("graph_rotations",[r for _,block in rows for r in block])


if __name__=="__main__":
    main()
