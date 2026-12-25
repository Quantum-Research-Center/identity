"""Independent replay, graph formula and finite-schedule certificate checks."""
from collections import Counter, defaultdict
from itertools import product, combinations
import json
import numpy as np
from scipy.special import rel_entr
from scipy.stats import binom
from graph_design import columns, read, DATA
from noisy_design import game
from noisy_identity import PAIRS, replay
from ibm_identity import prepare
from qiskit.quantum_info import Statevector

close=np.testing.assert_allclose


def check_reference():
    from reference_budget import conditional,finite_power
    for n in [2,8,16,50]:
        for m in [3,7,19]:
            t=conditional(n,m)
            for q in np.linspace(0.,1.,17):
                close(finite_power(t,q,q),.05,atol=1e-12)
    for row in read('torino_reference'):
        if row['per_arm']=='300':
            assert float(row['guaranteed']) > .90
    print("Verified conditional size and balanced-reference power bounds.")


def graph_tests():
    rng=np.random.default_rng(59127)
    checks=0
    for n in range(2,8):
        for gamma, eta in [(1.,1.),(.52,.79),(.59,.95),(.91,.71)]:
            for _ in range(4):
                pairs=[(i,j) for i in range(n//2) for j in range(n//2,n) if rng.random()<.59]
                mult,V,ms=columns(np.full(n,eta),dict.fromkeys(pairs,gamma))
                k=max(map(len,ms))
                cover=next(set(x) for x in combinations(range(n),k)
                           if all(i in x or j in x for i,j in pairs))
                a,s=3*gamma**2,eta**2/3
                expected=s**n if a<=1 else s**(n-2*k)*(a*s*s/(1+(a-1)*s))**k
                _,_,opt,_=game(V)
                close(opt,expected,rtol=1e-8)
                prob=1/(1+(a-1)*s) if a>1 else 1.
                weights=np.array([np.prod([p if S>>i & 1 else 1-p for i in range(n)
                                  for p in [prob if i in cover else 1.]]) for S in range(1,1<<n)])
                close(weights.sum(),1.)
                close((weights@V).max(),expected,rtol=1.e-10)
                checks+=1
    print("Verified matching formula and cover witness on",checks,"bipartite instances.")


def verify_torino():
    rows=read("torino_tests")
    assert len(rows)==6
    for pair in PAIRS:
        sub=[r for r in rows if r["pair"]==pair]
        chosen,=[r for r in sub if r["chosen"]=="1"]
        n=int(chosen['shots'])
        u,q=float(chosen["u"]),float(chosen["l"])
        assert n==int(chosen['lower'])==int(chosen['upper'])
        if chosen['dominant']=="0":
            u=min(float(r["u"]) for r in sub)
            q=max(float(r["l"]) for r in sub)
        for r in sub:
            c,d=np.linalg.solve([[1-u,u],[1-q,q]],[float(r["u"]),float(r["l"])])
            assert min(c,d)>-1e-10 and max(c,d)<1+1e-10
        # Directly spend the size budget on the most diagnostic counts.
        def greedy(n,x,y):
            k=np.arange(n,-1,-1)
            p0=binom.pmf(k,n,x)
            p1=binom.pmf(k,n,y)
            prob=np.clip((.05-np.r_[0.,p0.cumsum()[:-1]])/p0,0.,1.)
            return prob@p1
        assert greedy(n-1,u,q)<.90
        close(greedy(n,float(chosen['u']),float(chosen['l'])),float(chosen['power']))
        assert float(chosen['power'])>=.90
    # Brute-force replay for small banks.
    banks=[[1,0,1,0,0],[0,1,1,1,1]]
    values=[]
    for seq in product(range(2),repeat=3):
        t=sum(seq)
        draws=[sum(x)+sum(y) for x in combinations(banks[0],3-t) for y in combinations(banks[1],t)]
        values.append((.15**t)*(.85**(3-t))*np.mean([(a>1)+.3*(a==1) for a in draws]))
    close(replay(3,(1,.3),.15,[2,4],[5,5]),sum(values))
    for axis,label in product("XZ",[0,1]):
        p=Statevector.from_instruction(prepare(axis,label).remove_final_measurements(inplace=False)).probabilities()
        close(p[1]+p[2],label,atol=1.e-10)
    print("Verified all three lower bounds, feasible tests, parity circuits and held-out sampling formula.")


def verify_records():
    def data(stem):
        return json.loads((DATA/"torino_aer"/(stem+".json")).read_text())
    assert data("plan")["live"] is False
    for phase in ("calibration","validation"):
        bits,records,order=[data(phase+"-"+key) for key in ("bits","results","order")]
        assert len(bits)==len(records)==len(order)
        assert sum(map(len,bits))=={"calibration":122880,"validation":336896}[phase]
        for x,r,o in zip(bits,records,order):
            assert len(x)==r['shots'] and r==dict(**o,odd=sum(b in ['10','01'] for b in x))
    tests={r['pair']:r for r in data("tests") if r['chosen']}
    pooled=defaultdict(Counter)
    for r in records:
        assert tests[r["pair"]]["axis"]==r["axis"]
        pooled[r["pair"],r["trial"],r["t"]].update(odd=r["odd"],size=r["shots"])
    assert len(pooled)==3072
    decisions=data("decisions")
    for d in decisions:
        k=d["odd"]
        t=tests[d["pair"]]
        assert pooled.pop((d["pair"],d["trial"],d["t"]))==Counter(odd=k,size=t["shots"])
        if k!=t["threshold"]:
            assert int(k>t["threshold"])==d["reject"]
    assert not pooled
    for rate in data("rates"):
        x=[d["reject"] for d in decisions if (d["pair"],d["t"])==(rate["pair"],rate["t"])]
        assert rate["trials"]==len(x)==512
        close(rate["rate"],np.mean(x))
    print("Verified 459,776 simulated bits of parity and 3,072 independent trial summaries.")


def verify_maps():
    fits,plans,hard=[read("graph_aer_fits"),read("noise_schedule"),read("noise_alternatives")]
    for r in read("noise_menu"):
        def select(row):
            return all(row[x]==r[x] for x in ("profile","chip","placement"))
        table={(row['sites'],row['k']):np.fromstring(row['values'],sep=" ").reshape(
                   2**len(row['sites'].split("-")),-1) for row in fits if select(row)}
        plan=[x for x in plans if select(x)]
        assert len(plan)==171
        mass=np.zeros(510)
        for x in filter(select,hard):
            mass[int(x['word'])-1+255*(int(x["sign"])<0)]=float(x["mass"])
        close(mass.sum(),1.)
        assert np.min(mass)>=0
        logs,dist=[],[]
        for setting in plan:
            F=np.ones((1,1))
            for block in setting["setting"].split():
                F=np.kron(F,table[tuple(block.split(':'))])
            p=F[:,:1]
            q=p+.30*np.column_stack((F[:,1:],-F[:,1:]))
            assert q.min()>0
            logs.append(np.sum(rel_entr(p,q),axis=0))
            dist.append(-np.log(np.sum(np.sqrt(p*q),axis=0)))
        w=np.array([float(x["weight"]) for x in plan])
        n=np.array([int(x["shots"]) for x in plan])
        assert min(w)>=0 and min(n)>=0
        close(sum(w),1.)
        close((w@logs).min(),float(r["optimal"]),atol=1e-12)
        close((logs@mass).max(),float(r["upper"]),atol=1e-12)
        assert n.sum()==int(r["sufficient"])
        assert (n@dist).min()>=.5*np.log(510/.005)-1e-9
    print("Verified schedules, alternative weights and finite guarantees for 12 menus.")


if __name__=="__main__":
    graph_tests()
    check_reference()
    verify_torino()
    verify_records()
    verify_maps()
