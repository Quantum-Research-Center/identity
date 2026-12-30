"""Check Appendix N against the stored Kingston data without regenerating them."""
import numpy as np
from graph_design import read, columns, designs
from graph_aer import Fixed
from noisy_design import game


def rows(name):
    return read("kingston_"+name)


def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-12)


def verify_maps():
    sites = {int(r["site"]): r for r in rows("nodes")}
    edges = {tuple(sorted((int(r["src"]),int(r["dst"])))):r for r in rows("edges")}
    assert len(sites)==156 and len(edges)==176
    eligible = {e for e,r in edges.items() if r["eligible"]=="True"}
    assert len(eligible)==164
    assert set(sites)-set(sum(eligible,()))=={31,96,120,132,146}
    assert sites[146]["t1_us"]==sites[146]["t2_us"]==""
    assert float(sites[131]["sx"])==1.
    used=set()
    for r in rows("layouts"):
        p=tuple(map(int,r["path"].split("-")))
        assert len(p)==int(r["n"])==len(set(p))
        links=[tuple(sorted(e)) for e in zip(p,p[1:])]
        assert eligible.issuperset(links)
        close(float(r["score"]),sum(float(sites[q]["readout"]) for q in p)
              +sum(float(edges[e]["error"]) for e in links))
        if len(p)<10:
            assert used.isdisjoint(p)
            used.update(p)
    assert len(used)==18
    assert len(rows("paths"))==15
    for row in rows("paths"):
        p=tuple(map(int,row["path"].split("-")))
        eta=np.array([1-2*float(sites[i]["readout"]) for i in p])
        gains={(i,i+1):1-4*float(edges[tuple(sorted(e))]["error"])/3
               for i,e in enumerate(zip(p,p[1:]))}
        _,A,_=columns(eta,gains)
        _,_,lo,hi=game(A)
        close([lo,hi],[float(row[k]) for k in ("rate","upper")])
        _,_,opt=designs(eta,gains)
        close(opt[:3],[float(row[k]) for k in ("single","fixed","switch")])
    print("Checked graph, disjoint placements and both objectives on 15 path prefixes.")
    return sites,edges


def verify_phases():
    data={(r["pair"],r["basis"],float(r["phase"])):float(r["snapshot"])
          for r in rows("phase_means")}
    assert len(data)==195
    for r in rows("harmonics"):
        c,a,b=[float(r[x]) for x in ("offset","cosine","sine")]
        if r["basis"]=="XX":
            assert abs(b)<1.e-12
        for (p,j,x),y in data.items():
            if (p,j)==(r["pair"],r["basis"]):
                close(y,c+a*np.cos(x)+b*np.sin(x))
    for r in rows("phase"):
        p,x,n,n0=r["pair"],float(r["phi"]),int(r["shots"]),int(r["baseline"])
        for axis in ("XX","XY"):
            pos,neg,zero=[data[p,axis,v] for v in (x,-x,0.)]
            s=(pos-neg)/2 if axis=="XY" else zero-(pos+neg)/2
            var=((1-pos**2)+(1-neg**2))/(4*n)
            if axis=="XX":
                var+=(1-zero**2)/n0
            close(s,float(r[axis.lower()]))
            close(np.sqrt(var),float(r["se_"+axis.lower()]))
    print("Checked 195 simulated parity means, signed phase contrasts and standard errors.")


def verify_trials(sites,edges):
    assert len(rows("checks"))==5
    for r in rows("checks"):
        assert int(r["settings"])==171 and float(r["max_error"])<1.e-12
    fits={}
    for r in rows("fits"):
        if r["profile"]=="snapshot":
            block=tuple(map(int,r["sites"].split("-")))
            F=np.fromstring(r["values"],sep=" ").reshape(2**len(block),-1)
            fits.setdefault(r["placement"],{})[block,int(r["k"])]=F
    assert len(rows("trials"))==45
    for r in rows("trials"):
        if r["case"]!="null":
            continue
        p=tuple(map(int,r["path"].split("-")))
        eta=np.array([1-2*float(sites[i]["readout"]) for i in p])
        gains={(i,i+1):1-4*float(edges[tuple(sorted(e))]["error"])/3
               for i,e in enumerate(zip(p,p[1:]))}
        choices,plans,_=designs(eta,gains)
        D=Fixed(fits[r["placement"]],choices,plans[r["plan"]],32768)
        close(D.pair_sd,float(r["pair_sd_null"]))
        assert D.count.sum()==16384
    for r in rows("trials"):
        assert int(r["calibration"])==3999 and int(r["trials"])==2000
        z=float(r["pair_rate"])*2000
        assert 0<=z<=2000
        close(z,round(z))
        assert abs(float(r["pair_mean"])-float(r["expectation"]))<6*float(r["pair_sd"])/np.sqrt(2000)
    print("Checked 855 setting comparisons, model variances and 45 Monte Carlo summaries.")


if __name__=="__main__":
    sites,edges=verify_maps()
    verify_phases()
    verify_trials(sites,edges)
