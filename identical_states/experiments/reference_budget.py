"""Tests with fresh matched reference shots under a common unknown offset."""
import numpy as np
from scipy.stats import hypergeom, binom, fisher_exact
from graph_design import read,write


def conditional(n,m,alpha=.05):
    """Randomization at the one-sided Fisher critical value for each total.

    Rows count successes in m reference trials, columns in n candidate trials.
    The null conditional number of candidate disagreements is hypergeometric.
    """
    s=np.arange(n+m+1)
    k=hypergeom.isf(alpha,m+n,s,n).astype(int)
    mass=hypergeom.pmf(k,m+n,s,n)
    coin=(alpha-hypergeom.sf(k,m+n,s,n))/mass
    assert coin.min()>-1e-9 and coin.max()<1+1e-9
    j=np.arange(n+1)[None,:]
    total=np.arange(m+1)[:,None]+j
    T=(j>k[total])+coin[total]*(j==k[total])
    assert np.diff(T,axis=0).max()<1.e-9 and np.diff(T,axis=1).min()>-1.e-9
    return T


def bank_law(m, k, n):
    return hypergeom.pmf(np.arange(m+1),n,k,m)


def finite_power(T,a,b):
    m,n=np.array(T.shape)-1
    return binom.pmf(np.arange(m+1),m,a) @ T @ binom.pmf(np.arange(n+1),n,b)


def distinct_banks(T,pair,axis,t):
    """Use repeat 3 for the reference and repeat 4 for the candidate."""
    rows=[r for r in read("torino_parities") if r["pair"]==pair and r["axis"]==axis]
    counts={(int(r["label"]),int(r["repeat"])):int(r["odd"]) for r in rows}
    m,n=np.array(T.shape)-1
    ref=bank_law(m,counts[0,3],2048)
    alt=np.zeros(n+1)
    for j,weight in enumerate(binom.pmf(np.arange(n+1),n,t)):
        if weight>1.e-19:
            alt+=weight*np.convolve(bank_law(n-j,counts[0,4],2048),bank_law(j,counts[1,4],2048))
    np.testing.assert_allclose(alt.sum(),1.,atol=1.e-12)
    return ref@T@alt


def calculate():
    rows=[]
    for m in [50,100,150,200,250,300,350,400,450,500]:
        T=conditional(m,m)
        for a in [0.,.001,.1,.55,.87,1.]:
            np.testing.assert_allclose(finite_power(T,a,a),.05,atol=1.e-10)
        for r in read("torino_tests"):
            if r['chosen']!="1":
                continue
            pair=r['pair']
            odd=[int(x['odd']) for x in read("torino_parities") if x['pair']==pair
                 and x['axis']==r['axis'] and x['label']=='0' and int(x['repeat'])>=3]
            pvalue=fisher_exact([[x,2048-x] for x in odd]).pvalue
            endpoints=[x for x in read("torino_intervals") if x['pair']==pair and x['axis']==r['axis']]
            a,b=[float(x['check'])/float(x['m_check']) for x in endpoints]
            u,l=float(r['u']),float(r['l'])
            rows.append(dict(pair=pair,axis=r["axis"],per_arm=m,total=m*2,repeat_p=pvalue,
                          guaranteed=finite_power(T,u,l),
                          check_fit=finite_power(T,a,.85*a+.15*b),
                          null_replay=distinct_banks(T,pair,r['axis'],0.),
                          mixture_replay=distinct_banks(T,pair,r['axis'],.15)))
    return rows


if __name__=="__main__":
    trials=calculate()
    for r in trials:
        if r["per_arm"]==300:
            print(r["pair"],"300 shots per arm, lower power %.6f, null replay %.6f, p %.6f" %
                  (r["guaranteed"],r["null_replay"],r["repeat_p"]))
    write("torino_reference",trials)
