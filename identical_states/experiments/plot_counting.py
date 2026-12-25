"""Exact teaching example for the report. No chip measurements are used."""
import os
from pathlib import Path
from math import comb
os.environ.setdefault("MPLBACKEND","Agg")
os.environ.setdefault("MPLCONFIGDIR",str(Path(__file__).resolve().parents[2]/"tmp"/"mpl"))
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

FIG = Path(__file__).resolve().parents[1]/'figures'


def law(n,p):
    return np.array([comb(n,k) * p**k * (1-p)**(n-k) for k in range(n+1)])


def best_count_test(n, p0, p1, alpha=.05):
    """Fill the false-alarm allowance, starting at the largest counts."""
    if not (0 < p0 < p1 < 1 and 0 < alpha < 1):
        raise ValueError("Expected 0 < p0 < p1 < 1 and 0 < alpha < 1")
    correct, faulty = law(n, p0), law(n, p1)
    tail = np.cumsum(correct[::-1])
    k = n - int(np.searchsorted(tail, alpha))
    coin = (alpha - correct[k+1:].sum()) / correct[k]
    power = faulty[k+1:].sum() + coin * faulty[k]
    assert 0 <= coin <= 1
    np.testing.assert_allclose(correct[k+1:].sum() + coin * correct[k], alpha)
    return k, coin, power


def main():
    p0=.04
    p1=.85*p0+.15*.94
    n=50
    p,q=law(n,p0),law(n,p1)
    np.testing.assert_allclose([p.sum(),q.sum()],1.)
    for threshold in [5,6]:
        print(f"Reject from {threshold} disagreements. False alarm {p[threshold:].sum():.6%}, detection {q[threshold:].sum():.6%}")
    print(f"Probability of missing a 15% fault with 15 ideal shots: {.85**15:.6%}")
    assert p[5:].sum()<.05 and q[5:].sum()>=.90 and q[6:].sum()<.90
    first = next(m for m in range(1, n+1)
                 if best_count_test(m, p0, p1)[2] >= .90)
    assert first == 41
    for m in [first-1, first]:
        k, coin, power = best_count_test(m, p0, p1)
        print(f"{m} trials, reject above {k}, reject at {k} with "
              f"probability {coin:.8f}, detection {power:.6%}")
    dark,blue,orange="#15324a","#007975","#b54826"
    plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"text.color":dark,
                         "xtick.color":dark,"ytick.color":dark,"axes.labelcolor":dark})
    f,ax=plt.subplots(figsize=(6.15,2.75))
    f.subplots_adjust(left=.115,right=.985,top=.8,bottom=.2)
    x=np.arange(18)
    ax.axvspan(4.5,17.55,color="#fbf0e8",zorder=0)
    ax.axvline(4.5,color="#9c543b",ls="--",lw=1)
    ax.bar(x-.195,p[:18],width=.375,color=blue,label="Correct source")
    ax.bar(x+.195,q[:18],width=.375,color=orange,label="15% faulty preparations")
    ax.text(4.85,.272,"Reject at five or more",color=orange,fontsize=8,weight="bold",va="center")
    ax.set(xlim=(-.55,17.55),ylim=(0,.30),xticks=x,yticks=np.arange(0,.31,.1),
           xlabel="Number of disagreements in 50 trials",ylabel="Probability")
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.tick_params(length=0,labelsize=8)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.grid(axis="y",lw=.6,color="#cbd8df")
    ax.set_axisbelow(True)
    ax.legend(ncol=2,loc="lower left",bbox_to_anchor=(-.01,1.02),frameon=False,borderaxespad=0)
    for ext in ["pdf","png"]:
        f.savefig(FIG/("graph_counting."+ext),dpi=220)
    plt.close(f)


if __name__=="__main__":
    main()
