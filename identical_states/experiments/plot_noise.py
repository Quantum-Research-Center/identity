"""Figures for the distinguishability and calibration studies."""
import numpy as np
from plot import plt, read, TEAL, RUST, DARK, BLUE
from plot_pooling import save
from matplotlib.ticker import PercentFormatter


def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#dbe4e9",lw=.65)
    ax.tick_params(length=0)


def tradeoff():
    f,(a,b)=plt.subplots(1,2,figsize=(6.45,2.62))
    f.subplots_adjust(left=.09,right=.98,top=.80,bottom=.20,wspace=.36)
    g=np.linspace(.52,1,1001)
    c=3*g**2-1
    r=np.cbrt(np.maximum(0,13.5*c))
    a.axvspan(1/np.sqrt(3),np.sqrt(29)/9,color="#f6e7d7")
    a.plot(g,np.where(c>0,2/(3+c),0),color=TEAL,lw=1.85)
    a.plot(g,np.where(r>1,(r-1)/np.maximum(1.e-10,r+c),0),color=RUST,lw=1.85)
    a.set(xlabel="Pair gain",xticks=[.55,.65,.75,.85,.95],ylabel="Fraction of Bell runs",
          ylim=(-.03,.78))
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.text(.68,.64,"Fastest decay of misses",color=TEAL,fontsize=7.25)
    a.text(.685,.155,"Minimum W",color=RUST,fontsize=7.4)
    a.set_title("A   One link, ideal sites",fontsize=9,pad=10)
    sizes=[2,4,6,8,10]
    paths=read("noise_paths")
    for chip,rank,model,color,marker,label in [
        ("torino","low","ideal",DARK,"o","Ideal"),
        ("torino","middle","proxy",BLUE,"s","Torino"),
        ("sherbrooke","middle","proxy",TEAL,"^","Sherbrooke")]:
        rows=[x for x in paths if x["chip"]==chip and x["placement"]==rank and x["model"]==model]
        ratio=[float(x["rate_at_W"])/float(x["optimal"]) for x in rows]
        b.plot(sizes,ratio,color=color,marker=marker,lw=1.4,ms=4,label=label)
    b.set(xlabel="Qubits",xticks=sizes,ylim=(.5,1.04),ylabel="Rate retained by minimizing W")
    b.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    b.legend(frameon=False,fontsize=7,loc="lower left")
    b.set_title("B   Paths on two layouts",fontsize=9,pad=10)
    for ax in a,b:grid(ax)
    save(f,"graph_tradeoff")


def parity():
    rows=read("torino_curves")
    tests=read("torino_tests")
    f,aa=plt.subplots(1,3,figsize=(6.45,2.55),sharey=True)
    f.subplots_adjust(left=.105,right=.98,top=.70,bottom=.22,wspace=.14)
    for i,(ax,pair) in enumerate(zip(aa,["12-18","80-92","87-88"])):
        grid(ax)
        ax.set_title("Sites "+pair.replace("-"," and "),fontsize=8.4,pad=8)
        ax.axhline(.9,color="#8797a4",ls=":",lw=1)
        for axis,color,ls in [("X",TEAL,"-"),("Z",RUST,"--")]:
            tab=[x for x in rows if x["pair"]==pair and x["axis"]==axis]
            test,=[x for x in tests if x["pair"]==pair and x["axis"]==axis]
            ax.plot([int(x["n"]) for x in tab],[float(x["power"]) for x in tab],
                    color=color,ls=ls,lw=1.7,label=axis+axis)
            ax.scatter([int(test["shots"])],[float(test["power"])],s=20,facecolor=color,
                       edgecolor="white",linewidth=.55,zorder=4)
        xmax=80 if i<2 else 300
        ax.set(xlim=(0,xmax),ylim=(0,1.05),xticks=[0,xmax/2,xmax],yticks=[0,.3,.6,.9],
               xlabel="Candidate copies")
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    aa[0].set_ylabel("Worst-case detection")
    f.legend(*aa[0].get_legend_handles_labels(),frameon=False,ncol=2,loc="upper center",
             bbox_to_anchor=(.54,1.01),fontsize=8)
    save(f,"graph_parity")


def repeats():
    f,aa=plt.subplots(1,2,figsize=(6.45,2.63),sharey=True)
    f.subplots_adjust(left=.105,right=.98,top=.73,bottom=.20,wspace=.13)
    table=read("torino_parities")
    for label,ax in enumerate(aa):
        ax.axvspan(2.5,4.35,color="#edf2f6",zorder=0)
        for pair,axis,color,marker in [("12-18","X",TEAL,"o"),("80-92","Z",BLUE,"s"),
                                       ("87-88","X",RUST,"^")]:
            selected=[r for r in table if r["axis"]==axis and r["pair"]==pair and int(r["label"])==label]
            selected.sort(key=lambda r:int(r["repeat"]))
            y=np.array([float(r["odd"])/int(r["shots"]) for r in selected])
            if label:
                y=1-y
            ax.plot(range(5),100*y,lw=1.25,color=color,marker=marker,ms=4,label=pair.replace("-",", ")+"   "+axis*2)
        grid(ax)
        ax.set(xticks=range(5),yticks=[0,4,8,12,16],xlim=(-.2,4.35),ylim=(0,16.1),xlabel="Repeat number")
        ax.yaxis.set_major_formatter(PercentFormatter(100,decimals=0))
        ax.set_title(["A   Target, 19 October","B   Alternative, 8 November"][label],fontsize=8.7,pad=8)
    aa[0].set_ylabel("Unexpected parity")
    f.legend(*aa[0].get_legend_handles_labels(),frameon=False,ncol=3,loc="upper center",
             bbox_to_anchor=(.54,1.01),fontsize=7.8)
    save(f,"graph_repeats")


if __name__=="__main__":
    tradeoff()
    parity()
    repeats()
