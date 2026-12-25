"""Figures for the fixed-schedule paper, from saved CSV files."""
import numpy as np
from plot import read, plt, FIG, DARK, BLUE, TEAL, RUST
from matplotlib.ticker import PercentFormatter

def save(fig, stem):
    for ext in ["pdf","png"]:
        fig.savefig(FIG/f"{stem}.{ext}", dpi=220)
    plt.close(fig)

def frame(a, ylabel="Detection probability"):
    a.set(ylim=(-3,103), yticks=[0,25,50,75,100], ylabel=ylabel)
    a.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    a.set_axisbelow(True)
    a.grid(axis="y", color="#dbe4e9", lw=.65)
    a.tick_params(length=0)

def failure():
    exact = read("distributed_exact")
    fig, (a,b) = plt.subplots(1,2, figsize=(6.45,2.64), gridspec_kw={"width_ratios":[1,1.25]})
    fig.subplots_adjust(left=.09,right=.978,top=.81,bottom=.2,wspace=.38)
    k = np.arange(6)
    a.set_title("A   Same total squared change", pad=11, fontsize=9)
    a.bar(k, .30*3**(-k/2), color=[DARK]+[TEAL]*5,width=.62)
    for i in k:
        a.text(i, .30*3**(-i/2)+.009, f"{.30*3**(-i/2):.3f}", ha="center",fontsize=7)
    a.set(ylim=(0,.354),xticks=k,xticklabels=3**k,yticks=[0,.1,.2,.3],
          xlabel="Correlations that change",ylabel="Change in each mean")
    a.grid(axis="y",color="#dbe4e9",lw=.65)
    a.set_axisbelow(True)
    a.tick_params(length=0)
    b.set_title("B   Detection with one sign per run",pad=11,fontsize=9)
    vals=np.array([[float(x[key]) for x in exact if int(x["tilted"]) == (0 if j==0 else int(x["n"]))]
                   for j,key in enumerate(["power","power","null"])])
    for v,label,col,mark in zip(vals,["One","Spread","No change"],[DARK,RUST,"#77808b"],["o","s",""]):
        b.plot(np.arange(1,6),100*v,marker=mark,lw=1.8,ms=4,ls="--" if not mark else "-",color=col)
    b.text(3.30,89,"One", color=DARK,fontsize=8,weight="bold")
    b.text(2.37,46,"Spread",color=RUST,weight="bold",fontsize=8)
    b.text(1.15,10.5,"No change",color="#5d6670",fontsize=8)
    frame(b)
    b.set(xticks=range(1,6), xlabel="Qubits")
    save(fig,"pooled_failure")


def comparisons():
    data=read("pooled_trials")
    def pick(j,c):
        x,=[x for x in data if int(x["job"])==j and x["case"]==c]
        return x
    fig,a=plt.subplots(figsize=(6.45,2.89))
    fig.subplots_adjust(left=.105,right=.97,bottom=.18,top=.765)
    for name,label,color,marker in [("within","Within bases, halves",BLUE,"s"),
                                    ("split","Across bases, halves",DARK,"^"),
                                    ("within_pairs","Within bases, all pairs","#795581","v"),
                                    ("all_pairs","Across bases, all pairs",TEAL,"o"),
                                    ("peak","Largest signal",RUST,"D")]:
        a.plot(range(6),[100*float(pick(9,"tilt"+str(i))[name]) for i in range(6)],
               marker=marker,label=label,color=color,lw=1.7,ms=4)
    frame(a)
    a.set(xlabel="Correlations that change on five qubits",xticks=range(6),xticklabels=3**np.arange(6))
    fig.legend(*a.get_legend_handles_labels(),loc="upper center",ncol=3,fontsize=8,
               frameon=False,columnspacing=1.4,handlelength=1.35)
    save(fig,"pooled_comparison")

    fig,axes=plt.subplots(1,2,figsize=(6.45,2.64),sharey=True)
    fig.subplots_adjust(left=.107,right=.98,bottom=.15,top=.73,wspace=.16)
    for ax, base,chip in zip(axes,[22,28],["Sherbrooke","Torino"]):
        ax.set_title(chip,fontsize=9)
        for shift,off,col,label in [(-.18,0,BLUE,"Direct detector"),(.18,1,TEAL,"Selected detector")]:
            bars=ax.bar(np.arange(3)+shift,[float(pick(base+i*2+off,"tilt5")["all_pairs"])*100
                                        for i in range(3)],color=col,width=.34,label=label)
            ax.bar_label(bars,fmt="%.1f",padding=2,fontsize=7)
        frame(ax, "Detection probability" if base==22 else "")
        ax.set(xticks=np.arange(3),xticklabels=["Low","Middle","High"])
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",ncol=2,frameon=False)
    save(fig,"pooled_layout")


def cost():
    fig,a=plt.subplots(figsize=(6.45,2.62))
    fig.subplots_adjust(left=.11, right=.972, top=.85, bottom=.20)
    n=np.arange(1,19)
    for y,label,col,mark in [((4.**n-1)**1.5,"One product per run",RUST,"o"),
                           (np.sqrt(30.**n-3.**n),"Within bases",DARK,"s"),
                           (np.sqrt(28.**n-1),"Across bases",TEAL,"^")]:
        a.plot(n,y/np.sqrt(28.**n-1),label=label,marker=mark,color=col,ms=3,lw=1.4)
    a.set_yscale("log")
    a.set(xticks=[1,3,6,9,12,15,18],xlabel="Qubits",ylabel="Relative null spread")
    a.set_yticks([1,2,10,100,1000],labels=["1×","2×","10×","100×","1,000×"])
    a.tick_params(which="both",length=0)
    a.grid(axis="y",color="#dbe4e9",lw=.65)
    fig.legend(*a.get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False,fontsize=8)
    save(fig,"pooled_cost")


if __name__=="__main__":
    failure()
    comparisons()
    cost()
