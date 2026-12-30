"""Regenerate the figures for Appendix N from the offline Kingston study."""
from plot import FIG, DARK, TEAL, RUST, BLUE, np, plt, read
from matplotlib.patches import Circle
from matplotlib.ticker import PercentFormatter
from scipy.stats import binomtest

REGIONS = ("low", "middle", "high")
COLORS = (TEAL, BLUE, RUST)


def save(fig, stem):
    for ext in ("pdf","png"):
        fig.savefig(FIG / f"kingston_{stem}.{ext}", bbox_inches="tight",
                    pad_inches=.05, dpi=215)
    plt.close(fig)


def graph():
    nodes = read("kingston_nodes")
    positions = {int(row["site"]):(int(row["x"]),-int(row["y"])) for row in nodes}
    edges = {tuple(sorted((int(r["src"]),int(r["dst"])))):r["eligible"]=="True"
             for r in read("kingston_edges")}
    assert len(positions)==156 and len(edges)==176 and sum(edges.values())==164
    occupied = {v for e in edges if edges[e] for v in e}
    points, links = {}, {}
    for row in read("kingston_layouts"):
        if int(row["n"])>4:
            continue
        p = list(map(int,row["path"].split("-")))
        color = COLORS[REGIONS.index(row["region"])]
        for v in p:
            assert v not in points
            points[v]=color
        for u,v in zip(p,p[1:]):
            links[tuple(sorted((u,v)))]=color
    fig,ax=plt.subplots(figsize=(7.1,6.68))
    ax.axis("off")
    ax.set(xlim=(.55,16.45),ylim=(-15.45,-.55),aspect="equal")
    for e,good in edges.items():
        i,j=e
        ax.plot(*zip(positions[i],positions[j]),
                color=links.get(e,"#7e99a9" if good else RUST),
                lw=3.2 if e in links else 1.15,ls="-" if good else (0,(1.5,1.25)))
    for v,xy in positions.items():
        col=points.get(v,"#edf3f7" if v in occupied else "#ffdfce")
        ax.add_patch(Circle(xy,.392,facecolor=col,
                            edgecolor=points.get(v,"#94afbd" if v in occupied else RUST),
                            lw=.6,zorder=3))
        ax.text(*xy,str(v),fontsize=7.4,color="white" if v in points else DARK,
                weight="bold" if v in points else "normal",ha="center",va="center",zorder=4)
    fig.tight_layout(pad=0)
    save(fig,"map")


def signals():
    fig,axes=plt.subplots(1,2,figsize=(6.4,2.32),sharey=True)
    rows=read("kingston_phase")
    for ax,kind,head in zip(axes,("xy","xx"),("Odd part of XY","Even change in XX")):
        for r,col in zip(REGIONS,COLORS):
            data=[d for d in rows if d["region"]==r and int(d["shots"])==2048]
            x=[float(d["phi"]) for d in data]
            y=[float(d[kind])/float(d["se_"+kind]) for d in data]
            ax.plot(x,y,marker="o",markersize=3.3,lw=1.45,color=col,label=data[0]["pair"])
        ax.set(yscale="log",xscale="log",ylim=(.012,110),xlabel="Phase (radians)")
        ax.set_xticks(x,[".025",".05",".1",".2",".4",".8"])
        ax.set_yticks([.02,.1,1,10,100],["0.02","0.1","1","10","100"])
        ax.minorticks_off()
        ax.axhline(1,color=DARK,ls="--",lw=.8)
        ax.set_title(head,fontsize=9)
        ax.grid(axis="y",alpha=.25)
    axes[0].set_ylabel("Signal / standard error")
    axes[0].legend(ncol=1,fontsize=7.2,frameon=False,loc="lower right")
    fig.tight_layout(pad=.25)
    save(fig,"phase")


def detection():
    rows=read("kingston_trials")
    places=["low","middle","high","ideal_sx131","rescreened"]
    fig,ax=plt.subplots(figsize=(6.35,2.5))
    for i,(schedule,label,col) in enumerate(zip(("single","fixed","switch"),
                                   ("Separate","Fixed partners","Changing partners"),
                                   ("#71899b",TEAL,RUST))):
        x=np.arange(5)+(i-1)*.215
        y=[]; err=[]
        for place in places:
            d,=[d for d in rows if d["placement"]==place and d["case"]=="spread"
                and d["plan"]==schedule]
            n=int(d["trials"])
            p=float(d["pair_rate"])
            ci=binomtest(round(n*p),n).proportion_ci(.95,method="exact")
            y.append(p)
            err.append((p-ci.low,ci.high-p))
        ax.bar(x,y,width=.205,color=col,label=label,zorder=2)
        ax.errorbar(x,y,yerr=np.array(err).T,fmt="none",color=DARK,lw=.85,capsize=1.8,zorder=3)
    ax.set(ylim=(0,1.045),ylabel="Detection probability")
    ax.set_xticks(range(5),["Low","Middle","High","High with ideal\nSX on site 131","Alternate\npath"])
    ax.axvline(2.5,color="#90a6b1",lw=.9,ls="--")
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y",alpha=.25)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1),frameon=False,ncol=3,fontsize=8)
    fig.tight_layout(pad=.25)
    save(fig,"detection")


def scaling():
    rows=read("kingston_paths")
    fig,axes=plt.subplots(1,2,figsize=(6.35,2.04))
    for rank,col in zip(REGIONS,COLORS):
        data=[d for d in rows if d["region"]==rank]
        n=np.array([int(d["n"]) for d in data])
        for ax,key in zip(axes,["switch","rate"]):
            y=[float(d[key]) for d in data]
            ax.semilogy(n,y,color=col,marker="o",ms=3,lw=1.4,label=rank.title())
            ax.set_xticks(n)
            ax.set_xlabel("Number of qubits")
            ax.grid(axis="y",alpha=.25)
    axes[0].set_title("Cost factor $W_G$",fontsize=9)
    axes[1].set_title(r"Small-change rate $\Lambda_G$",fontsize=9)
    axes[0].legend(loc="upper left",frameon=False,fontsize=7)
    fig.tight_layout(pad=.3)
    save(fig,"scaling")


if __name__=="__main__":
    graph()
    signals()
    detection()
    scaling()
