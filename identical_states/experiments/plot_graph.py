"""Regenerate manuscript figures from the graph study CSVs."""
import numpy as np
from plot import plt, FIG, DARK, TEAL, BLUE, RUST
from matplotlib.patches import Circle, Arc
from matplotlib.ticker import PercentFormatter
from graph_design import read
from plot_pooling import save

def choices():
    f,axes=plt.subplots(1,3,figsize=(6.45,1.95))
    f.subplots_adjust(left=.09,right=.98,top=.8,bottom=.04,wspace=.15)
    groups = [[[0,1],[2,3]],[[0,2],[1,3]]]
    schedules=[[[],[],[]],[groups[0],[[0,1]],[[2,3]]],[groups[0],groups[1],[[0,3],[1,2]]]]
    for i,(a,rows) in enumerate(zip(axes,schedules)):
        a.set_title(["Separate sites","Fixed partners","Changing partners"][i],fontsize=8.8,pad=8)
        for j,row in enumerate(rows):
            y=2.4-1.2*j
            if i==0:a.text(-.54,y,"Run "+str(j+1),ha="right",va="center",fontsize=7,color=DARK)
            for k,(x,z) in enumerate(row):
                if z-x==1:
                    a.plot([x,z],[y,y],lw=1.8,c=TEAL)
                else:
                    a.add_patch(Arc(((x+z)/2,y),z-x,.91,theta1=0 if k==0 else 180,
                                    theta2=180 if k==0 else 360,lw=1.65,color=TEAL))
            for x in range(4):
                paired=any(x in m for m in row)
                a.add_patch(Circle((x,y),.20,facecolor=TEAL if paired else "#e7eef3",
                                   edgecolor=TEAL if paired else DARK,zorder=4))
                a.text(x,y,str(x+1),va="center",ha="center",color="white" if paired else DARK,fontsize=7.5,zorder=5)
        a.set(xlim=(-.35,3.35),ylim=(-.46,2.91),aspect="equal")
        a.axis("off")
    save(f,"graph_choices")


def scaling():
    f,(a,b)=plt.subplots(1,2,figsize=(6.45,2.75))
    f.subplots_adjust(left=.09,right=.976,top=.82,bottom=.2,wspace=.36)
    dense=read("graph_dense")
    for key,label,c in [("single","Separate sites",RUST),("fixed","Fixed pairs",BLUE),("switch","All partners",TEAL)]:
        rows=[x for x in dense if float(x["gamma"])==1 and int(x["n"])<=32]
        n=np.array([int(x["n"]) for x in rows])
        w=np.array([float(x[key])/float(x["unrestricted"]) for x in rows])
        a.plot(n,w,color=c,lw=1.75)
        if key == "single":
            a.text(5.8,450,label,color=c,ha="left",fontsize=7.35)
        else:
            a.text(31,w[-1]*1.55,label,color=c,ha="right",fontsize=7.35)
    a.set(yscale="log",xticks=[2,8,16,24,32],yticks=[1,10,100,1000,10000],
          yticklabels=["1","10","100","1,000","10,000"],xlabel="Qubits",ylabel="Relative cost",ylim=(.72,18000))
    a.set_title("A   Ideal connectivity options",fontsize=8.6,pad=10)
    g=np.linspace(.4,1,601)
    t=2/np.maximum(2/27,3*g*g-1)
    base=(1+3*t**(2/3))**1.5/(1+t)
    b.axvline(np.sqrt(29)/9,ls="--",c="#bbcbd3",lw=1.2)
    b.plot(g,base,c=TEAL,lw=2)
    b.set(xlim=(.4,1.01),ylim=(3.92,5.46),yticks=[4,4.5,5,np.sqrt(28)],yticklabels=["4","4.5","5","√28"],
          xlabel="Pair gain",ylabel="Exponential base")
    b.text(.61,4.13,"0.598",c=DARK,fontsize=7.6)
    b.set_title("B   All partners with noise",fontsize=8.6,pad=10)
    for ax in [a,b]:
        ax.tick_params(length=0,which="both")
        ax.grid(axis="y",color="#dbe4e9",lw=.65)
        ax.set_axisbelow(True)
    save(f,"graph_scaling")


def data_panel():
    R=read("graph_aer_trials")
    f,aa=plt.subplots(1,2,figsize=(6.45,2.69),sharey=True)
    f.subplots_adjust(left=.115,right=.975,top=.73,bottom=.14,wspace=.13)
    for a,chip in zip(aa,["sherbrooke","torino"]):
        for i,(name,label,c,marker) in enumerate([("single","Separate sites",RUST,"s"),
                                              ("fixed","Fixed pairs",BLUE,"o"),
                                              ("switch","Changing partners",TEAL,"^")]):
            rows=[x for x in R if x["profile"]=="snapshot" and x["chip"]==chip and
                  x["copies"]=="32768" and x["case"]=="spread" and x["plan"]==name]
            assert [x["placement"] for x in rows]==["low","middle","high"]
            y=np.array([float(x["pair_rate"]) for x in rows])
            # Wilson interval conditional on simulated thresholds.
            z=1.96; n=2000
            m=(y+z*z/(2*n))/(1+z*z/n)
            h=z*np.sqrt(y*(1-y)/n+z*z/(4*n*n))/(1+z*z/n)
            a.errorbar(np.arange(3)+(i-1)*.155,y,yerr=np.array([y-m+h,m+h-y]),fmt=marker,
                       color=c,ms=5,capsize=3,elinewidth=1.1,label=label)
        a.set_title(chip.capitalize(),fontsize=9)
        a.set(xticks=[0,1,2],xticklabels=["Low","Middle","High"],xlim=(-.45,2.45),
              ylim=(0,1.05),yticks=[0,.25,.5,.75,1])
        a.yaxis.set_major_formatter(PercentFormatter(xmax=1.,decimals=0))
        a.tick_params(length=0)
        a.grid(axis="y",lw=.6,color="#dbe4e9")
        a.set_axisbelow(True)
    aa[0].set_ylabel("Detection probability")
    f.legend(*aa[0].get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False,fontsize=8)
    save(f,"graph_aer")


if __name__=="__main__":
    choices()
    scaling()
    data_panel()
