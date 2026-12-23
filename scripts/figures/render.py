"""Render the original Project Necropsy scientific figures from released tables."""
from pathlib import Path
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
PAPER="#f6f3ed"
INK="#252931"
RED="#a43e50"
TEAL="#26786f"
GREY="#6a727c"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
    "axes.spines.right":False,"axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,
    "text.color":INK,"axes.facecolor":PAPER,"figure.facecolor":PAPER,"svg.fonttype":"none",
    "svg.hashsalt":"necropsy-v1","pdf.fonttype":42})
os.environ.setdefault("SOURCE_DATE_EPOCH","0")

def table(name):
    return pd.read_table(ROOT/"evidence"/f"{name}.tsv")

def figure(num,title,subtitle,wide=9,height=5):
    fig,ax=plt.subplots(figsize=(wide,height),layout="constrained")
    fig.suptitle(title,weight="bold",fontsize=17,x=.035,ha="left")
    ax.set_title(subtitle,loc="left",fontsize=10,color=GREY,pad=14)
    return fig,ax

def save(fig,num,name):
    for ext in ("svg","pdf","png"):
        fig.savefig(ROOT/"figures"/ext/f"{num:02d}-{name}.{ext}",dpi=320,facecolor=PAPER)
    plt.close(fig)

def range_plot(ax, selection, labels):
    for i,(key,label) in enumerate(labels.items()):
        for j,(method,color) in enumerate([("focal",TEAL),("ml",RED),("cog",GREY)]):
            if (key,method) not in selection.index:
                continue
            row=selection.loc[(key,method)]
            y=i+(j-1)*.22
            if method=="cog" and row.unknown:
                ax.text(.018,y,"unresolved mapping",fontsize=7,color=GREY,va="center")
                continue
            ax.plot([row.lower,row.upper],[y,y],color=color,lw=2.4,solid_capstyle="round",
                    label=dict(focal="Constrained KO",ml="ML KO",cog="Constrained COG")[method] if i==0 else None)
            ax.scatter([row.lower,row.upper],[y,y],s=14,color=color,zorder=3)
    ax.set(yticks=list(range(len(labels))),yticklabels=list(labels.values()),xlim=(-.018,1.03),
           xlabel="Conditional joint compatibility bounds")
    ax.invert_yaxis()
    ax.axvline(.75,c=GREY,alpha=.3,ls="--")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0],[0],color=color,lw=2,label=label) for color,label in
                       [(TEAL,"Constrained KO"),(RED,"ML KO"),(GREY,"Constrained COG")]],
              frameon=False,loc="lower right",fontsize=8)

m=table("harmonised-function-mappings").set_index("KEGG_ko")
j=table("joint-probability-bounds")
lookup=j.set_index(["architecture","method"])
robust=table("architecture-robustness").set_index("architecture")
named={"ATP_core":"Named V/A ATPase core","H2_named":"Named NiFe hydrogenase","GlyRS":"Glycyl-tRNA synthetase",
       "WLP_either":"Alternative WLP subsets","Cas_effector_named":"Named Cas effector components",
       "N_assim":"Assimilatory nitrate proxy","M00618":"Acetogen reference module"}
labels=["Published\ninterpretation","Constrained\nKO","ML\nKO","Constrained\nCOG","Three-way\ncomparison","Minimum\nsupported"]
fig,ax=figure(1,"The reconstruction that survives","Support for specified molecular events, with unresolved COG mappings retained",10,5.6)
from matplotlib.colors import ListedColormap
status=np.zeros((len(named),6),dtype=int)
published=[1,1,0,1,1,1,0]
marks={0:"Unresolved",1:"Described",2:"Limited",3:"Low ceiling",4:"Strong",5:"Sensitive"}
for i,key in enumerate(named):
    status[i,0]=published[i]
    row=robust.loc[key]
    for k,method in enumerate(["focal","ml","cog"],1):
        lo,hi=row[f"lower_{method}"],row[f"upper_{method}"]
        if key=="ATP_core" and method=="cog":
            status[i,k]=3
        elif method=="cog" and row.unknown_cog:
            status[i,k]=0
        else:
            status[i,k]=4 if lo>=.75 else 3 if hi<=.25 else 2
    status[i,4]=4 if row.three_lower_partial>=.75 else 5 if abs(row.upper_focal-row.upper_ml)>.25 else 0
    status[i,5]=4 if row.three_lower_partial>=.75 else 0
ax.imshow(status,cmap=ListedColormap(["#dedbd3","#c9bca5","#e7d6b4",RED,TEAL,"#704f77"]),vmin=0,vmax=5,aspect="auto")
ax.set(xticks=range(6),xticklabels=labels,yticks=range(len(named)),yticklabels=list(named.values()))
for (i,k),value in np.ndenumerate(status):
    ax.text(k,i,marks[value],ha="center",va="center",fontsize=8,color="white" if value>=3 else INK)
ax.tick_params(length=0)
save(fig,1,"reconstruction")

fig,ax=figure(2,"Three methods, three reconstructions","Joint bounds for specified biological events")
range_plot(ax,lookup,named)
save(fig,2,"three-methods")

fig,ax=figure(3,"Global agreement, local instability","7,465 paired KO families  •  Pearson r = 0.6720")
ax.scatter(m.focal,m.ml,s=7,c=GREY,alpha=.22,linewidths=0,rasterized=True)
ax.plot([0,1],[0,1],color=GREY,alpha=.3)
for key,xy in [("K02124",(-80,12)),("K01879",(-60,12)),("K02111",(5,-17)),("K02110",(8,8))]:
    row=m.loc[key]; ax.scatter(row.focal,row.ml,c=RED,s=27,zorder=3)
    ax.annotate(key,(row.focal,row.ml),xytext=xy,textcoords="offset points",color=RED,fontsize=8)
ax.set(xlabel="Constrained KO margin",ylabel="Maximum-likelihood KO margin",xlim=(-.02,1.02),ylim=(-.02,1.02))
save(fig,3,"global-local")

fig,ax=figure(4,"Consensus attrition","Focal KO families meeting the 1% sampling threshold in both domains",9,5.4)
c=table("consensus-support").query('cohort=="both_domains"')
for col,color,label in [("n_focal_ml",TEAL,"Both KO topologies"),("n_focal_cog",GREY,"Focal KO and COG"),
                         ("n_three",RED,"All three, inclusive")]:
    ax.plot(c.threshold,c[col]/c.n_focal_strong*100,marker="o",color=color,label=label)
    for x,y,a,b in zip(c.threshold,c[col]/c.n_focal_strong*100,c[col],c.n_focal_strong):
        ax.annotate(f"{a}/{b}",(x,y),xytext=(7,-9 if col=="n_three" else 5),textcoords="offset points",color=color,fontsize=8)
ax.set(xlabel="Marginal probability threshold",ylabel="Focal strong repertoire retained (%)",ylim=(0,98),xlim=(.48,1.03))
ax.legend(frameon=False,loc="upper right")
save(fig,4,"consensus-attrition")

fig,ax=figure(5,"The named ATP synthase core","V/A-type components A, B, I and K  •  conditional COG rotor ceiling")
map_atp={"K02117":"A • K02117","K02118":"B • K02118","K02123":"I • K02123","K02124":"K • K02124"}
p=m.loc[list(map_atp),["focal","ml","cog"]].copy()
p.loc["K02124","cog"]=lookup.loc[("COG_ATP_core","cog_analog"),"upper"]
for i,(method,color) in enumerate([("focal",TEAL),("ml",RED),("cog",GREY)]):
    vals=p[method]
    ax.bar(np.arange(4)+(i-1)*.23,vals,width=.21,color=color,label=["Constrained KO","ML KO","COG (K ceiling)"][i])
    for k,v in enumerate(vals):
        ax.text(k+(i-1)*.23,v+.017,f"{v:.2f}",ha="center",fontsize=7)
ax.set(xticks=range(4),xticklabels=list(map_atp.values()),ylim=(0,1.16),ylabel="Deposited margin or indicated ceiling")
ax.legend(loc="upper center",ncol=3,frameon=False,fontsize=8)
save(fig,5,"atp-core")

fig,ax=figure(6,"Acetogenesis dependencies","Necessary subsets and reference architectures  •  upper bounds")
sel={"WLP_arch_carbonyl":"Carbonyl assembly","WLP_arch_methyl":"Archaeal methyl branch",
     "WLP_either":"Either WLP subset","Acetate_kinase":"Acetate kinase route",
     "Rnf":"Rnf architecture","Ech":"Ech architecture","M00618":"Acetogen reference"}
for k,(method,color) in enumerate([("focal",TEAL),("ml",RED)]):
    values=[lookup.loc[(i,method),"upper"] for i in sel]
    ax.barh(np.arange(len(sel))+(k-.5)*.3,values,height=.28,color=color,label=["Constrained KO","ML KO"][k])
ax.set(yticks=range(len(sel)),yticklabels=list(sel.values()),xlim=(0,1),xlabel="Upper compatibility bound")
ax.invert_yaxis()
ax.legend(frameon=False)
save(fig,6,"acetogenesis")

replay=table("pathway-replay").query("all_four_match")
mod=replay.merge(j.query('method=="focal"'),left_on="module",right_on="architecture")
fig,ax=figure(7,"Pathway completeness and joint support","155 reference modules with four matching historical outputs")
ax.scatter(mod["published_possible_anivo.csv"],mod.upper,c=TEAL,alpha=.62,s=23,linewidths=0)
for id,offset in [("M00618",(-35,13)),("M00422",(6,-10)),("M00009",(5,7))]:
    row=mod[mod.module==id].iloc[0]; ax.annotate(id,(row["published_possible_anivo.csv"],row.upper),
    xytext=offset,textcoords="offset points",fontsize=8,color=RED)
ax.set(xlabel="Historical loose-threshold pathwise completeness",ylabel="Focal upper joint compatibility",xlim=(-.02,1.12),ylim=(-.02,1.04))
save(fig,7,"completeness")

fig,ax=figure(8,"Physiological support landscape","Matched reference modules and explicit functional claim proxies",9,5.3)
claim=table("claim-evidence-matrix")
claim=claim[claim["class"].eq("B") & claim.lower_focal.notna()].sort_values("upper_focal")
for data,name,color in [(mod.sort_values("upper"),"155 matched modules",TEAL),
                        (claim,"9 of 13 functional proxies",RED)]:
    lo=data["lower"] if color==TEAL else data.lower_focal
    hi=data["upper"] if color==TEAL else data.upper_focal
    rank=np.arange(1,len(data)+1)/len(data)
    ax.plot(rank,hi,color=color,label=name,marker="." if color==RED else None)
    ax.fill_between(rank,lo,hi,color=color,alpha=.13)
ax.set(xlabel="Rank fraction within each cohort, ordered by upper bound",ylabel="Focal joint compatibility",ylim=(-.02,1.04))
ax.legend(frameon=False)
save(fig,8,"support-landscape")

fig,ax=figure(9,"The genome lower-bound audit","Historical LOESS mean and individual empirical reference at the focal KO count")
grid=table("genome-regression-grid").query('target=="base_pairs"').dropna()
bins=table("genome-reference-bins").query('target=="base_pairs"').dropna()
cv=table("genome-cross-validation").query('target=="base_pairs" and block=="stratified_random" and model=="loess" and half_width==150').iloc[0]
ax.vlines(bins.x,bins.lo,bins.hi,alpha=.28,color=GREY,lw=3,label="Modern bins, 10th–90th percentiles")
ax.scatter(bins.x,bins["median"],color=GREY,alpha=.65,s=13)
ax.plot(grid.x,grid.fit,c=INK,label="LOESS fitted mean")
ax.fill_between(grid.x,grid.mean_lo,grid.mean_hi,color=TEAL,alpha=.30,label="95% fitted-mean interval")
ax.vlines(1298.25,cv.reference_lo,cv.reference_hi,color=RED,lw=3,label="Local residual-based reference")
ax.scatter([1298.25],[2.74567540984153],color=RED,zorder=5,s=26)
ax.axhline(2.49,color=RED,ls=":",alpha=.6)
ax.set(xlim=(600,2240),ylim=(.4,7.3),xlabel="KO count",ylabel="Genome size (Mb)")
ax.legend(frameon=False,fontsize=8,loc="upper left")
save(fig,9,"genome-prediction")

fig,ax=figure(10,"Genome estimates change with reconstruction","Historical KO and COG regressions, evaluated at specified count inputs")
g=table("genome-prediction-results")
for i,(case,x,label,color) in enumerate([("published",1298.25,"Constrained KO, historical",TEAL),
        ("ml_ko",2028.9392258357,"Maximum-likelihood KO",RED),("published_cog",790.37,"Constrained COG, historical",GREY)]):
    row=g[g.case.eq(case)&g.target.eq("base_pairs")&np.isclose(g.x,x)].iloc[0]
    ax.errorbar(row.fit,i,xerr=[[row.fit-row.mean_lo],[row.mean_hi-row.fit]],fmt="o",color=color,capsize=4)
    ax.text(row.mean_hi+.1,i,f"{row.fit:.2f} Mb",va="center",color=color)
ax.set(yticks=range(3),yticklabels=["Constrained KO, historical","Maximum-likelihood KO","Constrained COG, historical"],
       xlim=(0,5.6),ylim=(-.6,2.6),xlabel="Genome size, fitted mean and conditional mean interval (Mb)")
ax.invert_yaxis()
save(fig,10,"genome-sensitivity")

fig,ax=figure(11,"Ecological dependencies","Reductant budget under contemporary input anchors  •  stoichiometric scenario")
eco=table("ecological-scenarios").query('site=="combined" and external_multiplier==1')
ax.plot(eco.recycled_fraction,eco.gross_acetate_carbon_ceiling/1e12,"o-",color=TEAL,label="Gross acetate-carbon ceiling")
ax.plot(eco.recycled_fraction,eco.net_reductant_retention_ceiling_as_acetate_carbon/1e12,"o-",color=RED,label="External reductant retention ceiling")
ax.set(xlabel="Assumed effective recycling fraction",ylabel="Acetate carbon equivalents (10¹² mol C yr⁻¹)")
ax.legend(frameon=False)
save(fig,11,"ecological-dependencies")

fig,ax=figure(12,"Scope of necessary repair","Four independent evidential routes through the reconstruction",10,5.4)
ax.axis("off")
for k,(a,b,c) in enumerate([
    ("Modern genome calibration","Fitted mean + individual residuals","Reassess genome minimum"),
    ("Alternative family assignments","Topology and membership sensitivity","Reassess molecular repertoire"),
    ("Marginal family probabilities","Joint architecture compatibility","Reassess functional interpretation"),
    ("Environmental and partner fluxes","Physiological feasibility + redox","Reassess LUCA-attributed flux"),
]):
    y=.88-k*.23
    for idx,txt in enumerate([a,b,c]):
        x=.16+idx*.34
        ax.text(x,y,txt,transform=ax.transAxes,ha="center",va="center",fontsize=9,
                bbox={"facecolor": ["#dedbd3","#d3e4dd","#ead7d9"][idx],"edgecolor":"none","pad":7})
        if idx<2:
            ax.annotate("",xy=(x+.22,y),xytext=(x+.145,y),xycoords=ax.transAxes,
                        arrowprops={"arrowstyle":"->","color":GREY})
save(fig,12,"repair-scope")
