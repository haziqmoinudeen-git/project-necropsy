"""Independent table arithmetic and state-space LP checks."""
import argparse
import hashlib
import itertools
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog

ROOT=Path(__file__).resolve().parents[2]
E=ROOT/"evidence"
TOL=1e-8


def states_bounds(tree, margins):
    def atoms(node):
        return {node} if isinstance(node,str) else set.union(*(atoms(c) for c in node[1:]))
    def truth(node, state):
        if isinstance(node,str):
            return state[node]
        return (all if node[0]=="AND" else any)(truth(c,state) for c in node[1:])
    names=sorted(atoms(tree))
    points=np.array(list(itertools.product((0,1),repeat=len(names))))
    event=np.array([truth(tree,dict(zip(names,p))) for p in points],dtype=float)
    matrix=np.vstack([np.ones(len(points)), *[points[:,k] for k,n in enumerate(names) if n in margins]])
    rhs=[1,*[margins[n] for n in names if n in margins]]
    lo=linprog(event,A_eq=matrix,b_eq=rhs,bounds=(0,None),method="highs")
    hi=linprog(-event,A_eq=matrix,b_eq=rhs,bounds=(0,None),method="highs")
    assert lo.success and hi.success
    return lo.fun,-hi.fun


def run(raw=None):
    rows=[]
    def check(id, measured, expected, tolerance=TOL):
        assert abs(measured-expected)<=tolerance, (id,measured,expected)
        rows.append((id,measured,expected,tolerance,"PASS"))
    def read(name):
        return pd.read_table(E/f"{name}.tsv")
    m=read("harmonised-function-mappings").set_index("KEGG_ko")
    s=read("consensus-support")
    pairs=list(zip(m.dropna(subset=["focal","ml"]).focal,m.dropna(subset=["focal","ml"]).ml))
    check("pearson",np.corrcoef(np.asarray(pairs).T)[0,1],.6720275432811288)
    check("paired_genes",len(pairs),7465,0)
    domain=m[m.both_domains]
    for t in (.5,.75,.9,.95):
        focal={k for k,p in domain.focal.items() if p>=t}
        ml={k for k,p in domain.ml.items() if p>=t}
        cog={k for k,p in domain.cog.items() if p>=t}
        c=s[(s.cohort=="both_domains") & (s.threshold==t)].iloc[0]
        for label,value in [("n_focal_strong",len(focal)),("n_focal_ml",len(focal&ml)),
                            ("n_focal_cog",len(focal&cog)),("n_three",len(focal&ml&cog))]:
            check(f"domain:{t}:{label}",value,c[label],0)
    check("stringent_union",sum(domain.focal.ge(.75)|domain.ml.ge(.75)),838,0)
    j=read("joint-probability-bounds")
    pp={"focal":m.focal.dropna().to_dict(),"ml":m.ml.dropna().to_dict(),
        "cog":m.dropna(subset=["cog"]).set_index("COG").cog.to_dict()}
    for row in j.itertuples():
        if row.method not in pp or not isinstance(row.event,str):
            continue
        tree=json.loads(row.event)
        # The LP has one column per binary state and no certificate constraints.
        tokens=set(re.findall(r'"([^"]+)"',row.event))-{"AND","OR"}
        if len(tokens)>10:
            continue
        lo,hi=states_bounds(tree,pp[row.method])
        check(f"stateLP:{row.architecture}:{row.method}:lower",lo,row.lower)
        check(f"stateLP:{row.architecture}:{row.method}:upper",hi,row.upper)
    for tree, margins, want in [
        (["AND","a","b"],{"a":1.,"b":1.},(1,1)),
        (["AND","a","b"],{"a":0.,"b":1.},(0,0)),
        (["OR","a","b"],{"a":.5,"b":.5},(.5,1)),
        (["AND","a","b"],{"a":.5,"b":.5},(0,.5)),
        (["OR",["AND","a","b"],["AND","b","c"]],{"a":.7,"b":.5},(.2,.5)),
    ]:
        lo,hi=states_bounds(tree,margins)
        check(f"synthetic:{len(rows)}:lower",lo,want[0])
        check(f"synthetic:{len(rows)}:upper",hi,want[1])
    membership=read("atp-membership").set_index("ko")
    check("K02124_Fasta_subset",membership.loc["K02124","shared_identical_sequence"],356,0)
    check("ATP_rotor_COG_member_count",membership.loc["K02124","cog_size"],664,0)
    check("ATP_COG_analog_ceiling",j.query('architecture=="COG_ATP_core"').upper.iloc[0],.013409400369114)
    arch=j.set_index(["architecture","method"])
    for ident,expected in {"M00618":(.0150438268705636,.0155669248744075),
                           "WLP_either":(.10096111641135741,.5202471193871182)}.items():
        for method,value in zip(("focal","ml"),expected):
            check(f"{ident}:{method}:upper",arch.loc[(ident,method),"upper"],value)
    cv=read("genome-cross-validation")
    for outcome,rmse,reference,below in [("base_pairs",.60813767053559,(1.77277882100614,4.37096473564076),57),
             ("proteins",563.265900913582,(1802.99018827061,4063.49996573942),60)]:
        row=cv.query('target==@outcome and block=="stratified_random" and model=="loess" and half_width==150').iloc[0]
        for field,expected in zip(("n","mean_ci_coverage","observed_below","rmse","reference_lo","reference_hi"),
                                  (129,17/129,below,rmse,*reference)):
            check(f"{outcome}:{field}",row[field],expected)
    predictions=read("genome-prediction-results")
    for case,x,want in [("published",1298.25,2.74567540984153),
                        ("published_cog",790.37,1.5637086984735),
                        ("ml_ko",2028.9392258357,4.7479419305624)]:
        p=predictions[(predictions.target=="base_pairs") & (predictions.case==case)]
        check(case,float(p.loc[np.isclose(p.x,x),"fit"].iloc[0]),want)
    claims=read("claim-evidence-matrix")
    functional=claims[claims["class"].eq("B")]
    check("published_explicit_function_groups",len(functional),13,0)
    check("operational_explicit_proxies",functional.lower_focal.count(),9,0)
    check("both_KO_strong_explicit_proxies",sum(functional.lower_focal.ge(.75)&functional.lower_ml.ge(.75)),3,0)
    check("complete_three_explicit_proxies",sum(functional.three_complete.eq(True)),2,0)
    check("strong_three_explicit_proxies",sum(functional.three_lower_complete.ge(.75)),1,0)
    alt=read("acetogenesis-alternatives")
    for method,ko in [("constrained_median","focal"),("ML_median","ml")]:
        available=m[ko].dropna().to_dict()
        tree=["OR","K24012",["AND","K01905","K22224"]]
        lo,hi=states_bounds(tree,available)
        selected=alt.query('method==@method and architecture=="ADP_forming_ACD"').iloc[0]
        check(f"ADP-forming acetate:{ko}:lower",lo,selected.lower)
        check(f"ADP-forming acetate:{ko}:upper",hi,selected.upper)
    count=read("gene-count-summary")
    p=m.focal.dropna().sort_values(ascending=False).to_numpy()
    mean=math.fsum(p)
    upper=math.fsum((2*np.arange(p.size)+1)*p)-mean**2
    check("min_variance",count.query('method=="focal" and dependence=="balanced"').variance.iloc[0],(mean%1)*(1-mean%1))
    check("max_variance",count.query('method=="focal" and dependence=="comonotone"').variance.iloc[0],upper)
    replay=read("pathway-replay")
    matches=np.ones(len(replay),dtype=bool)
    for c in [c for c in replay if c.startswith("published_")]:
        matches &= np.isclose(replay[c], replay[c.replace("published_","replay_")],rtol=0,atol=1e-10)
    check("historical_pathway_score_matches",sum(matches),155,0)
    for threshold,n in zip((.01,.05,.1,.25,.5),(53,87,107,120,134)):
        selected=j[(j.method=="focal") & j.architecture.isin(replay.module[matches])]
        check(f"module_ceiling:{threshold}",sum(selected.upper.le(threshold)),n,0)
    eco=read("ecological-scenarios")
    for r in eco.itertuples():
        check(f"eco_redox:{r.Index}",r.external_h2_mol_yr,r.gross_h2_throughput*(1-r.recycled_fraction),.01)
        check(f"eco_carbon:{r.Index}",r.gross_acetate_carbon_ceiling*2,r.gross_h2_throughput,.01)
    if raw:
        published=pd.read_table(raw/"MOESM4.tsv").set_index("KEGG_ko")
        check("source_focal_probabilities_max_difference",
              np.max(abs(m.focal-published.constrained_median)),0)
        check("source_ml_probabilities_max_difference",np.max(abs(m.ml-published.ML_median)),0)
        for row in membership.itertuples():
            ko_file=(raw/f"{row.Index}.fasta")
            cog_file=(raw/f"{row.cog}_duprem.fas")
            if not ko_file.exists() or not cog_file.exists():
                continue
            def headers(path):
                return set(re.findall(r'^>(\S+)',path.read_text(),re.M))
            ko_ids,cog_ids=headers(ko_file),headers(cog_file)
            check(f"{row.Index}:independent_header_intersection",len(ko_ids&cog_ids),row.shared_ids,0)
        d=pd.read_csv(raw/"merged_data_genomes_kos_bp.csv")
        check("raw_reference_count",len(d),700,0)
        dx=d.KOs_per_genome.to_numpy()-1298.25
        radius=np.sort(np.abs(dx))[int(.75*len(dx))-1]
        w=np.maximum(0,1-(np.abs(dx)/radius)**3)**3
        basis=np.column_stack([np.ones(len(dx)),dx,dx**2])
        for name,y,expected,tol in [("genome",d.base_pairs/1e6,2.74567540984153,.005),
                                     ("proteins",d.proteins,2657.11780854055,5)]:
            fitted=np.linalg.lstsq(basis*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0][0]
            check(f"direct_quadratic:{name}",fitted,expected,tol)
        check("raw_local_genomes_below_2.49",sum((abs(dx)<=150)&d.base_pairs.lt(2490000)),57,0)
    return pd.DataFrame(rows,columns=["check","computed","comparison","absolute_tolerance","status"])


def checksums():
    for line in (ROOT/"MANIFEST.sha256").read_text().splitlines():
        expected,path=line.split("  ",1)
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,path


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--raw",type=Path)
    a.add_argument("--record",type=Path)
    a.add_argument("--checksums",action="store_true")
    args=a.parse_args()
    report=run(args.raw)
    if args.checksums:
        checksums()
    if args.record:
        report.to_csv(args.record,sep="\t",index=False)
    print(f"{len(report)} numerical comparisons passed")
