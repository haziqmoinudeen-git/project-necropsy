"""Test an alternative acetate-production reaction in the two KO reconstructions."""
import argparse
import json
from pathlib import Path

import pandas as pd

from probability import bounds, gate, leaves


def read_event(value):
    return tuple(map(read_event,value)) if isinstance(value,list) else value


def evaluate(supplement, joint):
    ko=pd.read_table(supplement).set_index("KEGG_ko")
    events=pd.read_table(joint).query('method=="focal"').set_index("architecture").event
    events={name:read_event(json.loads(events[name])) for name in ("Acetate_kinase","WLP_either","Rnf","Ech")}
    events["ADP_forming_ACD"]=("OR","K24012",("AND","K01905","K22224"))
    events["Either_acetate_reaction"]=gate("OR",[events["Acetate_kinase"],events["ADP_forming_ACD"]])
    events["WLP_plus_either_acetate"]=gate("AND",[events["WLP_either"],events["Either_acetate_reaction"]])
    events["WLP_plus_either_acetate_plus_Rnf_or_Ech"]=gate("AND",[
        events["WLP_plus_either_acetate"],gate("OR",[events["Rnf"],events["Ech"]])])
    rows=[]
    for c in ("constrained_median","ML_median"):
        pp=ko[c].dropna().to_dict()
        for id in ("ADP_forming_ACD","Either_acetate_reaction","WLP_plus_either_acetate",
                   "WLP_plus_either_acetate_plus_Rnf_or_Ech"):
            event=events[id]
            lo,hi,method,_,_=bounds(event,pp)
            rows.append(dict(architecture=id,method=c,lower=lo,upper=hi,calculation=method,
                             unknown=",".join(sorted(set(leaves(event))-pp.keys()))))
    return pd.DataFrame(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("supplement",type=Path)
    p.add_argument("joint",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    evaluate(a.supplement,a.joint).to_csv(a.output,sep="\t",index=False)
