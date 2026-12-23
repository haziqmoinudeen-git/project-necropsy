"""Assemble audit architectures from explicitly supplied KEGG definitions."""
import argparse
import json
from pathlib import Path

import pandas as pd

from probability import gate, parse

ROOT=Path(__file__).resolve().parents[2]


def assemble(definitions, module_ids):
    expr=json.loads((ROOT/"data/derived/named-expressions.json").read_text())
    architectures={key:parse(definitions[key],definitions,(key,)) for key in module_ids if key in definitions}
    for key, text in expr.items():
        architectures[key]=gate("AND",text.split()) if text.startswith("COG") else parse(text,definitions)
    a=["ATP_core","H2_named","WLP_arch_carbonyl","Replication_named","Transcription_named",
       "Cas_effector_named","Lipid_named"]
    b=a+["WLP_either","Glycolysis_or_gluconeogenesis","N_assim","S_assim_named","AA_named","Sec_named"]
    c=b+["ATP_either","Acetate_kinase","Hyp_named"]
    architectures["Organism_A_named"]=gate("AND",[architectures[k] for k in a])
    architectures["Organism_B_explicit_reference"]=gate("AND",[architectures[k] for k in b])
    architectures["Organism_C_ecology_reference"]=gate("AND",[architectures[k] for k in c]+[
        gate("OR",[architectures["Rnf"],architectures["Ech"]])])
    architectures["Organism_permissive_core"]=gate("AND",[architectures[k] for k in (
        "WLP_either","H2_named","Replication_named","Transcription_named","Cas_effector_named")]+[
        gate("OR",[architectures["ATP_core"],gate("AND",["K02111","K02112","K02108","K02110"])])])
    return {k:{"tree":v} for k,v in architectures.items()}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("definitions",type=Path)
    p.add_argument("module_scores",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    definitions=pd.read_table(a.definitions).set_index("module").definition.dropna().to_dict()
    module_ids=pd.read_table(a.module_scores).module
    a.output.write_text(json.dumps(assemble(definitions,module_ids),indent=2)+"\n")
