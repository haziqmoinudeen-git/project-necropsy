"""Compare deposited ATPase memberships by protein identifier and sequence."""
import argparse
from pathlib import Path

import pandas as pd

PAIRS = [("K02117","COG1155"), ("K02118","COG1156"), ("K02123","COG1269"),
         ("K02124","COG0636"), ("K02110","COG0636")]


def fasta(path):
    name = None
    sequences = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in sequences:
                raise ValueError(f"Duplicate identifier in {path.name}")
            sequences[name] = ""
        elif name is not None:
            sequences[name] += line.strip().upper()
    return sequences


def compare(inputs):
    lookup = pd.read_table(inputs/"ArcBacEuk_names.csv").set_index("BinID").Taxonomy
    rows = []
    for ko,cog in PAIRS:
        a,b = fasta(inputs/f"{ko}.fasta"),fasta(inputs/f"{cog}_duprem.fas")
        shared = a.keys() & b.keys()
        domain_a = [lookup.get(s.split("-")[0],"unknown").split("_")[0] for s in a]
        domain_b = [lookup.get(s.split("-")[0],"unknown").split("_")[0] for s in b]
        rows.append(dict(ko=ko,cog=cog,ko_size=len(a),cog_size=len(b),
                         shared_ids=len(shared),shared_identical_sequence=sum(a[s]==b[s] for s in shared),
                         membership_jaccard=len(shared)/len(a.keys() | b.keys()),
                         ko_archaea=domain_a.count("Archaea"),ko_bacteria=domain_a.count("Bacteria"),
                         cog_archaea=domain_b.count("Archaea"),cog_bacteria=domain_b.count("Bacteria"),
                         ko_unknown_domain=domain_a.count("unknown"),cog_unknown_domain=domain_b.count("unknown")))
    return pd.DataFrame(rows)


def rotor_groups(inputs):
    focal=fasta(inputs/"COG0636_duprem.fas")
    known=set()
    rows=[]
    for ko in ("K02124","K02110","K02155","K03661"):
        seq=fasta(inputs/f"{ko}.fasta")
        common=seq.keys()&focal.keys()
        rows.append((ko,len(seq),len(common),len(known&common),
                     sum(seq[key]==focal[key] for key in common)))
        known.update(common)
    rows.append(("COG0636 outside these KO memberships",
                 len(focal)-len(known),len(focal)-len(known),0,len(focal)-len(known)))
    return pd.DataFrame(rows,columns=["family","members","in_COG0636",
                                      "shared_with_earlier_rows","matching_sequence"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    compare(args.inputs).to_csv(args.output,sep="\t",index=False)
    rotor_groups(args.inputs).to_csv(args.output.with_name("atp-rotor-groups.tsv"),sep="\t",index=False)
