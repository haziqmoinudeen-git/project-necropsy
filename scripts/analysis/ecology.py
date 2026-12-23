"""Recompute redox and nutrient ceilings for explicitly conditional scenarios."""
import argparse
from pathlib import Path

import pandas as pd

# Values quoted or rounded in Moody et al., Earth system context.
VOLCANIC_H2 = 1e12
SERPENTINIZATION_H2 = .4e12
LIGHTNING_N = 3e9
HCN_N = 3e12
CN = 7.0
BURIAL_C = 1e12


def scenarios():
    rows = []
    # 4 H2 + 2 CO2 -> acetic acid + 2 H2O, so 2 H2 per acetate carbon.
    # All external H2 assumed accessible. No escape, competition or maintenance.
    for site, source in [("surface",VOLCANIC_H2),("deep",SERPENTINIZATION_H2),
                         ("combined",VOLCANIC_H2+SERPENTINIZATION_H2)]:
        for multiplier in (0.5,1,3):
            for recycling in (0,.5,.8,.9,.95):
                influx = source*multiplier
                gross = influx/(1-recycling)
                rows.append((site,multiplier,recycling,influx,gross,gross/2,influx/2))
    return pd.DataFrame(rows,columns=["site","external_multiplier","recycled_fraction",
          "external_h2_mol_yr","gross_h2_throughput","gross_acetate_carbon_ceiling",
          "net_reductant_retention_ceiling_as_acetate_carbon"])


def nitrogen():
    return pd.DataFrame([
        ("N required at example burial","mol N/yr",BURIAL_C/CN,"balance at published C:N"),
        ("Lightning fraction of demand","fraction",LIGHTNING_N/(BURIAL_C/CN),"full capture and assimilation"),
        ("HCN fraction of demand","fraction",HCN_N/(BURIAL_C/CN),"full deposition and assimilation"),
        ("HCN capture required","fraction",BURIAL_C/CN/HCN_N,"no other N source"),
        ("Lightning-only supported C burial","mol C/yr",LIGHTNING_N*CN,"full capture and assimilation"),
        ("Recycling for tenfold gross H2","fraction",1-1/10,"constant linear recycling fraction"),
    ],columns=["quantity","unit","value","assumption"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    scenarios().to_csv(args.output/"ecological-scenarios.tsv",sep="\t",index=False)
    nitrogen().to_csv(args.output/"ecological-nutrient-budget.tsv",sep="\t",index=False)
