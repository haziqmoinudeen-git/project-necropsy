"""Check regenerated derived tables against the curated calculation archive."""
import argparse
from pathlib import Path

import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
NAMES=[
    "atp-membership","atp-rotor-groups","ecological-scenarios","ecological-nutrient-budget","genome-quantile-calibration",
    "reciprocal-fasta-fingerprints","pathway-replay","harmonised-function-mappings","consensus-support",
    "joint-probability-bounds","gene-count-summary","gene-count-distributions","claim-evidence-matrix",
    "claim-census","architecture-robustness","ranked-reversals","topology-sensitivity",
    "acetogenesis-alternatives","genome-prediction-results","genome-cross-validation",
    "genome-order-bootstrap","genome-residual-diagnostics","genome-count-propagation",
    "genome-reference-bins","genome-regression-grid",
]


def compare(folder):
    for name in NAMES:
        old=pd.read_table(ROOT/"evidence"/f"{name}.tsv")
        new=pd.read_table(folder/f"{name}.tsv")
        pd.testing.assert_frame_equal(old,new,check_exact=False,rtol=1e-8,atol=1e-8)
    print(f"{len(NAMES)} reproduced tables agree")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    compare(p.parse_args().results)
