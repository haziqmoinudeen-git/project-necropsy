"""Check user-provided or academically retrievable KEGG definitions by fingerprint."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import time

import pandas as pd

ROOT=Path(__file__).resolve().parents[2]


def definition(record):
    for line in record.splitlines():
        key=line[:12].strip()
        if key=="DEFINITION":
            result=line[12:].strip()
        elif key and "result" in locals():
            return result
        elif "result" in locals():
            result+=" "+line[12:].strip()
    raise ValueError("KEGG record has no complete definition block")


def acquire(output):
    fingerprint=pd.read_table(ROOT/"data/manifests/kegg-definition-fingerprints.tsv")
    rows=[]
    for row in fingerprint.itertuples():
        got=subprocess.run(["curl","--fail","--silent","--show-error","--max-time","15",
                             f"https://rest.kegg.jp/get/{row.module}"],check=True,capture_output=True,text=True)
        text=definition(got.stdout)
        digest=hashlib.sha256(text.encode()).hexdigest()
        if digest!=row.definition_sha256:
            raise ValueError(f"{row.module} current definition differs from the audited snapshot")
        rows.append((row.module,text))
        time.sleep(.4)
    pd.DataFrame(rows,columns=["module","definition"]).to_csv(output,sep="\t",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--academic",action="store_true",required=True)
    acquire(p.parse_args().output)
