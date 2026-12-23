"""Match deposited FASTA fingerprints across KO and COG archives."""
import argparse
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"acquisition"))
from retrieve import RangeReader


def fingerprints(mappings, cache=None):
    with zipfile.ZipFile(RangeReader(cache)) as archive:
        index={entry.filename: entry for entry in archive.infolist()}
    rows=[]
    for row in mappings[mappings.reciprocal & mappings.cog_Modal_KEGG_ko.notna()].itertuples():
        ko,cog=row.KEGG_ko,row.COG
        a=index.get(f"Supp_data/Gene_Fastas/Pure_sequences/{ko}.fasta")
        b=index.get(f"Supp_data/Gene_Fastas/COG_analysis/fasta/{cog}_duprem.fas")
        rows.append((ko,cog,a.file_size if a else None,b.file_size if b else None,
                     f"{a.CRC:08x}" if a else "",f"{b.CRC:08x}" if b else "",
                     bool(a and b and (a.file_size,a.CRC)==(b.file_size,b.CRC))))
    return pd.DataFrame(rows,columns=["ko","cog","ko_size_bytes","cog_size_bytes","ko_crc32","cog_crc32","same_fingerprint"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mappings",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--directory-cache",type=Path)
    a=p.parse_args()
    fingerprints(pd.read_table(a.mappings),a.directory_cache).to_csv(a.output,sep="\t",index=False)
