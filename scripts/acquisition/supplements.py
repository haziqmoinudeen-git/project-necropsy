"""Acquire journal supplements into a caller-supplied location."""
import argparse
import hashlib
from pathlib import Path
import urllib.request

ROOT=Path(__file__).resolve().parents[2]
BASE=("https://static-content.springer.com/esm/art%3A10.1038%2Fs41559-024-02461-1/"
      "MediaObjects/41559_2024_2461_MOESM")


def get(folder):
    expected={}
    for line in (ROOT/"data/manifests/upstream.sha256").read_text().splitlines():
        digest, path=line.split("  ",1)
        expected[path]=digest
    folder.mkdir(parents=True,exist_ok=True)
    for n in (4,5,6):
        name=f"MOESM{n}.tsv"
        path=folder/name
        if not path.exists():
            with urllib.request.urlopen(f"{BASE}{n}_ESM.tsv",timeout=30) as response:
                content=response.read(5_000_001)
            if hashlib.sha256(content).hexdigest()!=expected[name]:
                raise ValueError(f"Input changed: {name}")
            path.write_bytes(content)
        if hashlib.sha256(path.read_bytes()).hexdigest()!=expected[name]:
            raise ValueError(f"Local checksum mismatch: {name}")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    get(p.parse_args().output)
