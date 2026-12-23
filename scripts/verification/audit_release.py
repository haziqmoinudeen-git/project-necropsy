"""Check local links, release paths, figures and tracked content."""
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote

ROOT=Path(__file__).resolve().parents[2]
CREDENTIALS=re.compile(rb"(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{30,}|"
                       rb"-----BEGIN (?:OPENSSH|RSA|DSA|EC) PRIVATE KEY-----|"
                       rb"https://[^/\s:@]+:[^/\s@]+@)")
PRIVATE=re.compile(rb"(?:/home/[a-zA-Z0-9_-]+/|/Users/[a-zA-Z0-9_-]+/|"
                   rb"MOODY_ET_AL_RETRACTION_STRESS_TEST/private|/scratch/scratch/)")
LINKS=re.compile(r"\]\(([^\s)]+)\)|(?:src|srcset)=\"([^\"]+)\"")
BANNED={"node_modules","__pycache__",".venv","private","scratch",".env",".ssh"}


def audit():
    listing=subprocess.check_output(["git","ls-files","-z"],cwd=ROOT).decode().split("\0")
    names={n for n in listing if n}
    assert names
    for name in sorted(names):
        p=ROOT/name
        assert not p.is_symlink() and not (BANNED&set(p.parts)),name
        assert p.is_file(),name
        data=p.read_bytes()
        if name != "scripts/verification/audit_release.py":
            assert not CREDENTIALS.search(data),name
            assert not PRIVATE.search(data),name
        if p.suffix==".md":
            for m in LINKS.finditer(data.decode()):
                target=(m.group(1) or m.group(2)).split("#",1)[0]
                if target and "://" not in target and not target.startswith("mailto:"):
                    assert (p.parent/unquote(target)).exists(),(name,target)
    for ext in ("svg","pdf","png"):
        images=list((ROOT/"figures"/ext).glob(f"*.{ext}"))
        assert len(images)==12,(ext,len(images))
        assert all(p.stat().st_size>1000 for p in images)
    history=subprocess.run(["git","rev-list","--all"],cwd=ROOT,check=True,capture_output=True,text=True).stdout.splitlines()
    for sha in history:
        for oid in subprocess.check_output(["git","ls-tree","-r",sha],cwd=ROOT).splitlines():
            entry,path=oid.split(b"\t",1)
            if path==b"scripts/verification/audit_release.py":
                continue
            data=subprocess.check_output(["git","cat-file","blob",entry.split()[2].decode()],cwd=ROOT)
            assert not (CREDENTIALS.search(data) or PRIVATE.search(data)),(sha,path)
    print(f"{len(names)} tracked paths, {len(history)} commits and 36 figure artifacts checked")


if __name__=="__main__":
    audit()
