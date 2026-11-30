"""Rebuild the finite exclusion, both overlap tests, the prism test and controls."""
from collections import Counter
from hashlib import sha256
import json
import os
import subprocess
import sys
from time import perf_counter

from inputs import COMMIT, HERE, table
from deletions import join


def run(*args):
    subprocess.run(args,cwd=HERE,check=True)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled for this verifier.")
    start = perf_counter()
    scratch = HERE/".scratch"
    scratch.mkdir(exist_ok=True)
    python = [sys.executable,"-B","-u"]
    import flint
    print("Python",sys.version.split()[0],"python-flint",flint.__version__,"public commit",COMMIT,flush=True)
    run(*python,"pilot.py")
    run(*python,"run.py")
    second = scratch/"second.jsonl"
    run(*python,"run.py","--start","1000002003","--out",str(second))
    main_rows = [json.loads(s) for s in (HERE/"factors.jsonl").read_text().splitlines()]
    second_rows = [json.loads(s) for s in second.read_text().splitlines()]
    for a,b in zip(main_rows,second_rows,strict=True):
        assert a[2]!=b[2] and a[:2]+a[4:]==b[:2]+b[4:]
    assert len(main_rows)==3879
    print("Two prime ranges agree on every factor. Table SHA-256",
          sha256((HERE/"factors.jsonl").read_bytes()).hexdigest(),flush=True)
    run(*python,"audit.py")
    residual = table("E1_U.txt.gz")
    census = Counter(len(set(w)) for w in residual)
    assert census=={4:3,5:9,6:175}
    assert len(join(6))==11 and join(7)==[]
    print("Independent five-vertex join: 11 six-label controls and zero seven-label words with all deletions residual.",flush=True)
    (scratch/"U.txt").write_text("\n".join(residual)+"\n",encoding="ascii")
    binary = scratch/("deletions.exe" if os.name=="nt" else "deletions")
    run("g++","-std=c++14","-O3","deletions.cpp","-o",str(binary))
    out = scratch/"overlaps.txt"
    run(str(binary),str(scratch/"U.txt"),str(out))
    assert Counter(int(s.split()[0]) for s in out.read_text().splitlines())=={2:1582,3:75,4:30,5:2,6:1}
    run(*python,"prism.py")
    run(*python,"controls.py")
    print("PASS. Forced nested five-, six- and seven-point cores; finite six-point family and nine-edge cubic distance graph excluded.",
          "Elapsed",round(perf_counter()-start,1),"seconds.",flush=True)


if __name__=="__main__":
    main()
