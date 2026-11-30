"""Rebuild the seven-point six-distance cover and verify every ten-point extension."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from overlap import COMMIT, HERE, encoded, orbit, residual_join, table
from checks import chord_check, family_audit, palasti
import curves
import rigid
from relations import decode
import flint


def read_keys(path):
    return list(map(int,path.read_text().split()))


def main():
    if not __debug__:
        raise RuntimeError("enable Python assertions")
    start = time.monotonic()
    print("Python",sys.version.split()[0],"python-flint",flint.__version__,"Surya commit",COMMIT,flush=True)
    compiler = shutil.which("g++")
    if not compiler:
        raise RuntimeError("g++ is required")
    print(subprocess.check_output([compiler,"--version"],text=True).splitlines()[0],flush=True)
    residual = residual_join()
    assert residual == read_keys(HERE/"residual.txt") and len(residual)==11
    print("Python five-vertex residual join:",len(residual),flush=True)
    with tempfile.TemporaryDirectory(prefix="crescent-six-") as name:
        tmp = Path(name)
        exe = tmp/("stars.exe" if sys.platform=="win32" else "stars")
        subprocess.run([compiler,"-O3","-std=c++14",str(HERE/"stars.cpp"),"-o",str(exe)],check=True)
        u,finite = table("E1_U.txt.gz"),table("E1_F.txt.gz")
        assert (len(u),len(finite))==(187,4450)
        def run(rows,name,direct):
            src,dst = tmp/(name+"-source"),tmp/(name+"-keys")
            src.write_text("\n".join(rows)+"\n",encoding="ascii")
            subprocess.run([str(exe),str(src),str(dst)]+(["--direct"] if direct else []),check=True)
            return read_keys(dst)
        residual_cpp = set(run(u,"residual-direct",True))
        assert {encoded(min(orbit(decode(k,7)))) for k in residual_cpp} == set(residual)
        keys = run(u+finite,"complete-overlap",False)
        direct = run(u+finite,"complete-direct",True)
        assert keys == direct and len(keys)==312 and residual_cpp<=set(keys)
        digest = hashlib.sha256("".join(f"{key}\n" for key in keys).encode("ascii")).hexdigest()
        print("Identical seven-point covers, SHA-256",digest,flush=True)
        cert = []
        dims,stats = rigid.solve(keys,residual_cpp,chord_check,cert)
        assert dict(dims)=={0:163,1:12,2:114,3:8,4:4,7:11}
        assert (stats["realizable isolated patterns"],stats["real normalized tuples"],
                stats["isolated similarity classes"])==(98,161,154)
        saved = [json.loads(line) for line in (HERE/"isolated.jsonl").read_text().splitlines()]
        assert cert==saved
        print("Compared all 98 fixed-field searches against the independent two-circle calculation.",flush=True)
    totals = [curves.solve(i,family_audit) for i in range(11)]
    print("Conic totals across rows:",*[sum(col) for col in zip(*totals)],flush=True)
    palasti()
    print(f"PASS. No seven-point six-distance core extends to a ten-point crescent. Elapsed {time.monotonic()-start:.1f} seconds.",flush=True)


if __name__ == "__main__":
    main()
