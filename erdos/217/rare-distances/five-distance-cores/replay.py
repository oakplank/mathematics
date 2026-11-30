"""Rebuild the seven-point classification and rerun all three-point extensions."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from audit import compare_tables, geometry_controls, sources
from relations import HERE
import flint


def keys(path):
    return [int(x) for x in path.read_text().split()]


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--skip-public",action="store_true",help="run the self-contained proof without the public-data comparison")
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    print("Python",sys.version.split()[0],"python-flint",flint.__version__,flush=True)
    compiler=shutil.which("g++")
    if not compiler:
        raise RuntimeError("GNU C++ is required")
    subprocess.run([compiler,"--version"],check=True)
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix="crescent-seven-") as td:
        work=Path(td)
        exe=work/("patterns.exe" if sys.platform=="win32" else "patterns")
        def run(*argv):
            subprocess.run(list(map(str,argv)),cwd=HERE,check=True,timeout=300)
        def python(name,*argv):
            run(sys.executable,"-B","-u",name,*argv)
        run(compiler,"-O2","-std=c++14",HERE/"patterns.cpp","-o",exe)
        compare=[]
        published=None
        if not args.skip_public:
            local,*published=sources()
            reference=work/"public-local.txt"
            reference.write_text(local,encoding="ascii")
            compare=["--compare",reference]
        raw=work/"six-cubic.txt"
        six=work/"six-kept.txt"
        seven=work/"seven-kept.txt"
        run(exe,5,6,raw,*compare)
        python("relations.py",6,raw,six)
        run(exe,5,7,work/"seven-cubic.txt",six)
        python("relations.py",7,work/"seven-cubic.txt",seven)
        assert len(keys(raw))==64257 and len(keys(six))==294
        assert keys(seven)==keys(HERE/"core-patterns.txt")
        if published is not None:
            compare_tables(keys(six),keys(seven),published)
        python("extend.py",seven)
        for family in (0,1):
            python("families.py",family)
        geometry_controls()
    print(f"PASS. Complete classification and extensions. Elapsed {time.monotonic()-start:.1f} seconds.",flush=True)


if __name__=="__main__":
    main()
