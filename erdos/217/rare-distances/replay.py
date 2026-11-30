"""Rebuild the geometric inputs and the graph count for the six rare edges."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
STAGES = ("five-distance-cores", "six-distance-cores", "finite-six-point-cores", "eight-point-extensions")


def run_python(folder, name, *args):
    subprocess.run([sys.executable, "-B", "-u", name, *args], cwd=folder, check=True)


def rebuild_marked():
    folder = HERE / "eight-point-patterns"
    # Fetch and authenticate the pinned table even when running just the last stage.
    run_python(HERE / "five-distance-cores", "-c", "from audit import sources; sources()")
    data = (HERE / "five-distance-cores/.scratch/E1_U.txt.gz").read_bytes()
    if hashlib.sha256(data).hexdigest() != "cbd6781f94f2e2f9de47202ee7b60965e7c5f69e977789accee356f376e4214a":
        raise ValueError("Incorrect six-point input")
    words = [line.split()[0] for line in gzip.decompress(data).decode("ascii").splitlines()]
    assert len(words) == len(set(words)) == 187
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        exe = work / ("marked.exe" if os.name == "nt" else "marked")
        table = work / "residuals.txt"
        table.write_text("\n".join(words) + "\n", encoding="ascii")
        subprocess.run(["g++", "-std=c++14", "-O3", str(folder / "marked.cpp"), "-o", str(exe)], check=True)
        with (folder / "marked-eight-words.txt").open("wb") as out:
            subprocess.run([str(exe), str(table), "187", "1", "8"], check=True, stdout=out)
    run_python(folder, "marked_join.py", "marked-joined.txt")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=STAGES, help="run just one component")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("The proof requires Python assertions.")
    for name in ((args.stage,) if args.stage else STAGES):
        print("Checking", name, flush=True)
        if name == "eight-point-extensions":
            rebuild_marked()
        run_python(HERE / name, "replay.py")
        if name == "eight-point-extensions":
            run_python(HERE / "eight-point-patterns", "rare_graphs.py")
    print("PASS", args.stage or "all geometric inputs and the rare-edge graph count", flush=True)


if __name__ == "__main__":
    main()
