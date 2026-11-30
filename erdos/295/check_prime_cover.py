"""Run the prime-cover search by tail size. Resume only byte-identical builds.

Usage: python3 check_prime_cover.py /path/to/binary N K boundary workers output_dir
Small positive controls are compared, term by term in each group, to Fraction.
"""
import hashlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys

binary, n, k, boundary, workers, directory = sys.argv[1:]
binary = Path(binary).resolve()
n, k, boundary, workers = map(int, (n, k, boundary, workers))
directory = Path(directory) / hashlib.sha256(binary.read_bytes()).hexdigest()[:20]
directory.mkdir(parents=True, exist_ok=True)

def harmonic(start, count):
    return sum((Fraction(1, d) for d in range(start, start + count)), Fraction())

def direct(start, left, remainder, above, counts):
    if left == 1:
        if remainder.numerator == 1 and remainder.denominator >= start:
            counts[above + (remainder.denominator > boundary)] += 1
        return
    d = max(start, int(1 / remainder) + 1)
    while harmonic(d, left) >= remainder:
        direct(d + 1, left - 1, remainder - Fraction(1, d), above + (d > boundary), counts)
        d += 1

def run(t, index, shards):
    path = directory / f"{n}-{k}-{boundary}-{t}-{index}-{shards}.txt"
    marker = f"minimum={n} length={k} boundary={boundary} above={t} shard={index}/{shards}"
    pattern = re.escape(marker) + r" hits=(\d+) small_nodes=\d+ tail_nodes=\d+ exact_tests=\d+ exact_pairs=\d+ seconds=[\d.e+-]+"
    if path.exists():
        data = path.read_text().strip()
    else:
        run = subprocess.run([binary, *map(str, (n,k,boundary,t,index,shards))], check=True,
                             capture_output=True, text=True)
        data = run.stdout.strip()
        if not re.fullmatch(pattern, data):
            raise ValueError(data)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(data + "\n")
        tmp.replace(path)
    match = re.fullmatch(pattern, data)
    if not match:
        raise ValueError(data)
    return t, int(match[1]), data

# These bounds are exact and include all lists with exactly t above the boundary.
feasible = [t for t in range(k+1) if k-t <= boundary-n+1 and
            harmonic(n,k-t)+harmonic(boundary+1,t) >= 1]
print("feasible tail sizes", feasible, flush=True)
counts = [0]*(k+1)
with ThreadPoolExecutor(workers) as pool:
    jobs = []
    for t in feasible:
        shards = 4 if k>=30 and 3<=t<=9 else 1
        for i in range(shards):
            jobs.append(pool.submit(run, t, i, shards))
    for future in as_completed(jobs):
        t, found, data = future.result()
        counts[t] += found
        print(data, flush=True)
if k<=11:
    expected = [0]*(k+1)
    direct(n,k,Fraction(1),0,expected)
    if expected!=counts:
        raise RuntimeError((expected,counts))
    print("independent exact Fraction counts agree", flush=True)
print("complete",n,k,boundary,counts,"total",sum(counts),flush=True)
