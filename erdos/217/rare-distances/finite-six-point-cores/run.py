"""Test the 3,879 public algebraic factors. Save enough information for direct replay."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from time import perf_counter

from inputs import HERE, factors, geometry, rows
from sieve import solve


def case(args):
    word,index,factor,start = args
    p,rt,pool,pairs,triples,hits,checked = solve(*geometry(word,factor),prime_start=start)
    return [word,index,p,rt,len(pool),pairs,triples,
            [[pool[i][2] for i in hit] for hit in hits]],checked


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--start",type=int,default=1000000007)
    parser.add_argument("--out",type=Path)
    args = parser.parse_args()
    entries = [(w,i,f,args.start) for w,i,f in factors(rows())]
    assert len(entries)==3879
    start = perf_counter()
    totals,obligations = Counter(),Counter()
    lines = []
    with ProcessPoolExecutor(max_workers=args.jobs) as workers:
        for n,(row,checks) in enumerate(workers.map(case,entries,chunksize=8),1):
            word,index,p,rt,points,pairs,triples,hits = row
            totals.update(dict(points=points,pairs=pairs,triples=triples,quadruples=len(hits)))
            obligations.update(checks)
            if hits:
                print("Full modular survivors",word,index,len(hits),flush=True)
            if n%750==0:
                print("Checked",n,"factors in",round(perf_counter()-start,1),"seconds.",flush=True)
            lines.append(json.dumps(row,separators=(",",":")))
    content = "\n".join(lines)+"\n"
    if args.out:
        args.out.write_text(content,encoding="ascii",newline="\n")
    else:
        assert content==(HERE/"factors.jsonl").read_text(encoding="ascii")
    print("Factors",len(entries),"totals",dict(totals),"certificates",dict(obligations),
          "seconds",round(perf_counter()-start,2),flush=True)


if __name__=="__main__":
    main()
