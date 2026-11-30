"""Identify generic four-spoke roles and preserve every branch-switch fiber."""
from collections import defaultdict, Counter
from itertools import combinations
import json
from time import perf_counter
from project import BASE, CENTERS, chart, equations, key2, locally_possible, projections


def from_key(key):
    return chart.ring.from_dict({tuple(k):v for k,v in key})


def field_roles(audit=False):
    start = perf_counter()
    roles = defaultdict(set)
    factors = {}
    residual_events = []
    for s in combinations(range(5),4):
        missing = next(i for i in range(5) if i not in s)
        catalog = {}
        for r,left,right in equations(s,audit):
            if not locally_possible(s,r):
                continue
            gcd = chart.common_curve(left,right)
            assert gcd is not None
            if gcd.total_degree()==0:
                continue
            for f,_ in gcd.factor()[1]:
                name = str(f)
                if name not in catalog:
                    catalog[name] = (f,[])
                catalog[name][1].append((s,r))
                if s!=CENTERS or f in (chart.a**2-3,3*chart.b**2-1):
                    continue
                # Normal equations give a unique regular sheet wherever v!=0.
                # Its omitted denominator locus is finite. If all second
                # coefficients vanish on f, both residuals vanish on both sheets.
                pairs=(right,left) if audit else (left,right)
                v = next((pair[1] for pair in pairs if pair[1]%f),None)
                if v is not None:
                    residual_events.append((r,name,projections([f,v],1),projections([f,v],0)))
                else:
                    assert all(not (poly%f) for poly in (*left,*right))
        for name,(f,rows) in catalog.items():
            try:
                results = [chart.score_curve(f,rows,metric=not audit)]
            except chart.SplitRoot as fork:
                u,v = fork.args
                results = [chart.score_curve(f,rows,(sign*u,v),metric=not audit) for sign in (-1,1)]
            if any(kind=="strict" and n>0 for kind,n,score in results):
                roles[name].add(missing)
                factors[name]=f
        print("Omitted", missing, "factors",len(catalog),
              "with a strict moving star",sum(missing in v for v in roles.values()),
              "seconds",round(perf_counter()-start,1),flush=True)
    data = [(key2(factors[name]),sorted(v)) for name,v in sorted(roles.items())]
    tag="audit-" if audit else ""
    (BASE/(tag+"curves.json")).write_text(json.dumps([data,residual_events],separators=(",",":")))
    print("Roles per curve",dict(Counter(map(len,roles.values()))),"switch covers",len(residual_events))


if __name__=="__main__":
    import sys
    field_roles("--audit" in sys.argv)
