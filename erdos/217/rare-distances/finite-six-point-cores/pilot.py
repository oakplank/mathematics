"""Exact first six-to-seven-to-ten test and a successful eight-point completion."""
from itertools import combinations
import sys

from inputs import HERE, Plane, Poly, factors, geometry, hkey, rows
sys.path.insert(0, str(HERE.parent))
from palasti import METRIC, PALASTI


def seven_shapes(plane, core, lengths):
    unique = {}
    for p in plane.candidates(core, lengths):
        key = tuple(map(hkey,p))
        if key in unique:
            continue
        star = [plane.distance(p,q) for q in core]
        if all(star) and len({hkey(s) for s in lengths + star}) == 7 and plane.general([*core,p]):
            unique[key] = p
    return list(unique.values())


def main():
    word, i, factor = next(factors(rows()))
    plane, core, lengths = geometry(word, factor)
    shapes = seven_shapes(plane,core,lengths)
    print("Pilot finite six-point pattern",word,"factor",i,"seventh points",len(shapes),flush=True)
    for p in shapes:
        extra, pairs, hits = plane.search([*core,p])
        print("  exact point",str(p),"eligible extras",len(extra),"compatible pairs",pairs,"ten-point hits",hits)
        assert not hits
    plane = Plane(tuple(Poly([n]) for n in METRIC), Poly([0,1]))
    full = [tuple(Poly([n]) for n in v) for v in PALASTI]
    for six in combinations(range(8),6):
        core = [full[i] for i in six]
        old = {hkey(plane.distance(p,q)):plane.distance(p,q) for p,q in combinations(core,2)}
        missing = [p for p in full if p not in core]
        if len(old) not in (5,6):
            continue
        points = seven_shapes(plane,core,list(old.values()))
        picked = [p for p in missing if p in points]
        if not picked:
            continue
        p = picked[0]
        eighth = next(q for q in missing if q != p)
        pool, _, _ = plane.search([*core,p],cap=7)
        assert eighth in pool and plane.general(full)
        lengths = [hkey(plane.distance(p,q)) for p,q in combinations(full,2)]
        from collections import Counter
        assert sorted(Counter(lengths).values()) == list(range(1,8))
        print("Palasti six vertices",six,"old lengths",len(old),"seven-point pool",len(points),
              "recovered",p,"and",eighth,"with eight-point multiplicities 1..7.")
        return
    raise AssertionError("Palasti control failed")


if __name__ == "__main__":
    main()
