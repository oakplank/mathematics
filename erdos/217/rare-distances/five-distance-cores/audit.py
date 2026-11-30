"""Independent five-vertex joins, public-data comparison and direct coordinate checks."""
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from urllib.request import urlopen

from cores import C, analyze
from extend import R, ZERO, Values, distance, finite_palettes, fits, gp, quadratic, search
from families import KEYS, Poly, core, events, hkey, pair_events
from relations import HERE, decode

COMMIT="78fb7870802c6da5f182b194dbba3dbeab2bcc8e"
FILES={
    "verify/va/out/va_patterns6_local.txt.gz":"2ff7dcf37d5a732f92ec8bf92ac73a0bd29e98ef50dc39fe7beef82ca2a0231e",
    "data/E1_F.txt.gz":"6a6b6e1342cc54a527eda95609c04f9fd5ffcbe9525e631cce1b29ef6095f9fe",
    "data/E1_U.txt.gz":"cbd6781f94f2e2f9de47202ee7b60965e7c5f69e977789accee356f376e4214a",
}


def sources():
    cache=HERE/".scratch"
    cache.mkdir(exist_ok=True)
    result=[]
    for path,digest in FILES.items():
        target=cache/Path(path).name
        if not target.is_file():
            url=f"https://raw.githubusercontent.com/Vishaal-Surya/erdos-217-n9-verification/{COMMIT}/{path}"
            with urlopen(url,timeout=25) as response:
                target.write_bytes(response.read())
        blob=target.read_bytes()
        if sha256(blob).hexdigest()!=digest:
            raise ValueError(f"public data hash mismatch in {path}")
        result.append(decompress(blob).decode("ascii"))
    return result


def from_word(word,n,lex=False):
    M=[[-1]*n for _ in range(n)]
    edges=combinations(range(n),2) if lex else ((i,j) for j in range(n) for i in range(j))
    for (i,j),x in zip(edges,word,strict=True):
        M[i][j]=M[j][i]=x
    return M


def word(d,perm):
    labels={}
    return bytes(labels.setdefault(d[perm[i]][perm[j]],len(labels))
                 for j in range(len(perm)) for i in range(j))


def orbit(d):
    return {word(d,p) for p in permutations(range(len(d)))}


def overlap(matrices,final,limit=5):
    # Join two admissible six-point patterns on their ordered common five.
    words=set().union(*(orbit(d) for d in matrices))
    five=defaultdict(set)
    for w in words:
        five[w[:10]].add(w[10:])
    identified={w:i for i in final for w in orbit(decode(i,7))}
    drops=[tuple(j for j in range(7) if j!=i) for i in range(7)]
    found=set()
    for matrix in matrices:
        base=word(matrix,range(6))
        prefix=base[:10]
        used=1+max(prefix)
        for star in five[prefix]:
            # The new labels in the second six-point pattern can map to
            # existing or unused labels outside the common five.
            nnew=max(0,1+max(star)-used)
            for fresh in permutations(range(used,limit),nnew):
                remap=bytes(range(used))+bytes(fresh)
                mapped=bytes(remap[x] for x in star)
                for last in range(limit):
                    d=from_word(base+mapped+bytes([last]),7)
                    if all(word(d,p) in words for p in drops):
                        w=word(d,range(7))
                        if w not in identified:
                            raise AssertionError(("unaccounted seven-point pattern",w.hex()))
                        found.add(identified[w])
    return found


def compare_tables(local,final,published):
    actual=overlap([decode(i,6) for i in local],final)
    assert actual==set(final)
    tables=[]
    for content in published:
        rows=[]
        for line in content.splitlines():
            w=tuple(int(x)-1 for x in line.split()[0])
            if max(w)<5:
                rows.append(from_word(w,6,True))
        tables.append(rows)
    assert [len(a) for a in tables]==[210,12]
    pub=overlap(tables[0]+tables[1],final)
    viable={i for i in final if i in KEYS or finite_palettes(i)}
    assert viable<=pub
    four=[d for d in tables[1] if max(map(max,d))==3]
    assert len(four)==3 and not overlap(four,[],4)
    print("Independent join, own six-point table:",len(actual),"public F+U:",len(pub),
          "including every realizable pattern:",len(viable))
    print("Seven-point keys from the public tables:",*sorted(pub))


def eval_poly(p,t):
    v=ZERO
    for c in reversed(p.coeffs()):
        v=v*t+R(c)
    return v


def geometry_controls():
    # Positive control through a normal entry point. Omit each point in turn.
    src=HERE.parent
    import sys
    sys.path.insert(0,str(src))
    from palasti import PALASTI
    full=[(R(a),R(b)) for a,b in PALASTI]
    H=tuple(R(a) for a in (3,0,1))
    for i,p in enumerate(full):
        extras,hits=search(full[:i]+full[i+1:],H,8)
        assert any(extras[j]==p for (j,) in hits)
    print("Palasti: recovered all eight omitted points as eight-point crescents.")

    u,v=C.gens()
    conics=[u*u-u*v-2*u+v*v-2*v+1,(u-v)**2-u-2*v+1]
    palettes=[[1,u,v,u+v,2*u+2*v-1],[1,u,v,u+1,2*u-v+2]]
    H=(R(1),R(1)/2,R(1))
    for family,key in enumerate(KEYS):
        z,g,eq,_,_=analyze(key)
        assert g==conics[family] and z==palettes[family]
        assert any((h//g).is_constant() and h for h in eq)
        generic,special=events(family)
        _,isolated=pair_events(family,generic,special)
        factors={hkey(q):q for q,_ in isolated}
        # These two rational values were fixed before running this comparison.
        tests=[(R(17)/11,None),(R(11)/5,None)]
        for h,q in sorted(factors.items(),key=lambda it:(len(it[0]),it[0])):
            assert q.degree()<=2
            tests.extend((t,h) for t in quadratic(q[2],q[1],q[0]))
        P,_,_=core(family)
        changed=0
        for t,h in tests:
            points=[(eval_poly(x,t),eval_poly(y,t)) for x,y in P]
            assert gp(points,H)
            extras,hits=search(points,H)
            assert not hits
            values=Values()
            base=Counter(values.add(distance(a,b,H)) for a,b in combinations(points,2))
            old=set(base)
            assert len(old)==5
            def signature(p):
                return tuple(values.add(distance(p,b,H)) for b in points)
            direct={signature(p) for p in extras if len(set(signature(p))-old)<=3}
            projected=set()
            for p in [*generic.values(),*special.get(h,{}).values()]:
                den=eval_poly(p[2],t)
                if not den:
                    continue
                a=(eval_poly(p[0],t)/den,eval_poly(p[1],t)/den)
                star=signature(a)
                if len(set(star)-old)<=3 and fits(base+Counter(star),9) and gp([*points,a],H):
                    projected.add(star)
            assert projected==direct,(family,repr(t),len(projected),len(direct))
            changed+=len(direct)>len(generic)
        assert changed
        print("Family",family,"direct real-parameter checks",len(tests),
              "with extra specialized stars",changed,"qualified star sets match; ten-point hits 0.")
