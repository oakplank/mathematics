"""Read the pinned six-point factors. Each retained factor covers all its real embeddings."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
import sys
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
SIX = HERE.parent / "six-distance-cores"
sys.path.insert(0, str(SIX))
from overlap import COMMIT, matrix, table
from rigid import Plane, Poly, hkey

NAME = "F_recon_final.jsonl.gz"
DIGEST = "67604ae28499a1f548635a662394938519ddd1b1cfd86945a9e4543139e29a29"


def rows():
    cache = HERE / ".scratch" / NAME
    if cache.exists():
        data = cache.read_bytes()
    else:
        url = f"https://raw.githubusercontent.com/Vishaal-Surya/erdos-217-n9-verification/{COMMIT}/data/{NAME}"
        with urlopen(url, timeout=40) as handle:
            data = handle.read()
        assert sha256(data).hexdigest() == DIGEST
        cache.parent.mkdir(exist_ok=True)
        cache.write_bytes(data)
    assert sha256(data).hexdigest() == DIGEST
    records = [json.loads(line) for line in decompress(data).splitlines()]
    assert len(records) == 4450 and set(x["pattern"] for x in records) == set(table("E1_F.txt.gz"))
    return records


def polynomial(coefficients):
    from flint import fmpq
    return Poly([fmpq(c) for c in coefficients])


def factors(records):
    for row in records:
        for i, factor in enumerate(row["factors"]):
            if factor["status"] == "REALIZED":
                yield row["pattern"], i, factor


def geometry(word, factor):
    from itertools import combinations
    f = polynomial(factor["q"])
    plane = Plane(tuple(map(polynomial, factor["G"])), f)
    points = [tuple(map(polynomial, point)) for point in factor["points"]]
    lengths = list(map(polynomial, factor["z"]))
    assert len(points) == 6 and len(set(map(hkey, lengths))) == len(lengths) == len(set(word))
    assert all(lengths) and all(plane.distance(points[i], points[j]) == lengths[int(s)-1]
                                for (i,j),s in zip(combinations(range(6), 2),word,strict=True))
    assert plane.general(points)
    return plane, points, lengths


if __name__ == "__main__":
    records = rows()
    print("Factor statuses:",Counter(f["status"] for r in records for f in r["factors"]))
    print("Realized by degree:", Counter(f["deg"] for _,_,f in factors(records)))
