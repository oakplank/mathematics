"""Join residual six-point equality patterns across five shared vertices."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, permutations
from gzip import decompress
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "five-distance-cores"
COMMIT = "78fb7870802c6da5f182b194dbba3dbeab2bcc8e"
DIGESTS = {
    "E1_U.txt.gz": "cbd6781f94f2e2f9de47202ee7b60965e7c5f69e977789accee356f376e4214a",
    "E1_F.txt.gz": "6a6b6e1342cc54a527eda95609c04f9fd5ffcbe9525e631cce1b29ef6095f9fe",
}


def table(name):
    cache = PREVIOUS / ".scratch" / name
    if cache.exists():
        data = cache.read_bytes()
    else:
        with urlopen(f"https://raw.githubusercontent.com/Vishaal-Surya/erdos-217-n9-verification/{COMMIT}/data/{name}", timeout=30) as r:
            data = r.read()
    if sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Public table digest mismatch: {name}")
    return [line.split()[0] for line in decompress(data).decode("ascii").splitlines()]


def matrix(word, n, lex=False):
    d = [[-1] * n for _ in range(n)]
    edges = combinations(range(n), 2) if lex else ((i, j) for j in range(n) for i in range(j))
    for (i, j), color in zip(edges, word, strict=True):
        d[i][j] = d[j][i] = color
    return d


def word(d, order):
    labels = {}
    return bytes(labels.setdefault(d[a][b], len(labels))
                 for j, b in enumerate(order) for a in order[:j])


def orbit(d):
    return {word(d, order) for order in permutations(range(len(d)))}


def encoded(word_):
    n = 0
    for x in word_:
        n = (n << 3) | (x + 1)
    return n


def residual_join():
    six = [matrix(row, 6, lex=True) for row in table("E1_U.txt.gz")]
    ordered = set().union(*(orbit(d) for d in six))
    suffixes = defaultdict(set)
    for w in ordered:
        suffixes[w[:10]].add(w[10:])
    drops = [tuple(i for i in range(7) if i != omit) for omit in range(5)]
    searched, keys = set(), set()
    for d in six:
        base = word(d, tuple(range(6)))
        prefix = base[:10]
        used = max(prefix) + 1
        for star in suffixes[prefix]:
            fresh_count = max(0, max(star) + 1 - used)
            for fresh in permutations(range(used, 6), fresh_count):
                remap = bytes(range(used)) + bytes(fresh)
                mapped = bytes(remap[i] for i in star)
                for last in range(6):
                    joined = base + mapped + bytes([last])
                    if len(set(joined)) != 6:
                        continue
                    seven = matrix(joined, 7)
                    w = word(seven, tuple(range(7)))
                    if w in searched or any(word(seven, deletion) not in ordered for deletion in drops):
                        continue
                    equivalent = orbit(seven)
                    searched.update(equivalent)
                    keys.add(encoded(min(equivalent)))
    return sorted(keys)


if __name__ == "__main__":
    keys = residual_join()
    print("Residual-only seven-point patterns with exactly six distances:", len(keys))
    (HERE / "residual.txt").write_text("".join(f"{key}\n" for key in keys), encoding="ascii")
