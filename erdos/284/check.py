"""Check both witnesses, the archived partition logs and the inverse table."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import re

here = Path(__file__).resolve().parent
base = here.parent / "295"
# The original binary's full SHA-256 appears in README.md. The arithmetic and
# log checks can also run on systems that cannot execute that binary.
parts = here / "partitions"

def verify_exclusion(minimum, length, cut, first_impossible):
    nodes = 0
    for r in range(length + 1):
        dens = [*range(minimum, minimum + length-r), *range(cut + 1, cut + 1 + r)]
        total = sum((F(1, d) for d in dens), F())
        if total < 1:
            break
        line = (parts / f"{minimum}-{length}-{cut}-{r}.txt").read_text().strip()
        m = re.fullmatch(rf"minimum={minimum} terms={length} threshold={cut} above={r} found=0 prefixes=(\d+) exact=\d+ wide=\d+", line)
        assert m, line
        nodes += int(m[1])
    assert r == first_impossible
    print(minimum, length, cut, "first impossible count", r, "maximum", total, "prefixes", nodes)


verify_exclusion(23, 41, 72, 10)
verify_exclusion(24, 43, 74, 11)
verify_exclusion(24, 43, 73, 11)
verify_exclusion(25, 45, 78, 12)
verify_exclusion(25, 45, 77, 12)
src = (here / "Cutoff23.lean").read_text(encoding="utf8")
denoms = [int(s) for s in re.findall(r"\d+", re.search(r"def witness : List Nat :=\s*\[([^\]]+)\]", src)[1])]
D = lcm(*denoms)
assert min(denoms)==23 and len(denoms)==43 and len(set(denoms))==43
assert sum(D//d for d in denoms)==D
print("verified f(43) = 23 using denominator", D)

finite = (here / "Finite.lean").read_text(encoding="utf8")
denoms45 = list(map(int, re.findall(r"\d+", re.search(r"def witness45 : List ℕ :=\s*\[([^\]]+)\]", finite)[1])))
old = (base / "Certificate.lean").read_text(encoding="utf8")
direct = set(map(int, re.findall(r"\d+", re.search(r"def direct22 : List Nat :=\s*\[([^\]]+)\]", old)[1])))
assert direct-set(denoms45)=={22,23} and set(denoms45)-direct=={37,55,60,66,84,982905}
D45 = lcm(*denoms45)
assert denoms45==sorted(set(denoms45)) and len(denoms45)==45 and denoms45[0]==24
assert sum(D45//d for d in denoms45)==D45
print("verified f(45) = 24 using denominator", D45)

# Cutoff minima for 2..22. At 23 only the lower bound 42 enters inverse
# lengths 3..41. No incomplete search contributes an exact result.
min_lengths=[3,5,8,10,11,13,15,17,19,21,23,25,26,28,30,32,34,36,37,39,41]
values={k:max(n for n,t in enumerate(min_lengths,2) if t<=k) for k in range(3,42)}
known=[2,2,3,3,3,4,4,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,14,14,15,15]
assert [values[k] for k in range(3,30)]==known
print("f(30)..f(41):", [values[k] for k in range(30,42)])
