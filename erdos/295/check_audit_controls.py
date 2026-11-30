from fractions import Fraction as F
from pathlib import Path
import re
import subprocess
import sys

program = Path(sys.argv[1]).resolve()

def direct(r, start, slots):
    if slots == 1:
        return int(r.numerator == 1 and r.denominator >= start)
    hits = 0
    for d in range(max(start, r.denominator // r.numerator + 1),
                   slots * r.denominator // r.numerator + 1):
        if sum((F(1, d+j) for j in range(slots)), F()) < r:
            break
        hits += direct(r - F(1, d), d+1, slots-1)
    return hits

# All final-pair intervals at these small controls are directly enumerated.
for cutoff, length in [(3, 5), (4, 8), (5, 9), (6, 11), (7, 13)]:
    expected = direct(F(1), cutoff, length)
    p = subprocess.run([program, str(cutoff), str(length), "1", "--split-dense"],
                       capture_output=True, text=True)
    assert p.returncode == (10 if expected else 0), (cutoff, length, p)
    actual = int(re.search(r" hits=(\d+)", p.stdout)[1])
    assert expected == actual, (cutoff, length, expected, actual)
    print(f"minimum={cutoff} terms={length} fraction_reference={expected} audit={actual}")
