"""Check every numerical margin, residue orientation and complement used in the proof."""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import sys

# Locate the pinned 1.337 proof's rational logarithm bounds in either checkout.
for directory in (Path(__file__).resolve().parent, *Path(__file__).resolve().parents):
    for candidate in (directory, directory / "problems" / "erdos400"):
        if (candidate / "check_density_entropy.py").is_file():
            sys.path.insert(0, str(candidate))
            break
    else:
        continue
    break
from check_density_entropy import entropy, log_bound, point


def constants():
    main2 = list(map(Q, ("0.94050", "0.05950")))
    main3 = list(map(Q, ("0.72150", "0.21464", "0.06386")))
    low2 = list(map(Q, ("0.90685", "0.09315")))
    low5 = list(map(Q, ("0.68610", "0.21683", "0.06854", "0.02167", "0.00686")))
    l2, l3, l5 = map(log_bound, (2, 3, 5))
    dims = (entropy(main2).divide(l2) + entropy(main3).divide(l3),
            entropy(low2).divide(l2) + entropy(low5).divide(l5))
    assert dims[0].low > Q("1.00038")
    assert dims[1].low > Q("1.00041")
    cost = lambda weights: sum(i*w for i,w in enumerate(weights))
    q, mu, tau, nu = map(cost, (main2, main3, low2, low5))
    ell, m, k, t, w = map(Q, ("0.99998","0.87687","0.12310","0.99999","0.12312"))
    assert k < w < m < ell < 1 and m+k < t < 1 and 0 < 1-m-k
    c2 = point((1+ell)/2-q*(m-w)-tau*k).divide(l2)
    c3 = point(1+m-mu*(m-w)-w).divide(l3)
    c5 = point(2*(1+k)-nu*k).divide(l5)
    for c, cutoff in zip((c2,c3,c5), ("1.36143", "1.36144", "1.36150")):
        assert c.low > Q(cutoff) > Q("1.361")
    print("Normalized dimension sums exceed 1.00038 and 1.00041.")
    print("Two-, three-, and five-adic coefficients exceed 1.36143, 1.36144, 1.36150.")


def digits(n, p):
    assert n >= 0
    acc = 0
    while n:
        n, digit = divmod(n, p)
        acc += digit
    return acc


def low_corrections(F):
    """Use an exact small greedy objective purely to test the modular mechanism."""
    costs2 = [e.bit_count() for e in range(F)]
    costs5 = [digits(g, 5) for g in range(F)]
    corrections = []
    baseline = 0
    soft = 0
    for z in range(F):
        e = min(range(F), key=lambda i: costs2[i] + costs5[(z-i) % F])
        g = (z-e) % F
        assert (g+e) % F == z
        baseline += costs2[z]
        soft += costs2[e] + costs5[g]
        corrections.append((e,g))
    assert soft < baseline
    return corrections, soft, baseline


def check_grid(A, S, F, J):
    """For every shift and several independent target rows, count actual grid hits."""
    X = 8192
    length = S*J
    for target in range(X, 2*X, 337):
        for i in range((X//4+A-1)//A, (X//2+A-1)//A):
            for h in range(F):
                offset = A*i+S*h-target-9
                # The error interval is [length,2*length).
                low = -((offset-length)//(S*F))
                high = (2*length-1-offset)//(S*F)
                direct = sum(length <= offset+S*F*j < 2*length
                             for j in range(low-1, high+2))
                assert direct == high-low+1 and direct in (J//F, -(-J//F))


def finite_test(S, F):
    corrections, soft, hard = low_corrections(F)
    H = 0
    power = 1
    while power < S:
        power *= 3
        H += 1
    assert power == S
    K = 0
    while 5**K < F:
        K += 1
    assert 5**K == F
    for high in (0,3,19):
        for upp in (2,19,5*S-1):
            f0 = high*S+upp
            pairs = Counter()
            for R in (F, F+2, 2*F-1, 2*F+1):
                for h in range(F):
                    z = (f0+R-S*h) % F
                    pairs[R,z] += 1
                    e,g = corrections[z]
                    ff = f0+R-e
                    assert 0 <= R-e < 3*F
                    for j in (2+high+F, 19+high+F):
                        b = S*(F*j+h)-1-ff
                        assert b > 0 and b % F == F-1-g
                        assert digits(b,5) == 4*K-digits(g,5)+digits((b+1+g)//F-1,5)
                        assert digits(b,3) == 2*H-digits(ff % S,3)+digits(F*j+h-1-ff//S,3)
                        assert digits(ff % S,3) <= digits(upp,3)+digits(R-e,3)
            assert len(pairs) == 4*F and set(pairs.values()) == {1}
    print(f"At F={F}, S={S}, joint uniformity and digit identities pass at every residue.")
    print(f"Mean comparison, weighted cost s2(e)+s5(g): hard {Q(hard,F)}, soft {Q(soft,F)}.")


if __name__ == "__main__":
    constants()
    finite_test(81,125)
    finite_test(243,625)
    check_grid(64,27,5,16)
    check_grid(256,81,25,61)
    print("Target grid counts match direct enumeration on both control grids.")
