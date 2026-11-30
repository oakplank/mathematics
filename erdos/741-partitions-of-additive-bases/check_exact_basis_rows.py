"""Finite checks of the residue sets and two consecutive exact-basis tests."""

from itertools import product


def digit_set(h):
    return {sum(d * 7**j for j, d in enumerate(digits))
            for digits in product((0, 1, 3), repeat=h)}


def possible_rows(rows, fillers, q):
    return {(a+b) % q for a in rows for b in fillers}


def check_selector():
    for h in range(1, 5):
        q = 7**h
        U = digit_set(h)
        assert len(U) == 3**h
        assert len(possible_rows(U, U, q)) == 6**h
        assert len({(x-y) % q for x in U for y in U}) == q
    q = 7
    U = digit_set(1)
    for mask in range(1 << q):
        rows = {r for r in range(q) if mask & (1 << r)}
        complement = set(range(q)) - rows
        assert any(len(possible_rows(R, U, q)) == q for R in (rows, complement))
    print("Base-7 residue counts through 4 digits and all 128 one-digit row colorings passed.")


def check_two_tests():
    # The same actual integers serve as anchors under both independent primes.
    q, k = 7, 3
    U = digit_set(1)
    primes = (11, 17)
    row_sets = ({0, 1, 5}, {1, 3, 4})
    p_product = primes[0] * primes[1]
    anchors = {}
    selected = [set(), set()]
    for row in range(q):
        for slot in range(2*k):
            codes = []
            for i, (p, R) in enumerate(zip(primes, row_sets)):
                ordinal = (slot - row - i) % (2*k)
                take = row in R and ordinal < k
                width = (p+k-1)//k
                codes.append((ordinal*width) % p if take else 0)
                if take:
                    selected[i].add((row, slot))
            quotient = next(z for z in range(p_product)
                            if all(z % p == c for p,c in zip(primes, codes)))
            anchors[row,slot] = q*(quotient + (slot+1)*p_product) + row
    assert len(set(anchors.values())) == 2*k*q
    M = max(anchors.values())
    X = 2*M
    # A short initial interval and multiples of q give exact prep coverage.
    universal = set(range(q))
    prep = set(range(0, X+M+1, q))
    assert all(n % q in universal and n-n%q in prep for n in range(X+M+1))
    first_test_start = X
    covered_tests = 0
    for i, p in enumerate(primes):
        chosen = {anchors[key] for key in selected[i]}
        outside = set(anchors.values()) - chosen
        width = (p+k-1)//k
        period = q*p
        N = period * ((3*X + 19)//period + 1) - 1
        assert (N+1) % period == 0
        filler = {v for v in range(X+1, N+M+1)
                  if v % q in U and (v//q) % p < width}
        assert min(filler) > X
        for n in range(X+M+1, N+M+1):
            assert any(n-a in filler for a in chosen)
            covered_tests += 1
        # Exhaust every possible earlier-filler residue and every new filler
        # residue, even if the finite integer intervals omit some of them.
        new = {v for v in range(period) if v % q in U and v//q < width}
        old = {v for v in range(period) if v % q in U}
        possible_filler_sums = {(v+w) % period for v in old for w in new}
        assert all(v % q in possible_rows(U, U, q) for v in possible_filler_sums)
        all_outside_sums = {(a+v) % period for a in outside for v in new}
        assert all(v//q <= width for v in all_outside_sums)
        assert any(v//q == width for v in all_outside_sums)  # The carry matters.
        assert all(a//q % p == 0 for a in outside)
        X = N
    assert covered_tests == X - first_test_start
    print(f"Two CRT tests used {len(anchors)} distinct anchors and moduli {primes}.")
    print(f"All {X+M+1} targets through {X+M} have verified representations; "
          f"{covered_tests} were checked in the two test intervals.")
    print("Full blocked-color residue checks passed at both primes, including quotient carries.")


def check_repeated_slots():
    """Count actual unordered representations using distinct anchors in each slot."""
    q = 7
    rows = {0, 1, 5}
    filler_rows = digit_set(1)
    cases = 0
    for copies, slots, prime in ((2, 3, 11), (3, 2, 13), (5, 4, 17)):
        width = (prime + slots - 1) // slots
        period = q * prime
        anchors = [
            row + q * ((slot * width) % prime + copy * prime)
            for row in rows
            for slot in range(slots)
            for copy in range(1, copies + 1)
        ]
        assert len(set(anchors)) == len(anchors)
        start = 2 * max(anchors) + 1
        counts = []
        for n in range(start, start + period):
            pairs = {
                (a, n-a) for a in anchors
                if (n-a) % q in filler_rows and ((n-a) // q) % prime < width
            }
            assert all(a < b and a+b == n for a, b in pairs)
            counts.append(len(pairs))
        assert min(counts) == copies
        cases += len(counts)
    print(f"Repeated anchor slots supplied the stated multiplicities at {cases} targets.")


if __name__ == "__main__":
    check_selector()
    check_two_tests()
    check_repeated_slots()
