"""Exact finite checks for the half-row construction at the critical growth rate."""

from itertools import combinations


def stage_arithmetic():
    checked_tests = targets = tails = 0
    for q in (2, 4, 8):
        for row_tuple in combinations(range(q), q//2):
            rows = set(row_tuple)
            for k, p in ((2, 7), (3, 11), (4, 17)):
                width = (p+k-1)//k
                period = q*p
                # Use actual integers with different quotients in the same
                # prescribed residue, including labels whose shift wraps.
                chosen = [r+q*((label*width) % p + (r+label+1)*p)
                          for r in rows for label in range(k)]
                earlier = max(chosen)
                start = 2*earlier + 1
                stop = period * (4*start//period + 1) - 1
                fillers = {x for x in range(start+1, stop+earlier+1)
                           if x % q == 0 and x//q % p < width}
                cumulative = 0
                for n in range(start+earlier+1, stop+earlier+1):
                    represented = any(n-a in fillers for a in chosen)
                    assert represented == (n % q in rows)
                    cumulative += represented
                    assert 2*cumulative >= (n-start-earlier)-2*q
                    targets += 1
                # Counting in a clipped test must use the true density
                # w/(qp), not w/p. Check incomplete and complete periods.
                for left, right in ((start, start+period-1), (start+q-1, stop),
                                    (stop-1, stop+earlier)):
                    count = sum(left < v <= right for v in fillers)
                    assert count*q*k <= 2*(right-left)+period*q*k
                    tails += 1
                checked_tests += 1
    print(f"{checked_tests} half-row tests, {targets} exact output and prefix checks, "
          f"{tails} clipped input-count checks.")


if __name__ == "__main__":
    stage_arithmetic()
