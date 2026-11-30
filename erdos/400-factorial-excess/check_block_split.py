"""Independent finite checks of mixed-block.md. Uses only Python's standard library."""

from fractions import Fraction


M = 27


def digits(n, base):
    if n < base:
        return n
    return (n % base) + digits(n // base, base)


def interpolation64(n):
    integer, remainder = divmod(n, 64)
    return (64 - remainder) * digits(integer, 3) + remainder * digits(integer + 1, 3)


def choose(bin_index, leading):
    choices = []
    for u in range(2 * leading + 1):
        lo = 64 * leading - (bin_index + 1) * u
        hi = 64 * leading - bin_index * u
        if lo < 0:
            continue
        # All breakpoints of the interpolant lie on this finer grid.
        worst = max(interpolation64(n) for n in range(lo, hi + 1))
        binary = digits(u, 2)
        choices.append((320 * binary + 4 * worst, binary, worst, u))
    _, binary, worst, u = min(choices)
    return u, binary, Fraction(worst, 64)


def log_interval(n, d, terms=20):
    """Bound log(n/d) using an exact sum and a geometric majorant for its tail."""
    r = Fraction(n - d, n + d)
    assert 0 < r < 1
    lower = 2 * sum(r**(2*j + 1) / (2*j + 1) for j in range(terms))
    remainder = 2 * r**(2*terms + 1) / ((2*terms + 1) * (1 - r*r))
    return lower, lower + remainder


def cost_intervals(policy):
    bounds = [[Fraction(), Fraction()] for _ in range(2)]
    for j in range(32, 64):
        bin_log = log_interval(j + 1, j, 5)
        for channel in (0, 1):
            total = sum(entry[channel + 1] for entry in policy[j])
            for side in (0, 1):
                bounds[channel][side] += total * bin_log[side]
    log2 = log_interval(2, 1)
    log3 = log_interval(3, 1, 28)
    for pair in bounds:
        for side in (0, 1):
            pair[side] /= M * log2[1-side] * 3 * log3[1-side]
    assert bounds[0][1] < Fraction(19541, 100000)
    assert bounds[1][1] < Fraction(48848, 100000)
    return bounds


def step_tables(policy, k):
    V = M**k
    Q = 1 << (V.bit_length() - 1)
    j = min(63, 64*Q // V)
    rows = []
    failures = []
    for z, (u, binary, worst) in enumerate(policy[j]):
        remaining = z*V - u*Q
        b, D = divmod(remaining, V)
        expected_cost = (V-D)*digits(b, 3) + D*digits(b+1, 3)
        output_seen = bytearray(V)
        observed_cost = 0
        overflow_count = 0
        for w in range(V):
            f, residual = divmod(remaining + w, V)
            assert not output_seen[residual]
            output_seen[residual] = 1
            assert u*Q + f*V + residual == z*V + w
            observed_cost += digits(f, 3)
            if f != b:
                overflow_count += 1
                if len(failures) < 2 and digits(f, 3) > digits(b, 3):
                    failures.append((k, z, w, u, b, f, residual))
        assert all(output_seen) and overflow_count == D
        assert observed_cost == expected_cost <= V*worst
        assert digits(u*Q, 2) == binary
        rows.append((u*Q, binary, remaining))
    return j, rows, failures


def check_all_cuts(policy, J):
    tables = {k: step_tables(policy, k) for k in range(J)}
    total = M**J
    # For each I every input maps to one (processed-prefix, R) pair. This
    # array verifies the entire bijection, including conditional uniformity.
    outcomes = [bytearray(total) for _ in range(J)]
    frozen_e = [[None] * (M**(J-k)) for k in range(J)]
    for d in range(total):
        remaining = d
        e = f = prefix = cost2 = cost3 = 0
        for k in range(J-1, -1, -1):
            V = M**k
            z, w = divmod(remaining, V)
            binary_term, binary_cost, base_residual = tables[k][1][z]
            ternary_digit, remaining = divmod(base_residual + w, V)
            e += binary_term
            f += ternary_digit * V
            cost2 += binary_cost
            cost3 += digits(ternary_digit, 3)
            prefix = M*prefix + z
            key = V*prefix + remaining
            assert not outcomes[k][key]
            outcomes[k][key] = 1
            saved = frozen_e[k][prefix]
            assert saved is None or saved == e
            frozen_e[k][prefix] = e
            assert e + f + remaining == d and 0 <= remaining < V
            assert digits(e, 2) <= cost2 and digits(f, 3) <= cost3
    assert all(all(a) for a in outcomes)
    bins = [tables[k][0] for k in range(J)]
    failures = [case for k in range(J) for case in tables[k][2]]
    assert J < 2 or failures
    return total, bins, failures


if __name__ == "__main__":
    policy = {j: [choose(j, z) for z in range(M)] for j in range(32, 64)}
    for lo, hi in cost_intervals(policy):
        print(f"Certified cost lies in [{float(lo):.12f}, {float(hi):.12f}] (rounded).")
    for J in (1, 2, 3, 4):
        total, bins, failures = check_all_cuts(policy, J)
        print(f"J={J}: all {total} inputs passed at all {J} cuts; bins {bins}.")
    print("Overflow examples (k, z, w, u, naive coefficient, actual coefficient, residual):",
          failures[::2])
