"""Exact bounds for the two digit costs in mixed-block.md."""

from fractions import Fraction


def digit_sum(n, base):
    total = 0
    while n:
        n, r = divmod(n, base)
        total += r
    return total


def block_costs():
    base = 27
    denominator = 64
    ternary = [digit_sum(n, 3) for n in range(base + 1)]

    def interpolated(n):
        k, rem = divmod(n, denominator)
        return (denominator - rem) * ternary[k] + rem * ternary[k + 1]

    cost2 = Fraction(0)
    cost3 = Fraction(0)
    for j in range(32, 64):
        sum2 = sum3 = 0
        for z in range(base):
            candidates = []
            for u in range(1 + denominator * z // (j + 1)):
                lo = denominator * z - (j + 1) * u
                hi = denominator * z - j * u
                vertices = range((lo + denominator - 1) // denominator, hi // denominator + 1)
                upper = max([interpolated(lo), interpolated(hi)] +
                            [denominator * ternary[v] for v in vertices])
                bits = u.bit_count()
                candidates.append((5 * denominator * bits + 4 * upper, bits, upper, u))
            _, bits, upper, _ = min(candidates)
            sum2 += bits
            sum3 += upper

        x = Fraction(1, j)
        log_upper = x - x**2 / 2 + x**3 / 3
        weight_upper = log_upper / Fraction(6931, 10000)
        cost2 += weight_upper * sum2 / base
        cost3 += weight_upper * sum3 / (base * denominator)

    log_base_lower = 3 * Fraction(10986, 10000)
    return cost2 / log_base_lower, cost3 / log_base_lower


if __name__ == '__main__':
    a, b = block_costs()
    assert a < Fraction(19541, 100000) and b < Fraction(48848, 100000)
    print(f'All 864 bin/digit cases passed. Cost upper bounds per natural logarithm: {float(a):.7f}, {float(b):.7f}')
