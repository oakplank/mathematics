"""Independent controls for the collision theorem. Python 3.10+."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt


def log_bounds(value, terms=62):
    """Bound log(value) for a rational value greater than one."""
    assert value > 1
    t = (value - 1) / (value + 1)
    partial = sum(t ** (2 * k + 1) / (2 * k + 1) for k in range(terms))
    tail = t ** (2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))
    return 2 * partial, 2 * (partial + tail)


def exponent_check():
    log2 = log_bounds(F(2))
    log3 = log_bounds(F(3))
    lo = F("1.2168365253390938838245330973")
    hi = F("1.2168365253390938838245330974")

    def derivative_sign(z, i):
        return (z * (z * z + z + 1) * log3[i]
                - (z + 2) * (z + 1) * log2[1-i])

    assert derivative_sign(lo, 1) < 0 < derivative_sign(hi, 0)
    # The two pressure terms have opposite monotonicity in z.
    ternary_sum = lambda z: 1 + 1 / z + 1 / (z * z)
    lower = (log_bounds(1 + lo)[0] / log2[1]
             + log_bounds(ternary_sum(hi))[0] / log3[1] - 1)
    upper = (log_bounds(1 + hi)[1] / log2[0]
             + log_bounds(ternary_sum(lo))[1] / log3[0] - 1)
    assert F("0.981512763473977611069780813") < lower < upper
    assert upper < F("0.981512763473977611069780815")
    print("z* in (1.2168365253390938838245330973, 1.2168365253390938838245330974)")
    print("kappa in (0.981512763473977611069780813, 0.981512763473977611069780815)")


def atan_bounds(t, terms=11):
    partial = sum((-1) ** k * t ** (2*k+1) / (2*k+1) for k in range(terms))
    following = partial + (-1) ** terms * t ** (2*terms+1) / (2*terms+1)
    return min(partial, following), max(partial, following)


PI_CENTER = F("3.1415926536")


def check_pi():
    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    # Machin's identity follows from the tangent addition formula.
    assert PI_CENTER - F(1, 10**10) < 16*a - 4*d < 16*b - 4*c < PI_CENTER


def ceiling_grid(x, scale):
    return F(-((-x.numerator * scale) // x.denominator), scale)


@cache
def cos_upper(distance):
    """Rigorous upper bound for cos(2*pi*distance), 0 <= distance <= 1/2."""
    assert 0 <= distance <= F(1, 2)
    angle_squared = (2 * PI_CENTER * distance) ** 2
    term = total = F(1)
    for k in range(1, 11):
        term *= -angle_squared / ((2*k - 1) * (2*k))
        total += term
    # Degree-21 Taylor remainder <= (22/7)^22/22! and angle error < 1e-10.
    return min(1, ceiling_grid(total + F(1, 10**8), 10**9))


def cos_turn_upper(turns):
    t = turns % 1
    return cos_upper(min(t, 1 - t))


def two_digit_check(base):
    z = F(1217, 1000)
    u = z if base == 2 else 1/z
    weights = [u**i for i in range(base)]
    normalizer = sum(weights)
    weights = [w / normalizer for w in weights]
    correlations = [
        sum(a*b for a, b in zip(weights, weights[lag:]))
        for lag in range(base)
    ]

    @cache
    def digit_upper(t):
        squared = correlations[0] + 2 * sum(
            correlations[k] * cos_turn_upper(k*t) for k in range(1, base)
        )
        assert squared >= 0
        scale = 10**8
        return F(isqrt((squared.numerator * scale**2) // squared.denominator) + 1, scale)

    # The sum is 1-periodic and even. Grid x in [0,1/2].
    maximum = F(0)
    for k in range(513):
        x = F(k, 1024)
        total = sum(digit_upper(((x+j)/base) % 1) *
                    digit_upper(((x+j)/base**2) % 1) for j in range(base**2))
        maximum = max(maximum, total)
    # |D'(t)| <= 2*pi*(b-1). Each product has two factors of modulus <= 1.
    x_allowance = 2 * F(22, 7) * (base**2 - 1) / 2048
    # At either orientation, sum |dw_d/dz| = E|digit-mean|/z <= (b-1)/(2z).
    z_allowance = F(base**2*(base-1), 1) / F("1.215") * F("0.002")
    bound = ceiling_grid(maximum + x_allowance + z_allowance, 10**6)
    assert bound < (F("1.91") if base == 2 else F("2.55"))
    print(f"base {base}: grid upper {float(ceiling_grid(maximum, 10**6)):.6f}, "
          f"whole-rectangle upper {float(bound):.6f}")


def digit_table(base, limit):
    values = [0] * (limit + 1)
    for n in range(1, limit + 1):
        values[n] = values[n // base] + n % base
    return values


def power_ceiling(base, value):
    power = 1
    while power < value:
        power *= base
    return power


def parent_check(limit, shift, modulus, residue, width):
    low = max(0, -shift)
    high = min(limit, limit-shift)
    ternary = digit_table(3, limit)
    ternary_width = 27 * power_ceiling(3, width)
    assert ternary_width <= power_ceiling(3, limit)
    direct = {n for n in range(low + (residue-low) % modulus, high, modulus)
              if n.bit_count() == ternary[n+shift]}
    recovered = set()
    covered = set()
    admissible = empty = rejected = guard_checks = 0
    witness = None
    failed_parent = None
    for start in range(low + (-low) % width, high-width+1, width):
        prefix3, c = divmod(start+shift, ternary_width)
        crosses_boundary = c + width > ternary_width
        for x in range(width):
            # Relative ternary position of the midpoint of this unit interval.
            relative_twice = 2*((start+shift+x) % ternary_width) + 1
            if ternary_width <= 2*relative_twice <= 3*ternary_width:
                assert not crosses_boundary
                guard_checks += 1
        if crosses_boundary:
            rejected += 1
            continue
        admissible += 1
        difference = (start//width).bit_count() - ternary[prefix3]
        found = []
        for x in range(width):
            n = start+x
            assert (n.bit_count() - ternary[n+shift]
                    == difference + x.bit_count() - ternary[c+x])
            if n % modulus == residue:
                covered.add(n)
                if x.bit_count()-ternary[c+x] == -difference:
                    recovered.add(n)
                    found.append(x)
        if not found:
            empty += 1
            if failed_parent is None:
                failed_parent = (start, c, difference)
        elif witness is None or c > witness[1]:
            x = found[0]
            witness = (start, c, difference, x, start+x, (start+x).bit_count(),
                       start+x+shift, ternary[start+x+shift])
    assert recovered == direct & covered
    assert witness is not None and guard_checks > 0
    print(f"X={limit} h={shift} Q={modulus} r={residue} W={width} U={ternary_width}")
    print(f"  direct solutions={len(direct)}, solutions in full admissible parents={len(recovered)}, "
          f"parents={admissible}, empty={empty}, crossing={rejected}, guarded midpoints={guard_checks}")
    print(f"  witness (start,c,D,x,n,s2,n+h,s3)={witness}; first empty (start,c,D)={failed_parent}")


def terminal_check():
    width, modulus = 256, 6
    shifts = 81 * width + 1
    ternary = digit_table(3, width + shifts)
    target_bits = (1 << (3*modulus)) - 1
    binary = [x.bit_count() for x in range(width)]
    missing = first_failure = 0
    example = None
    for c in range(shifts):
        seen = 0
        for x, digit_sum in enumerate(binary):
            diff = digit_sum - ternary[c+x]
            if -1 <= diff <= 1:
                seen |= 1 << (3 * (x % modulus) + diff + 1)
        absent = target_bits ^ seen
        missing += absent.bit_count()
        first_failure += bool(absent)
        if absent and example is None:
            bit = (absent & -absent).bit_length() - 1
            example = (c, bit//3, bit%3-1)
    print(f"W=256 Q=6 c=0..{shifts-1} j=-1,0,1: {shifts*3*modulus} triples; "
          f"missing={missing}, offsets with missing triple={first_failure}, first (c,r,j)={example}")


def translation_average():
    limit = 683
    ternary = digit_table(3, limit-1)
    binary = [x.bit_count() for x in range(limit)]
    by_shift = [0] * (2*limit-1)
    for n, s2 in enumerate(binary):
        for y, s3 in enumerate(ternary):
            if s2 == s3:
                by_shift[y-n+limit-1] += 1
    two, three = Counter(binary), Counter(ternary)
    pairs = sum(count * three[k] for k, count in two.items())
    assert sum(by_shift) == pairs
    print(f"X={limit}: matching pairs={pairs}, shifts={len(by_shift)}, "
          f"largest count={max(by_shift)}, h=0 count={by_shift[limit-1]}")


if __name__ == "__main__":
    exponent_check()
    check_pi()
    for base in (2, 3):
        two_digit_check(base)
    translation_average()
    parent_check(524287, (7*524287)//8 - 11, 30, 17, 512)
    parent_check(524287, -(7*524287//8) + 7, 30, 17, 512)
    parent_check(531532, -(11*531532//12) + 3, 35, 13, 1024)
    terminal_check()
