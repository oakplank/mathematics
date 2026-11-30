"""Exact bounds for the constants in density-entropy.md. Standard library only."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache


@dataclass(frozen=True)
class Interval:
    low: Q
    high: Q

    def __add__(self, other):
        return Interval(self.low + other.low, self.high + other.high)

    def __sub__(self, other):
        return Interval(self.low - other.high, self.high - other.low)

    def scale(self, c):
        ends = (c * self.low, c * self.high)
        return Interval(min(ends), max(ends))

    def divide(self, other):
        assert other.low > 0
        ends = [a / b for a in (self.low, self.high) for b in (other.low, other.high)]
        return Interval(min(ends), max(ends))


def point(x):
    return Interval(Q(x), Q(x))


def log_series(y):
    """For 1 <= y <= 2, enclose log y by its positive atanh series."""
    assert 1 <= y <= 2
    z = (y - 1) / (y + 1)
    terms = 32
    total = sum(2 * z ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z*z))
    return Interval(total, total + tail)


LOG_TWO = log_series(Q(2))


@cache
def log_bound(y):
    y = Q(y)
    assert y > 0
    exponent = y.numerator.bit_length() - y.denominator.bit_length()
    mantissa = y / Q(2) ** exponent
    if mantissa < 1:
        mantissa *= 2
        exponent -= 1
    return log_series(mantissa) + LOG_TWO.scale(exponent)


def entropy(weights):
    assert sum(weights) == 1
    return sum((log_bound(w).scale(-w) for w in weights), start=point(0))


def check_factorial_constants():
    l2, l3, l5 = (log_bound(p) for p in (2, 3, 5))
    freq2 = tuple(map(Q, ("0.971", "0.029")))
    freq3 = tuple(map(Q, ("0.622", "0.265", "0.113")))
    dimension = entropy(freq2).divide(l2) + entropy(freq3).divide(l3)
    assert dimension.low > Q("1.0027")
    ell, m, k, t, t0, t1 = map(Q, ("0.939", "0.9388", "0.0606",
                                     "0.93865", "0.0608", "0.0607"))
    c2 = point((1+ell-t1)/2 - freq2[1]*(t-t0)).divide(l2)
    c3 = point(1+m-t0 - (freq3[1]+2*freq3[2])*(t-t0)).divide(l3)
    c5 = point(2*(1+k)).divide(l5)
    for value, bound in zip((c2,c3,c5), ("1.3181", "1.31709", "1.31797")):
        assert value.low > Q(bound) > Q("1.317")
    assert t - (ell+k+m-1) == Q("0.00025")
    print("Combined dimension > 1.0027. Digit lower bounds > 1.3181, 1.31709, 1.31797.")
    freq2 = tuple(map(Q, ("0.9632", "0.0368")))
    freq3 = tuple(map(Q, ("0.652", "0.251", "0.097")))
    dimension = entropy(freq2).divide(l2) + entropy(freq3).divide(l3)
    assert dimension.low > Q("1.0030")
    ell, m, k, t, t0, t1 = map(Q, ("0.999", "0.922", "0.076",
                                     "0.9995", "0.0764", "0.0762"))
    c2 = point((1+ell-t0)/2 - freq2[1]*(t-t0)).divide(l2)
    c3 = point(1+m-t1 - (freq3[1]+2*freq3[2])*(m-t0)).divide(l3)
    c5 = point(2*(1+k)).divide(l5)
    for value, bound in zip((c2,c3,c5), ("1.33785", "1.33760", "1.33711")):
        assert value.low > Q(bound) > Q("1.337")
    assert t - m - k == Q("0.0015")
    print("Combined dimension > 1.0030. Digit lower bounds > 1.33785, 1.33760, 1.33711.")


def cost(z):
    two = point(z/(1+z)).divide(LOG_TWO)
    three = point((z+2*z*z)/(1+z+z*z)).divide(log_bound(3))
    return two + three


def tilted_entropy(z):
    two = (1/(1+z), z/(1+z))
    three = tuple(z**j/(1+z+z*z) for j in range(3))
    return entropy(two).divide(LOG_TWO) + entropy(three).divide(log_bound(3))


def check_power_constant():
    left, right = Q("0.152280994319"), Q("0.152280994320")
    assert tilted_entropy(left).high < 1 < tilted_entropy(right).low
    lower, upper = Q("0.34449566531"), Q("0.34449566532")
    assert lower < cost(left).low < cost(right).high < upper
    print("The pure-power constant lies in (0.34449566531, 0.34449566532).")


def check_small_powers(limit=256):
    powers = {1}
    for p in (2, 3):
        d = p
        while d <= limit:
            powers.add(d)
            d *= p
    fewest = [0]
    ternary_sum = [0]
    for n in range(1, limit+1):
        fewest.append(1 + min(fewest[n-d] for d in powers if d <= n))
        ternary_sum.append(ternary_sum[n//3] + n % 3)
        by_split = min(e.bit_count() + ternary_sum[n-e] for e in range(n+1))
        assert by_split == fewest[n], n
    print(f"All {limit+1} digit-split costs match independent coin change.")


def digit_sum(n, p):
    total = 0
    while n:
        n, digit = divmod(n, p)
        total += digit
    return total


def check_complements():
    for prime in (2, 3, 5):
        for depth in range(1, 4):
            power = prime**depth
            for high in (2, 3, 7):
                for correction in range(power * high):
                    expected = ((prime-1) * depth - digit_sum(correction % power, prime)
                                + digit_sum(high-1-correction//power, prime))
                    assert digit_sum(power*high-1-correction, prime) == expected
    print("Digit complementation passes, including corrections larger than the suffix modulus.")


if __name__ == "__main__":
    check_factorial_constants()
    check_power_constant()
    check_small_powers()
    check_complements()
