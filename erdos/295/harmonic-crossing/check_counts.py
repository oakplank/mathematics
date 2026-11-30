"""Controls for the leading constant in the harmonic-start count."""
from decimal import Decimal as D, getcontext

from check import cf, e_digit

getcontext().prec = 45
e = D(1).exp()
a = (e - 1 / e) / 6


def check_midpoints():
    # Directly sum harmonic fractions. The recurrence gives p/q, independently
    # of the midpoint expansion used to predict the signed scaled error.
    for j, g in ((3, 1), (3, 3), (5, 1), (5, 3)):
        r = 3 * j - 2
        p_q = cf([e_digit(i) for i in range(r + 1)])
        p, q = p_q.as_integer_ratio()
        n = (g * q + 1) // 2
        end = (g * p - 1) // 2
        delta = sum(1 / D(i) for i in range(n, end + 1)) - 1
        scaled = 4 * e * n * n * delta
        predicted = g * g * (D(p) / q - e) * q * q - a
        assert abs(scaled - predicted) < D(1) / n
        assert scaled * predicted > 0
        print(f"N={n:6}, L={end:6}, direct={scaled:.7f}, predicted={predicted:.7f}")


def check_model():
    # Count J directly on both sides of B*g^2. This only checks the reduced
    # model, whereas the preceding controls check actual harmonic sums.
    G = 40001
    width_factor = D("0.85")
    for gamma in (D("-0.4"), D(0), D("0.3")):
        total = positive = 0
        for g in range(1, G + 1, 2):
            midpoint = D(g * g) / a
            radius = width_factor * D(g) ** (-gamma)
            lo = int(((midpoint - radius - 3) / 4).to_integral_value(rounding="ROUND_CEILING"))
            hi = int(((midpoint + radius - 3) / 4).to_integral_value(rounding="ROUND_FLOOR"))
            mid = int(((midpoint - 3) / 4).to_integral_value(rounding="ROUND_FLOOR"))
            total += max(0, hi - lo + 1)
            positive += max(0, min(mid, hi) - lo + 1)
        expected = width_factor * D(G) ** (1 - gamma) / (4 * (1 - gamma))
        print(f"gamma={gamma}, positive={positive}, negative={total-positive}, predicted total={expected:.1f}")


if __name__ == "__main__":
    check_midpoints()
    check_model()
