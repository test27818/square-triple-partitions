"""Certified rational upper sums for the excess-degree integral in bulk.md.

Run with Python 3.10+. No third-party modules are used. The decimal display
rounds outwards and the final comparison uses only fractions.
"""
from fractions import Fraction as F


def log_bounds(x, k=13):
    """Bound log(x) from the positive series 2*atanh((x-1)/(x+1))."""
    assert 1 <= x <= 3
    r = (x - 1) / (x + 1)
    s = 2 * sum(r ** (2 * j + 1) / (2 * j + 1) for j in range(k))
    return s, s + 2 * r ** (2 * k + 1) / ((2 * k + 1) * (1 - r * r))


def ceil_to(x, d=10**13):
    return F(-(-x * d // 1), d)


def floor_to(x, d=10**13):
    return -ceil_to(-x, d)


def upper_sums(m):
    a = F(1, 6)
    b = F(3, 4)
    threshold = F(7, 2) + F(8, 3) * a * a
    giant_lower = (1 - b * b) / 2 - 2 * b * (1 - b) + (
        b * b - a * a
    ) * log_bounds(1 / b)[0]
    total = F(0)
    for j in range(-m, m):
        l = b + j * a / m
        r = l + a / m
        rho = 1 - log_bounds(max(F(1), 4 * (1 - r)))[0]
        density = (int(j < 0) + log_bounds(4 * r - 1)[1]) / l
        density += F(16, 3) * max(r - b, 0) ** 2
        radius = a * a - min(abs(l - b), abs(r - b)) ** 2
        assert 0 <= rho <= 1 and density >= 0 and radius >= 0
        total += ceil_to(rho * density * radius * a / m)
    excess = F(8, 3) * (F(1, 32) - a * a - giant_lower + total)
    coverage = (3 - 3 * excess) / threshold
    return ceil_to(total), ceil_to(excess), floor_to(coverage)


if __name__ == "__main__":
    for m in (4, 32, 512):
        integral, excess, coverage = upper_sums(m)
        print(f"{m=:>4}  I <= {float(integral):.13f}   "
              f"E <= {float(excess):.13f}   coverage >= {float(coverage):.13f}")
    assert coverage > F(2017, 2500)
