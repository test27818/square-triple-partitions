"""Recheck finite identities and numerical margins in the three proofs.

Run with Python 3.10 or later. No external libraries or data are needed.
This verifies the displayed finite checks only, not asymptotic estimates.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, isqrt, prod


def logs(x):
    """Rational enclosure of log(x) for 1 <= x <= 2."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    m = 24
    lo = 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(m))
    hi = lo + 2 * z ** (2 * m + 1) / ((2 * m + 1) * (1 - z * z))
    return lo, hi


def check_density():
    a, b = F(25001, 100000), F(49999, 100000)
    lo, hi = logs(b / a)
    trip, _ = logs(F(333, 1000) / a)
    main = lo - hi * hi / 2 + trip**3 / 6
    assert main > F(456, 1000)
    j0, j1 = logs(F(2))
    upper = j1 * (j1 + F(4, 10000)) / 2
    for i in range(1, 5):
        j0, j1 = F(1, i) - j1, F(1, i) - j0
        upper -= j0 / (i * 2 ** (i + 1))
    assert upper < F(14781, 100000)
    second = lo - upper
    assert second > F(545, 1000) and main + second > F(1001, 1000)
    print("Odd density lower bounds", float(main), float(second), float(main + second))


def check_local():
    count = 0
    for q in [2, 4, 6, 8, 10, 12, 18, 24, 30, 36, 42, 48, 60, 72, 90, 120, 126, 150, 180]:
        odd = list(range(1, q, 2))
        units = [t for t in odd if gcd(t, q) == 1]
        primes = [
            p for p in range(3, q + 1, 2)
            if q % p == 0 and all(p % l for l in range(2, isqrt(p) + 1))
        ]
        weight = {
            b: prod(F(p * p, p * p - 1) if b % p else F(p, p + 1) for p in primes)
            for b in odd
        }
        assert sum(weight.values()) == len(odd)
        trans = {}
        for b in odd:
            freq = {a: 0 for a in odd}
            for c, t in product(odd, units):
                a = ((b * c - 2 * t) * pow(t * t, -1, q)) % q
                freq[a] += 1
                count += 1
            allowed = [a for a in odd if gcd(gcd(b, q), a) == 1]
            for a in odd:
                trans[b, a] = F(freq[a], len(units) * len(odd))
                assert trans[b, a] == (F(1, len(allowed)) if a in allowed else 0)
        for a, b in product(odd, repeat=2):
            assert weight[b] * trans[b, a] == weight[a] * trans[a, b]
    print("Odd local triples checked", count)


def check_cultivation():
    k = 0
    steps = [5] * 48 + [8, 3]
    for delta in steps:
        kp = k + delta
        z = 1000 - k
        a = 31 * z // 100
        b = 19 * z // 100
        assert 3 * a < z and 5 * b < z
        assert a + b <= 500 + delta - 1
        assert 2 * a + 3 * b - z > 12 * 11
        assert kp <= 500 - k
        assert delta + 1 < 11
        k = kp
    assert k == 251 and 5 * 147 < 752 and 7 * 102 < 752
    assert 3 * 147 + 4 * 102 - 752 == 97 > 24 * 3
    print("Cultivation steps checked", len(steps))


def check_uniform_kernel():
    for ell in range(3, 202, 2):
        if any(ell % r == 0 for r in range(2, isqrt(ell) + 1)):
            continue
        u = [F(ell-1, ell), F(1, ell)]
        sigma = [F(ell, ell+1), F(1, ell+1)]
        p = [u, [F(1), F(0)]]
        for i, j in product(range(2), repeat=2):
            val = sum(p[i][k] * p[k][j] for k in range(2)) / sigma[j]
            assert val >= 1 - F(1, ell**2)
        for j in range(2):
            val = sum(u[k] * p[k][j] for k in range(2)) / sigma[j]
            assert val == (1 - F(1, ell**2) if j else 1 + F(1, ell**3))
    print("Uniform Markov inequalities checked through odd primes <= 201")


def check_legal():
    checked = 0
    for k, z, d in product(range(1, 13), range(3, 60), [3, 5, 7, 11, 13]):
        if gcd(k, z) > 1 or gcd(d, k * z) > 1:
            continue
        c = 2 * pow(k * d, -1, z) % z + z
        y = (k * d * c - 2) // z
        assert k * d * c - 2 == z * y and gcd(y, d) == 1
        assert (k * z) * (d * y) * c + 1 == (z * y + 1) ** 2
        checked += 1
    print("Cultivation identities checked", checked)


def check_grid():
    checked = 0
    for offsets in product([-1, 0, 1], repeat=4):
        i, a, b, c = [z + s for z, s in zip([4090, 3940, 4000, 4060], offsets)]
        j, k = i + b - c, i + a - c
        assert len({i, j, k, a, b, c}) == 6
        assert i + a + b == j + a + c == k + b + c
        assert 11000 < i + a + b < 13000 and 23000 < i + j + k + a + b + c < 25500
        assert 2 * (i + a + b) == (j + c) + (k + c) + a + b
        # The missing i,a,b can be recovered from the other three and the total.
        total = i + j + k + a + b + c
        i2 = (j + c) + (k + c) - (total - j - k - c)
        assert (i, a, b) == (i2, k + c - i2, j + c - i2)
        checked += 1
    a, b, c, ab, ac, bc = 3, 5, 7, 11, 13, 17
    h = a * b * c * ab * ac * bc
    m, d = 19, 23
    x = -2 * pow(h * m, -1, d) % d + d
    e = (x * h * m + 2) // d
    assert d * e == x * h * m + 2
    for p in (a * ab * ac, b * ab * bc, c * ac * bc):
        left, right = d * p, e * m * (h // p)
        assert len({x, left, right}) == 3
        assert x * left * right + 1 == (d * e - 1) ** 2
    print("Grid identities checked", checked, "and three legal interpretations")


def check_sieve():
    assert F(68, 100000) < F(1, 1000)
    assert 2 * 30900 + 3 * 19000 - 100355 > 12 * 1500
    assert 75005 - 4 * 25001 + 2 * (3 * 25021 - 75001) < -24000
    # e < 3, and ratios of successive even terms past 32 are at most 1/64.
    assert F(16, 33 * 34) < F(1, 64)
    assert 3**8 * F(4**32, factorial(32)) * F(64, 63) < F(1, 2)
    checked = 0
    for ns in product(range(15), repeat=3):
        levels = [2, 4, 6]
        uppers = [sum((-1)**i * comb(n, i) for i in range(k + 1))
                  for n, k in zip(ns, levels)]
        errors = [comb(n, k) for n, k in zip(ns, levels)]
        lower = prod(uppers) - sum(errors[i] * prod(uppers[:i] + uppers[i + 1:])
                                   for i in range(3))
        assert lower <= int(not any(ns)) <= prod(uppers)
        checked += 1
    print("Sieve identities checked", checked)


if __name__ == "__main__":
    check_cultivation()
    check_uniform_kernel()
    check_legal()
    check_density()
    check_local()
    check_grid()
    check_sieve()
    print("All finite consistency checks passed.")
