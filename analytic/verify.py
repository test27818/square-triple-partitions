"""Finite identity checks for near-perfect.md and replacement.md, Python 3.10+.

Run python verify.py. Only the standard library is used. No asymptotic
estimate, in particular no determinant moment, is verified numerically.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd


def prime(x):
    return x > 1 and all(x % k for k in range(2, x) if k * k <= x)


def f(u):
    return F(4 if u % 2 else 6, 5)


def g(u):
    return F(7 if u % 2 else 3, 5)


def weight(h, v, j, odd):
    w = {(1, 1): 8, (1, 3): 8, (1, 2): 12, (0, 0): 12}.get(
        (h % 2, v % 4), 0
    )
    w = F(w, 5)
    for ell in odd:
        if h * v % ell != 0:
            if j % ell == 0:
                w *= F(ell, ell - 1)
            else:
                w *= F((ell - 1) ** 2 - ell, (ell - 1) * (ell - 2))
    return w


def check_local(d, odd):
    # Average over t only for J. The H and V marginals hold for each t.
    units = [t for t in range(d) if gcd(t, d) == 1]
    j_counts = Counter()
    for t in units:
        h_counts, v_counts = Counter(), Counter()
        for h, v in product(range(d), repeat=2):
            j = (t * t * h * v + 2 * t) % d
            w = weight(h, v, j, odd)
            h_counts[h] += w
            v_counts[v] += w
            j_counts[j] += w
        for u in range(d):
            assert h_counts[u] == d * g(u)
            assert v_counts[u] == d * f(u)
    for u in range(d):
        unadjusted = F(1)
        for ell in range(3, d + 1, 2):
            if d % ell == 0 and prime(ell) and ell not in odd:
                unadjusted *= 1 - F(1, ell) if u % ell == 0 else (
                    1 + F(1, ell * (ell - 1))
                )
        assert j_counts[u] == d * len(units) * f(u) * unadjusted
        assert 2 * f(u) + g(u) == 3


def check_congruences():
    cases, g2, zero = 0, 0, 0
    for z, k in product(range(1, 101), range(1, 91)):
        actual = [c for c in range(z) if (k * c + 2) % z == 0]
        common = gcd(z, k)
        if common > 2:
            assert not actual
            zero += 1
        else:
            m = z // common
            root = -(2 // common) * pow(k // common, -1, m) % m
            assert actual == list(range(root, z, m))
            g2 += common == 2
        cases += 1
    return cases, g2, zero


def check_output_classes():
    # y frequencies at d | Dpq are equivalently tested by y classes.
    cases = repeated = 0
    D = 12
    for q, P, p in product((5, 7), (17, 19), range(1, 16)):
        modulus = D * p * q
        actual, by_h = Counter(), Counter()
        for y in range(modulus):
            if (P * y - 2) % (p * q) == 0:
                c = (P * y - 2) // (p * q)
                actual[y] += weight(c, p * P, q * y, [3])
        t = q * pow(P, -1, D) % D
        for h in range(D):
            y = (2 + p * q * h) * pow(P, -1, modulus) % modulus
            by_h[y] += weight(h, p * P, t * t * h * p * P + 2 * t, [3])
        assert by_h == actual
        # The lifting in (15) remains valid when q divides p.
        for d in (1, 2, 5, 7, 8, 9, 10, 25, 49):
            reduced = d // gcd(d, q)
            if modulus % d == 0:
                assert D * p % reduced == 0
            if gcd(P, d) > 1:
                continue
            u = pow(P, -1, d)
            lifted = Counter()
            for h in range(d * D):
                y = (2 + p * q * h) * u % d
                lifted[y] += weight(h, p * P, t * t * h * p * P + 2 * t, [3])
            if modulus % d == 0:
                expected = Counter()
                for y, w in actual.items():
                    expected[y % d] += d * w
                assert lifted == expected
            else:
                shift = modulus * u % d
                assert all(lifted[y] == lifted[(y + shift) % d] for y in range(d))
                assert shift != 0
        cases += 1
        repeated += p % q == 0
    return cases, repeated


def check_extraction():
    # Compare complete signed coefficient vectors indexed by (m,y,c).
    # This tests arbitrary b_c including dependence on the marked primes.
    bands = ((5, 7), (11, 13))
    qs = (17, 19)
    labels = [a * b for a, b in product(*bands)]
    primes = sum(bands, ())
    D = 12
    m_range = [m for m in range(401, 541) if prime(m)]
    y_range = [y for y in range(300, 701) if all(y % ell for ell in primes)]
    direct, extracted = Counter(), Counter()
    for m, y in product(m_range, y_range):
        for q in qs:
            if (m * y - 2) % q:
                continue
            for c in range(1, 101):
                if (m * y - 2) % (q * c):
                    continue
                p = (m * y - 2) // (q * c)
                count = 1
                for band in bands:
                    count *= sum(p % ell == 0 for ell in band)
                if count:
                    key = (m, y, c, q, gcd(p, D))
                    direct[key] += count
        for a in labels:
            if (m * y - 2) % a:
                continue
            h = (m * y - 2) // a
            for c, q in product(range(1, 101), qs):
                if h % (c * q) == 0:
                    d = h // (c * q)
                    key = (m, y, c, q, gcd(d, D))
                    extracted[key] += 1
    assert direct == extracted and direct
    assert any(any(c % ell == 0 for ell in primes) for _, _, c, _, _ in direct)
    return len(direct), sum(direct.values())


if __name__ == "__main__":
    for d, odd in [(4, []), (16, []), (36, [3]), (60, [3, 5]), (60, [3])]:
        check_local(d, odd)
        print("local:", d, odd, "OK")
    print("congruences (total, gcd=2, gcd>2):", check_congruences())
    print("output classes (total, q divides p):", check_output_classes())
    print("marking (keys, multiplicity):", check_extraction())
