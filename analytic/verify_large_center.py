"""Exact finite tests for large_center.md. Python 3.10+, standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt


def isprime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def w(ell, h):
    if ell == 2:
        return F(8, 5) if h % 2 else F(0)
    return (
        F(ell - 1, ell) if h % ell == 0
        else F((ell - 1)**2, ell * (ell - 2))
    )


def unadjusted(ell, c):
    if c % ell == 0:
        return F(ell, ell - 1)
    return 1 + F(1, ell * (ell - 1))


def check_local():
    checks = 0
    for ell in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        theta = []
        for c in range(ell):
            avg = raw = 0
            for p in range(ell):
                row = 0
                for q in range(ell):
                    h = p * q * c
                    norm = F(ell, ell - 1) if (h + 2) % ell else F(0)
                    row += norm * w(ell, h)
                    raw += norm
                    checks += 1
                if ell > 2:
                    assert row == ell
                avg += row
            if ell == 2:
                assert avg / ell**2 == F(4 * (c % 2), 5)
            else:
                expected = unadjusted(ell, c)
                multiplier = 1 + F((ell - 1) * (c % ell == 0), ell**2 - ell + 1)
                assert avg == ell**2
                assert raw / ell**2 == expected
                assert expected == (1 + F(1, ell * (ell - 1))) * multiplier
                theta.append(expected - 1)
        if theta:
            assert sum(theta) / ell == F(1, ell * (ell - 1)) + F(1, ell**2)
    return checks


def check_low_modes():
    # A full interval for p and q modulo 60, and for c modulo 60*61.
    # This checks each c-residue separately, hence every frequency of order |60.
    period, prime = 60, 61
    norm = F(30, 8)
    total = Counter()
    n = shared = 0
    for p, q in product(range(1, period + 1, 2), repeat=2):
        k = p * q
        c0 = (-2 * pow(k, -1, prime)) % prime
        for c in range(c0, prime * period + 1, prime):
            h = k * c
            y = (h + 2) // prime
            assert y * prime == h + 2
            # Bonferroni through degree 2 on primes 2,3,5.
            div = sum(y % ell == 0 for ell in (2, 3, 5))
            truncated = 1 - div + div * (div - 1) // 2
            local = w(2, h) * w(3, h)
            assert truncated * local == (gcd(y, 30) == 1) * local
            total[c % period] += local * truncated * norm
            n += 1
            shared += gcd(p, q) > 1
    # Even p or q automatically has zero weight and was skipped above.
    for h in range(period):
        assert total[h] / period**2 == F(4 * (h % 2), 5) * unadjusted(5, h)
    return n, shared


def divisors_up_to(n, bound):
    return (i for i in range(1, bound + 1) if n % i == 0)


def check_marks():
    # Verify the coefficient vectors before arbitrary signs b_c. In particular,
    # a mark occurring already in p or c does not need to be excluded.
    bands = ((5, 7), (11, 13))
    marks = [u * v for u, v in product(*bands)]
    raw, extracted = Counter(), Counter()
    for prime in (101, 103, 107, 109):
        for y in range(151, 3001, 2):
            if gcd(y, 2 * 3 * 5 * 7 * 11 * 13) > 1:
                continue
            n = prime * y - 2
            for p in divisors_up_to(n, 31):
                for c in divisors_up_to(n // p, 79):
                    q = n // (p * c)
                    i, j = [sum(q % l == 0 for l in band) for band in bands]
                    if i * j:
                        raw[prime, y, p, c] += i * j * w(2, n) * w(3, n)
            for a in marks:
                if n % a:
                    continue
                h = n // a
                for p in divisors_up_to(h, 31):
                    for c in divisors_up_to(h // p, 79):
                        extracted[prime, y, p, c] += w(2, h) * w(3, h)
    assert raw and raw == extracted
    collisions = sum(
        gcd(5 * 7 * 11 * 13, gcd(p * c, (P * y - 2) // (p * c))) > 1
        for P, y, p, c in raw
    )
    assert collisions > 0
    assert any(isprime(y) for _, y, _, _ in raw)
    assert any(not isprime(y) for _, y, _, _ in raw)
    return len(raw), collisions


if __name__ == "__main__":
    print("local triples:", check_local())
    print("center CRT (total, noncoprime p and q):", check_low_modes())
    print("mark extraction (keys, marks shared with p or c):", check_marks())
