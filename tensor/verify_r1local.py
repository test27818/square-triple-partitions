"""Enumerate the local weights exactly, using integers throughout."""
from math import gcd, lcm


def verify(d):
    assert d % 4 == 0
    units = [t for t in range(d) if gcd(t, d) == 1]
    primes = [p for p in range(3, d + 1, 2) if d % p == 0 and
              all(p % j for j in range(2, p))]
    den = 5
    for p in primes:
        den *= (p - 1) * (p - 2)

    def w(a, c, b):
        if a % 2 and c % 2:
            cost = 8
        elif (a % 2 and c % 4 == 2) or (a % 2 == 0 and c % 4 == 0):
            cost = 12
        else:
            return 0
        for p in primes:
            if a * c % p == 0:
                cost *= (p - 1) * (p - 2)
            elif b % p == 0:
                cost *= p * (p - 2)
            else:
                cost *= (p - 1) ** 2 - p
        return cost

    count_b = [0] * d
    for t in units:
        count_a = [0] * d
        count_c = [0] * d
        for a in range(d):
            for c in range(d):
                b = (t*t*a*c + 2*t) % d
                weight = w(a, c, b)
                count_a[a] += weight
                count_b[b] += weight
                count_c[c] += weight
        for x in range(d):
            assert 5 * count_a[x] == d * den * (7 if x % 2 else 3)
            assert 5 * count_c[x] == d * den * (4 if x % 2 else 6)
    for x in range(d):
        assert 5 * count_b[x] == d * den * len(units) * (4 if x % 2 else 6)
    print("OK", d, "states", len(units) * d * d)


if __name__ == "__main__":
    for modulus in (4, 8, 12, 16, 20, 28, 32, 36, 60, 84, 108, 120, 180, 240):
        verify(modulus)
