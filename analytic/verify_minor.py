"""Finite exact tests for unrestricted_minor.md. Python 3.10+. No imports outside stdlib.

Tests the signs of the determinant and Fourier shift, cross-coprimality,
and the auxiliary-list support. Does not test the asymptotic moment bound.
"""

from collections import defaultdict
from itertools import product
from math import gcd


def test_determinants():
    bands = ((3, 5, 7), (11, 13, 17))
    labels = [p * q for p, q in product(*bands)]
    rough = (19, 23, 29, 31)
    seconds = tuple(range(32, 136))
    good = bad = zero = raw = pads = overlaps = 0
    for a, b in product(labels, repeat=2):
        if gcd(a, b) != 1:
            continue
        d = next(label for label in labels if gcd(label, a * b) == 1)
        for k, r, n in product(rough, rough, seconds):
            # Bkn-Ars=2(A-B)  iff  kn+2=Ah, rs+2=Bh.
            left = b * k * n
            for s in seconds:
                t = left - a * r * s
                common = (
                    (k*n + 2) % a == 0 and (r*s+2) % b == 0
                    and (k*n+2) // a == (r*s+2) // b
                )
                assert common == (t == 2 * (a-b))
                if common:
                    assert gcd(a, n) == gcd(b, s) == 1
                    raw += 1
                if abs(t) > 800:
                    continue
                if t == 0:
                    assert s % b == 0
                    zero += 1
                if gcd(a, n) != 1 or gcd(b, s) != 1:
                    bad += 1
                    continue
                if not 0 < abs(t) < 19:
                    continue
                good += 1
                primitive = gcd(d*b*k, s) == gcd(d*a*r, n) == 1
                assert primitive == (gcd(d, n*s) == 1)
                if primitive:
                    pads += 1
                else:
                    overlaps += 1
    assert min(raw, good, bad, zero, pads, overlaps) > 0
    return raw, good, bad, zero, pads, overlaps


def test_fourier():
    # Represent the factors exp(2 pi i j / m) by formal powers of a root
    # with z^m=1. Products and sums of Gaussian integers are exact here.
    modulus = 43
    eta = {33: 1 + 2j, 39: 3 - 1j, 55: -2 + 3j}
    alpha = {19: 1 - 1j, 23: 2 + 1j}
    beta = {n: (n % 3 - 1) + (n % 7 - 2) * 1j for n in range(30, 44)}
    tuples = list(product(eta, alpha, beta))
    for theta, freq in [(1, 0), (0, 7), (-3, 5), (11, -2)]:
        raw = defaultdict(complex)
        for (b, k, n), (a, r, s) in product(tuples, repeat=2):
            t = b*k*n-a*r*s
            h = (theta * (t+2*b-2*a) + freq * t) % modulus
            raw[h] += (
                eta[a] * eta[b].conjugate() * alpha[k]
                * alpha[r].conjugate() * beta[n] * beta[s].conjugate()
            )
        vector = defaultdict(complex)
        for b, k, n in tuples:
            h = ((theta + freq)*b*k*n + 2*theta*b) % modulus
            vector[h] += eta[b].conjugate()*alpha[k]*beta[n]
        expanded = defaultdict(complex)
        for i, j in product(vector, repeat=2):
            expanded[(i-j) % modulus] += vector[i]*vector[j].conjugate()
        assert all(raw[i] == expanded[i] for i in range(modulus))
    return 4, modulus


if __name__ == "__main__":
    print("raw, good, cross-bad, zero, primitive pads, bad pads:", test_determinants())
    print("Fourier identities (shifts, residues):", test_fourier())
