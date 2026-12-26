"""Finite regressions for factor_array.md. Only Python 3 standard library is required."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd

SIGNS = tuple(s for s in product((1, -1), repeat=3) if len(set(s)) == 2)
WEIGHTS = {(0, 0): 12, (1, 1): 12, (1, 2): 5, (2, 1): 2, (3, 0): 1}


def real_cells(m):
    """Exact weights in units of 1/(12*M^3), using max |u| = sum |u| / 2."""
    M = m * 2 + 1
    seen = Counter()
    swaps = Counter()
    min_mass = None
    for i in range(-m, m + 1):
        for j in range(-m, m + 1):
            for d in (-1, 0, 1):
                k = d - i - j
                if abs(k) > m:
                    continue
                # Integral of |r+s| over two bin offsets times 24.
                # For sum d=0 use area 3/4, for |d|=1 use area 1/8.
                def integ(r):
                    if not r:
                        return 4 if d == 0 else 1
                    return 18 * abs(r) if not d else 3 * abs(r) - (d if r > 0 else -d)

                w = sum(integ(r) for r in (i, j, k))
                assert w > 0
                min_mass = w if min_mass is None else min(min_mass, w)
                seen[i] += w
                swaps[i, j] += w
    assert all(seen[i] == 12 * M**2 for i in range(-m, m + 1))
    assert all(v == swaps[j, i] and v <= 24 * M for (i, j), v in swaps.items())
    print("real", M, "min mass numerator", min_mass, "over", 12 * M**3)


def val(x, p, a):
    v = 0
    while v < a and x % p == 0:
        v += 1
        x //= p
    return v


def possible(sign, v, prime):
    top = sum(x for x, s in zip(v, sign) if s == -1)
    bottom = sum(v) - top
    if prime == 2:
        return (top == bottom == 0) or (min(top, bottom) == 1 and max(top, bottom) >= 2)
    return min(top, bottom) == 0


def two_state_kernel():
    states = list(product((1, -1), range(3)))
    edge = Counter()
    for (b, c), w in WEIGHTS.items():
        triples = [h for h in product(range(3), repeat=3) if h.count(1) == b and h.count(2) == c]
        for h in triples:
            signs = [s for s in SIGNS if possible(s, h, 2)]
            for s in signs:
                edge[tuple(zip(s, h))] += F(w, 32 * len(triples) * len(signs))
    assert sum(edge.values()) == 1
    kernel = Counter()
    for (i, j, k), v in edge.items():
        assert all(edge[t] == v for t in ((j, k, i), (k, j, i), (i, k, j)))
        kernel[i, j] += v / (F(1, 4) if i[1] == 0 else F(1, 8))
    assert all(sum(kernel[i, j] for j in states) == 1 for i in states)

    def rank(matrix):
        a = [row[:] for row in matrix]
        r = 0
        for j in range(len(a[0])):
            t = next((i for i in range(r, len(a)) if a[i][j]), None)
            if t is None:
                continue
            a[r], a[t] = a[t], a[r]
            a[r] = [x / a[r][j] for x in a[r]]
            for i in range(r + 1, len(a)):
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[r])]
            r += 1
        return r

    assert rank([[F(i == j) + 2*kernel[i, j] for j in states] for i in states]) == 6
    assert rank([[F(i == j) - kernel[i, j] for j in states] for i in states]) == 5
    print("two-adic states", states, "ordered support", len(edge))
    for i in states:
        print("  ", " ".join(str(kernel[i, j]) for j in states))


def all_lifts(p, a):
    """For every compatible fixed valuation pattern, verify any two columns are uniform."""
    q = p**a
    units = [x for x in range(q) if x % p]
    vs = [val(x, p, a) for x in range(q)]
    counts = Counter(vs)
    total = 0
    patterns = 0
    for sign in SIGNS:
        singleton = next(i for i in range(3) if sign.count(sign[i]) == 1)
        left, right = [i for i in range(3) if i != singleton]
        tally = defaultdict(Counter)
        x = [0, 0, 0]
        for u in product(units, repeat=3):
            inv = pow(u[left] * u[right], -1, q)
            for b, c in product(range(q), repeat=2):
                x[left], x[right] = b, c
                x[singleton] = (u[singleton] * b * c - sign[singleton] * 2) * inv % q
                v = tuple(vs[t] for t in x)
                tally[v][u[0], u[1], x[0], x[1]] += 1
                total += 1
        expected = {v for v in product(range(a + 1), repeat=3) if possible(sign, v, p)}
        assert set(tally) == expected, (p, a, sign, set(tally) ^ expected)
        patterns += len(tally)
        for v, pairs in tally.items():
            assert len(pairs) == len(units)**2 * counts[v[0]] * counts[v[1]]
            assert len(set(pairs.values())) == 1
    print("local", q, "patterns", patterns, "admissible lifts", total)


def test_bias(ell, a):
    """The special-prime bounds, including maximal quadratic-character bias."""
    q = ell**a
    for quadratic in (1, -1):
        p2s = [x for x in range(q) if pow(x, (ell - 1) // 2, ell) == quadratic % ell]
        for p1, p3 in product((1, 2), repeat=2):
            if gcd(p1 * p3, q) != 1:
                continue
            one = Counter()
            for x1 in range(q):
                values = Counter((2 + p3 * x1 * x2) * pow(p1 * p2, -1, q) % q
                                 for p2 in p2s for x2 in range(q))
                one.update(values)
                assert max(values.values()) <= 3 * len(p2s)
                if x1 % ell:
                    assert len(values) == q and set(values.values()) == {len(p2s)}
            expected = q * len(p2s)
            assert all(abs(one[x] - expected) * ell <= 2 * expected for x in range(q))
    print("special", q, "OK")


def test_corrections(q):
    """Both signs and every unit class, including restricted prime supports."""
    units = [i for i in range(q) if gcd(i, q) == 1]
    for p in units:
        for x in range(q):
            assert (p * (2 * pow(p, -1, q)) - x * 0 - 2) % q == 0
            assert (x * 0 - p * (-2 * pow(p, -1, q)) - 2) % q == 0
        assert (p * 0 - 1 * (-2) - 2) % q == 0
        assert (1 * 2 - p * 0 - 2) % q == 0
    print("corrections", q, "units", len(units))


if __name__ == "__main__":
    for m in (0, 1, 2, 4, 7, 20, 50):
        real_cells(m)
    two_state_kernel()
    for prime, exponent in ((2, 2), (2, 3), (3, 1), (3, 2), (5, 1), (7, 1)):
        all_lifts(prime, exponent)
    for ell, a in ((3, 1), (5, 1), (7, 2), (11, 1), (17, 1)):
        test_bias(ell, a)
    for q in (4, 12, 36, 64, 180, 420):
        test_corrections(q)
    print("All checks passed.")
