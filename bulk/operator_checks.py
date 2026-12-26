"""Exact finite checks for operator_review.md, Python 3.10+, no packages."""
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial, comb, gcd, isqrt
from collections import defaultdict

V = F(7, 10)
RHO = F(3, 4)
V0 = 16
LIMIT = 5
SHIFTS = (1, 2, -2)


def inventories(n):
    return [a for a in product(range(LIMIT + 1), repeat=n) if sum(a) <= LIMIT]


def mass(a, weights):
    ans = F(1)
    for count, w in zip(a, weights):
        ans *= w ** count / factorial(count)
    return ans


def ghost(a, q, adjoint):
    # Coordinates 0,1 hit and coordinate 2 misses. 0 and 2 have the same prime.
    rates = (F(2, 13), F(3, 17))
    delta = 1 - q
    dele = -delta / RHO * (V if adjoint else 1)
    add = -delta / RHO * (1 if adjoint else V)
    surv = q / (RHO * RHO)
    trans = defaultdict(F)
    total = F(0)
    for d0, d1 in product(range(a[0] + 1), range(a[1] + 1)):
        h0, h1 = a[0] - d0, a[1] - d1
        pref = (comb(a[0], d0) * comb(a[1], d1) * dele ** (d0 + d1)
                * surv ** (h0 + h1))
        for n0, n1 in product(range(LIMIT + 1), repeat=2):
            b = (h0 + n0, h1 + n1, a[2])
            if sum(b) > LIMIT:
                continue
            c = pref * add ** (n0 + n1) * mass((n0, n1), rates)
            trans[b] += c
            total += abs(c) * F(V0) ** (sum(b) - sum(a))
    ratio = surv + abs(dele) / V0
    assert ratio < 1
    u = V0 * abs(add) * sum(rates)
    # Replacing exp(u) by its partial sum is valid here since births <= LIMIT.
    upper = ratio ** (a[0] + a[1]) * sum(
        u ** i / factorial(i) for i in range(LIMIT + 1))
    assert total <= upper
    return trans


def check_ghost():
    weights = (F(2, 13), F(3, 17), F(2, 13))
    states = inventories(3)
    count = 0
    for q in (F(1, 4), F(1, 2)):
        K = {s: ghost(s, q, False) for s in states}
        Kstar = {s: ghost(s, q, True) for s in states}
        for a, b in product(states, repeat=2):
            assert mass(a, weights) * K[a][b] == mass(b, weights) * Kstar[b][a]
            count += 1
    print("ghost adjoint identities:", count, "weighted bounds:", 4 * len(states))


def check_edge():
    # Source basis z=(1,0), w=(0,1). Target is (1,j).
    # Group has one shared prime D. Particles are
    # (b,source), (a,target), (D,both), (b,target).
    D, b, a = 11, 5, 7
    nu = {5: F(2, 13), 7: F(3, 17), 11: F(1, 19)}
    weights = (nu[b], nu[a], nu[D], nu[b])
    count = 0
    for s in SHIFTS:
        j = s * D * (b - a)
        assert j % D == 0 and j % b != 0 and j % a != 0
        for old in inventories(4):
            for store, promote in product((0, 1), repeat=2):
                if promote and not old[1]:
                    continue
                new = (old[0] + store, old[1] - promote, old[2], old[3])
                if sum(new) > LIMIT:
                    continue
                damping = RHO ** (old[0] + old[2] + new[1] + new[2] + new[3])
                forward = (old[1] / V if promote else nu[a]) * damping
                # The 1/V on a forward retrieval remains on the reversed store.
                back = (new[0] if store else nu[b]) * V ** (-promote) * damping
                assert (mass(old, weights) * nu[b] * forward ==
                        mass(new, weights) * nu[a] * back)
                count += 1
    print("edge adjoints with repeated indexed particles:", count)


def distance_num(k, m):
    return min(k % m, (-k) % m)


def check_phases():
    first, second = (3, 5), (7, 11)
    source = 3 * 5 * 7 * 11
    pstar = 10007
    assert all(pstar % i for i in range(2, isqrt(pstar) + 1))
    B = 10009
    total = {s: 0 for s in SHIFTS}
    lines = 0
    for I, Z_values, Tfresh in [((2,), (1,), 13), ((1, 2), (13, 17), 1)]:
        prod = {d * e * z for d, e, z in product(first, second, Z_values)}
        assert len(prod) == 4 * len(Z_values)
        for s in SHIFTS:
            for num in range(1, B, 97):
                if any(distance_num(s * Tfresh * (a - b) * num, B) * pstar <= 100 * B
                       for a, b in combinations(prod, 2)):
                    continue
                hit = {}
                for x in prod:
                    D = gcd(source, x)
                    assert D in {d * e for d, e in product(first, second)}
                    assert x // D in Z_values
                    j = s * (source - x * pstar * Tfresh)
                    assert j % pstar == s * source % pstar != 0
                    lo = -((16 * B + j * num) // B)
                    hi = (16 * B - j * num) // B
                    assert hi - lo + 1 <= 33
                    for u in range(lo, hi + 1):
                        # u/j is a coordinate for the projective line.
                        index = u * pow(j, -1, pstar) % pstar
                        assert hit.setdefault(index, x) == x
                        assert (distance_num(s * x * Tfresh * num * pstar
                                             - s * source * num - u * B, B * pstar)
                                <= 16 * B)
                        lines += 1
                total[s] += 1
    assert min(total.values()) > 100
    print("separated fresh-draw samples:", total, "possible line hits:", lines)


def bezout(a, b):
    if b == 0:
        return (1 if a > 0 else -1, 0)
    x, y = bezout(b, a % b)
    return y, x - (a // b) * y


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def check_lattices():
    tested = 0
    projected = 0
    line_tests = 0
    for Y, D, r in product([64, 125, 216, 343], [3, 5, 7, 15], range(1, 1009, 83)):
        u = D * r
        Q = 1009
        if any(distance_num(l * u, Q) ** 10 * Y ** 7 <= Q ** 10
               for l in range(1, Y + 1) if l ** 5 <= Y):
            continue
        # The vector (1,0) has length one, so |l|<=Y is exhaustive.
        def dot(a, b):
            return ((a[0] * Q + a[1] * u) * (b[0] * Q + b[1] * u) * Y * Y
                    + a[1] * b[1] * Q * Q)
        candidates = [(1, 0)]
        for l in range(1, Y + 1):
            h = -(l * u) // Q
            candidates.extend([(h, l), (h + 1, l)])
        a = min(candidates, key=lambda x: dot(x, x))
        assert gcd(*a) == 1
        lam2 = F(dot(a, a), Q ** 2 * Y ** 2)
        assert lam2 ** 5 * Y ** 8 >= 1 and lam2 * Y <= 4
        s, t = bezout(*a)
        b = (-t, s)
        assert det(a, b) == 1
        k = round(F(dot(a, b), dot(a, a)))
        b = b[0] - k * a[0], b[1] - k * a[1]
        assert det(a, b) == 1 and 2 * abs(dot(a, b)) <= dot(a, a)
        # Check the bounded image region of (10) with bound 2 for the first coordinate.
        for l in range(-Y, Y + 1):
            h0 = -(l * u) // Q
            for h in range(h0 - 2, h0 + 4):
                if abs(h * Q + l * u) > 2 * Q:
                    continue
                i, j = det((h, l), b), det(a, (h, l))
                assert i * i * lam2 <= 81
                assert j * j <= 9 * Y * Y * lam2
                assert (a[0] * i + b[0] * j, a[1] * i + b[1] * j) == (h, l)
                projected += 1
        # Work in the original coordinates after replacing l by D*l.
        aa, bb = (a[0], D * a[1]), (b[0], D * b[1])
        assert det(aa, bb) == D
        A = isqrt(int(1 / lam2)) + 1
        B = isqrt(int(Y * Y * lam2)) + 1
        for p in (7, 11, 13, 17):
            if D % p == 0:
                continue
            counts = [0] * (p + 1)
            zeros = 0
            for i, j in product(range(-A, A + 1), range(-B, B + 1)):
                x = (aa[0] * i + bb[0] * j) % p
                y = (aa[1] * i + bb[1] * j) % p
                if x == y == 0:
                    zeros += 1
                else:
                    index = y * pow(x, -1, p) % p if x else p
                    counts[index] += 1
            assert ((zeros + max(counts)) * p <=
                    (2*A+1) * (2*B+1) + p * max(2*A+1, 2*B+1))
            line_tests += p + 1
        tested += 1
    assert tested > 100
    print("good lattices:", tested, "integer coordinates:", projected,
          "projective lines:", line_tests)


def check_compression():
    # A finite test of the product-axis compression for every shifted pair
    # against a nonconstant convolution kernel with an extra determinant term.
    test = dict(enumerate([7, -5, 13, 16, 9], start=-2))
    total = 0
    for s in SHIFTS:
        lifted = {s * k: v for k, v in test.items()}
        for t, b in product(range(-20, 21), range(-6, 7)):
            def kernel(j):
                return (j*j + 3*j - 4) % 17
            whole = sum(v * kernel(t - s * b + k) for k, v in lifted.items())
            target = sum(v * kernel(t - s * (b - a)) for a, v in test.items())
            assert whole == target
            total += 1
    print("shifted compression identities:", total)


if __name__ == "__main__":
    check_ghost()
    check_edge()
    check_phases()
    check_lattices()
    check_compression()
