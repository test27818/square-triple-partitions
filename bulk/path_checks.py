"""Finite exact cross-check of whole marked closed paths.

An independent calculation compares a direct product of projective-line
averages with a state recursion on globally distinct births. The sample
is deliberately finite. It tests the algebra of the operators, not any
asymptotic norm or root equidistribution claim.
"""
from fractions import Fraction as R
from itertools import combinations
from functools import lru_cache

PRIMES = (3, 5, 7, 11)
ACTIVE = tuple(combinations(PRIMES, 2))
V = sum(R(1, p) for p in PRIMES)
Q = R(9, 16)
ROOT_Q = R(3, 4)
RHO = R(9, 10)
assert RHO * RHO > ROOT_Q and ROOT_Q * ROOT_Q == Q


def subsets(seq):
    for k in range(len(seq) + 1):
        yield from combinations(seq, k)


def run(shift, N):
    assert N >= 2 and N % 2 == 0
    q = [ROOT_Q] + [Q] * (N - 1) + [ROOT_Q]
    eta = [1 - z for z in q]
    base = {p: 1 - sum(eta)/(p+1) for p in PRIMES}
    nu = {p: 1/(V*(p+1)*base[p]) for p in PRIMES}
    baseline = R(1)
    for p in PRIMES:
        baseline *= base[p]

    @lru_cache(None)
    def transitions(pair):
        # Each pair is an unordered active list: the numerical omission
        # has weight 1/2, irrespective of the target's slot permutation.
        result = []
        for keep in pair:
            out = next(t for t in pair if t != keep)
            for incoming in PRIMES:
                if incoming in pair:
                    continue
                new = tuple(sorted((keep, incoming)))
                # Translation on vectors (1,z). The raw and two additional
                # signed entries are invariant under reversing the edge.
                for t in [shift * (out - incoming), -1, 1]:
                    a = R(int(t == shift * (out - incoming)))
                    a += R((out + incoming + keep) % 5 - 2, 19)
                    if not a:
                        continue
                    result.append((new, out, incoming, keep*t, a / 2))
        return result

    # Method I. Enumerate every closed position path. For each of the four
    # primes average directly over the p+1 projective lines. A visited z
    # gives line [1:z], never the additional vertical line.
    path_count = 0
    viable_count = 0
    crosses = 0
    signed_count = 0

    @lru_cache(None)
    def line_average(p, visits, positions):
        total = R(0)
        for anchor in range(p+1):
            term = R(1)
            for j in range(N+1):
                hit = positions[j] % p == anchor
                if visits[j] and not hit:
                    term = R(0)
                    break
                if not visits[j] and hit:
                    term *= q[j]
            total += term
        return total / (p + 1)

    def direct(pos, pairs, weight):
        nonlocal path_count, viable_count, crosses, signed_count
        if len(pos) == N+1:
            assert pos[-1] == 0
            path_count += 1
            total = weight
            reentry = False
            for p in PRIMES:
                flags = tuple(p in s for s in pairs)
                total *= line_average(p, flags, tuple(z % p for z in pos))
                if not total:
                    return R(0)
                active = [i for i, ok in enumerate(flags) if ok]
                if active and active[-1]-active[0]+1 != len(active):
                    reentry = True
            viable_count += 1
            crosses += int(reentry)
            signed_count += int(total < 0)
            return total
        result = R(0)
        for new, out, incoming, dz, w in transitions(pairs[-1]):
            if len(pos) == N and pos[-1] + dz != 0:
                continue
            result += direct(pos + (pos[-1]+dz,), pairs + (new,), weight * w)
        return result

    physical = sum(direct((0,), (s,), R(2)/V**(2+N)) for s in ACTIVE)

    # Method II. Recursively carry pending primes and anchors. The used
    # set records every birth including those already terminated. No
    # direct line sum, active-run count or precomputed path weights appear.
    @lru_cache(None)
    def walk(j, z, pair, memory, used):
        hits = tuple((p, a) for p, a in memory if z % p == a)
        unused = tuple(p for p in PRIMES if p not in used)
        ans = R(0)
        for deleted in subsets(hits):
            left = tuple(item for item in memory if item not in deleted)
            coeff = ((-eta[j]/RHO)**len(deleted) *
                     (q[j]/RHO**2)**(len(hits) - len(deleted)))
            for born in subsets(unused):
                # Distinct births allow us to sum unordered batches: the
                # factorial measure cancels the ordering of the batch.
                ext = left + tuple((p, z % p) for p in born)
                seen = used.union(born)
                local = coeff
                for p in born:
                    local *= (-eta[j]*V/RHO) * nu[p]
                if j == N:
                    if not ext and z == 0:
                        ans += local
                    continue
                local *= RHO**sum(z % p == a for p, a in ext)
                for new, out, incoming, dz, w in transitions(pair):
                    z1 = z + dz
                    if j == N-1 and z1 != 0:
                        continue
                    hit = (incoming, z1 % incoming)
                    if incoming not in seen:
                        c = nu[incoming]
                        after = ext
                    elif hit in ext:
                        c = 1/V
                        after = tuple(item for item in ext if item != hit)
                    else:
                        continue
                    seen1 = seen.union((incoming,))
                    for store in (False, True):
                        held = after + (((out, z % out),) if store else ())
                        damping = RHO**sum(z1 % p == a for p, a in held)
                        ans += (local * w * c * damping *
                                walk(j+1, z1, new, tuple(sorted(held)), seen1))
        return ans

    state = sum(2*nu[a]*nu[b]*walk(0, 0, (a,b), (), frozenset((a,b)))
                for a,b in ACTIVE) * baseline
    assert physical == state
    assert physical != 0 and crosses > 0
    if N == 4:
        assert signed_count > 0
    print(f"s={shift:+d}, steps={N}, paths={path_count}, viable={viable_count}, "
          f"reentries={crosses}, negative={signed_count}, states={walk.cache_info().currsize}, "
          f"exact equality, value~{float(state):.10g}", flush=True)
    walk.cache_clear()
    line_average.cache_clear()
    return physical


if __name__ == "__main__":
    for steps in (2, 4):
        run(1, steps)
        minus = run(-2, steps)
        plus = run(2, steps)
        assert minus == plus
