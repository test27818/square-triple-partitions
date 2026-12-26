"""核对 01 的幂次选择和 200..202 的有限障碍。只用标准库。"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

def parameters():
    a = F(3, 100)
    kappa = F(1, 10**6)
    gamma = F(1, 10000)
    assert 0 < a < F(1, 20) and kappa < a / 10000
    assert a < F(1, 2) - kappa and 0 < gamma < a/160
    assert a / 160 - a / 10000 > a / 170 > a / 300 > a / 10000
    assert (1 + a/40)*(2 + a) < 4
    assert 2*(1 + a/40)*(a/1000) < a/100
    assert 4*gamma - a < -a/300 and 4*gamma < F(1,2)
    assert F(19,100)/12 > F(1,101)
    assert F(86,100)**2 * F(8,10) > F(58,100)
    assert (F(87,100)*F(101,100))**2 * F(9,10) < F(70,100)
    print("parameter inequalities OK")

def obstruction():
    plus = {127,137,169,199}
    minus = {120,140,165,168}
    for x in range(200,204):
        def value(v):
            return int(v in plus) - int(v in minus)
        vertices = range(x//2+1, x+1)
        assert sum(map(value, vertices)) == 0
        assert sum(map(lambda v: abs(value(v)),vertices)) == 8
        positive = []
        total = 0
        for a,b,c in combinations(vertices, 3):
            t = a*b*c+1
            if isqrt(t)**2 == t:
                total += 1
                if value(a)+value(b)+value(c) > 0:
                    positive.append((a,b,c))
        if x <= 202:
            assert positive == []
        else:
            assert positive == [(127,160,203),(192,199,203)]
        print(f"X={x} edges={total} positive={positive}")

if __name__ == "__main__":
    parameters()
    obstruction()
