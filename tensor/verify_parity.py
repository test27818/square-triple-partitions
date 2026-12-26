"""Check the seven supported two-adic patterns by integer enumeration."""
from itertools import product
from collections import Counter
from fractions import Fraction as F

mass = ((12, 9, 3), (0, 1, 1), (0, 1, 5))
rho = (F(1, 2), F(1, 4), F(1, 4))
def kind(n):
    return 0 if n % 2 else 1 if n % 4 else 2

for d in (4, 8, 16, 32, 64, 128):
    out = Counter()
    for i, j in product(range(3), repeat=2):
        if not mass[i][j]:
            continue
        raw = Counter((t*t*h*v + 2*t) % d
                      for t in range(1,d,2)
                      for h in range(d) if kind(h) == i
                      for v in range(d) if kind(v) == j)
        expected = 0 if j == 0 else 2 if (i,j)==(0,1) else 1
        assert set(raw)=={x for x in range(d) if kind(x)==expected}
        assert len(set(raw.values()))==1
        out[expected] += mass[i][j]
    g = tuple(F(sum(row),32)/r for row,r in zip(mass,rho))
    f = tuple(F(sum(col),32)/r for col,r in zip(zip(*mass),rho))
    assert g == (F(3,2), F(1,4), F(3,4))
    assert f == (F(3,4), F(11,8), F(9,8))
    assert all(F(out[i],32)==f[i]*rho[i] and g[i]+2*f[i]==3 for i in range(3))
    assert sum(r*t*t for r,t in zip(rho,f)) == F(137,128)
    print("modulus",d,"all seven classes exact")
