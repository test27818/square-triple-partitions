"""Exact one-variable checks for orthogonal160 and triangular_branch."""
from fractions import Fraction as Q
from verify_two_chances import log_bounds
from verify_two_sources import e_lower


def hi(x):
    return log_bounds(Q(x))[1]


def triangles():
    m=640000
    c=Q('.078')
    a=Q('.31')
    u=Q('.79')
    assert 4*c+Q(2,3)+Q('.020')<1 and 4*c>a
    assert 15*c>Q('1.021')+u/6
    assert hi(30)+15*hi(200000)<m*(u-Q('.375')-Q('.41'))
    assert 3*a>Q('.711')+u/6
    degrees=[]
    for h in range(3):
        bound=(Q('.711')-h*a)/c+u
        n=(bound.numerator-1)//bound.denominator
        assert n==9-4*h
        good=[2**h*(1+x)*(1+y) for x in range(n+1)
              for y in range(n+1) if x+2*y<=n]
        degrees.append(max(good))
    assert degrees==[18,16,8]
    print("branch caps",degrees)


def orthogonal():
    t=160
    m=4000*t
    assert hi(4096)<Q('.052')*t and hi(16384)<Q('.061')*t
    assert Q(3,4*158)<Q('.005')
    assert Q('20.06')/4095<Q('.005') and Q('4.01')/4095<Q('.001')
    assert hi(4)<Q('.01')*t
    assert 100*hi(4)<Q('.867')*t
    assert hi(10**12)<28
    assert log_bounds(Q(2))[0]-Q(10,m)>Q('.6931')
    assert e_lower(Q('.37'))*Q('.6931')>1
    assert hi(80)<m*Q('.00075')
    assert Q('.615')*m-100*hi(2)>Q('.601')*m
    assert Q('.159')*4000-81-(37+hi(34))/t>550
    assert Q('.99')-10*(Q('.1095')-Q('.185')/t)<0
    assert 4*18*544<(220-18)**2 and Q(220,8190)<Q('.027')
    assert 100000*(100*100+400*t)<4095*e_lower(Q('.19')*t,100)
    for t,w in [(160,'.2853'),(180,'.2892'),(200,'.2922')]:
        lower=Q('.32')-(hi(16384)/2+Q('.69'))/t
        assert lower>Q(w)
        print("t",t,"score offset >=",w)


if __name__=='__main__':
    triangles()
    orthogonal()
