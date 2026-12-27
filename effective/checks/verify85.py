"""Final arithmetic in the 100 proof. The exact value of X is never formed."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep
def check(A,u0,R,goal,bar):
    h=F('55.1')
    lo=em(h)
    hi=ep(h)+1
    assert 55<=h and hi<em(F('55.101'))
    t=F('100.4')
    assert ep(F('.4'))<F(3,2)
    assert F('1.02')/u0<F('1e-13')
    beta=F('.49')
    sig=F('1e-19')
    assert F('.500001')/(beta*u0)<(1-F('1e-10'))*A*sig
    q=1/(A*beta)
    rho=2/beta
    U=rho*u0
    assert 1-10*q>F('.24')
    assert U*100<em(100*F('4.5'))
    eps=F('1e-20')
    assert ep(-200)+10*ep(-50)+F('1e-26')<eps
    cost=1000
    z0=F('.501')*q+2*eps
    B0=2*u0*(cost+111)/(3*lo)
    B1=rho*B0
    z1=q/(1-10*q)*(z0+B0)+2*eps
    r=F('1.02')*hi/(2*U)*z1
    mass=1-z1-(B1+z1)/F('.24')
    assert r<R and mass>F('.99985')
    upper=9400*(cost+3*R)+1084000
    lower=F('.99')*lo/(2*U)
    assert upper==goal<bar<lower
    assert F(8,3)*(ep(100)+6)<em(F('100.981'))
    print('negative mean factor <',r.__ceil__())
    print('retained L1, lower in millionths',(10**6*mass).__floor__())
    print('incompatible bounds',upper,lower.__floor__())
if __name__=='__main__':
    check(1250,82*10**14,18,10991600,12577183)
    check(3000,341*10**13,8,10709600,30244252)

