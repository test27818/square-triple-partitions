"""Final arithmetic in the 120 proof. The exact value of X is never formed."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analytic'))
from mode_check import em,ep
def check():
    h=F('57.25')
    lo=em(h)
    hi=ep(h)+1
    assert 56<=h and hi<em(F('57.251'))
    t=F('120.4')
    assert ep(F('.4'))<F(3,2)
    assert t>=max(120,2*F('57.251'),F('57.251')+63)
    u0=3*10**16
    beta=F('.49')
    A=450
    sig=F('8e-20')
    assert F('.500001')/(beta*u0)<(1-F('1e-10'))*A*sig
    q=1/(A*beta)
    rho=2/beta
    U=rho*u0
    assert 1-10*q>F('.24')
    assert U*100<em(120*F('4.5'))
    eps=F('1e-23')
    assert ep(-200)+10*ep(-60)+F('1e-26')<eps
    cost=1000
    z0=F('.501')*q+2*eps
    B0=2*u0*(cost+111)/(3*lo)
    B1=rho*B0
    z1=q/(1-10*q)*(z0+B0)+2*eps
    r=F('1.02')*hi/(2*U)*z1
    mass=1-z1-(B1+z1)/F('.24')
    assert r<329 and mass>F('.99989')
    upper=9400*(cost+3*329)+1084000
    lower=F('.99')*lo/(2*U)
    assert upper==19761800<29512711<lower
    assert F(7,2)*(em(120)+6)<em(122)
    print('negative mean factor <',r.__ceil__())
    print('retained L1, lower in millionths',(10**6*mass).__floor__())
    print('incompatible bounds',upper,lower.__floor__())
if __name__=='__main__':check()

