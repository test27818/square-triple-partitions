"""Small exact checks for transfer_marks.md."""
from fractions import Fraction as F
from math import factorial

def el(x,n=32):
    return sum(x**j/factorial(j) for j in range(n+1))

def eh(x):
    return el(x)+x**33/factorial(33)/(1-x/34)

def low(x):
    n=int(x//6)+1
    return el(x/n)**n

def up(x):
    n=int(x//6)+1
    return eh(x/n)**n

t=F(190)
h=F('63.001')
a=[F('.07135')+i*F('.69316')/t for i in range(80)]
w=[F('.2908')-z/2 for z in a]
assert eh(F(".69314"))<F("2.00001")<el(F(".69316"))
assert a[-1]<F('.36') and low(a[0]*t)>4000*t
assert low(2*((F('.32')-F('.2908'))*t-F('.69')))>16384
assert F('5.63')-F('.46')-28/t+F('.98')>F('6.002')
assert F('.694')**2*F('.603')*(1+F('.708'))**2<F('.922')**2
alpha,beta,theta=map(F,('.501','.922','3.5'))
def negexp(x): return F(10**10//el(x,14)+1,10**10)
assert sum(alpha+beta*negexp(theta*u)-1 for u in w)<0
assert up(theta*F('5.886'))+(alpha+beta)**33*beta/(1-alpha)<low(F('20.61'))
assert 2*8*10**4*25**2*2*200*5*1000**2*up(F('20.61')+h)<6*low(F('.641')*t)
assert 2*20**2*11*40*4*2+2*20**2*14*160*16<10**8
assert F('1.694')**80<low(F('.23')*t)
assert 3**80+F('2.694')**80<low(F('.48')*t)
assert 3*h<200
assert F('.501')**80*low(F('.30')*t)>1

base=1<<161
P=1
for u in w:
    P += (3*P) << (161*int(500*u))
pfail=F((P%(base**2815))%(base-1),4**80)+F(1,4**47)
assert (1+160/(4000*t))**80< F('1.018')
eps=pfail*F('1.018')
assert eps<F('1.17e-11')
cost=F('2.01')*F('1.6')*h*F('1.5')*eps*up(h)/(2*F('3.41e15'))
assert cost<1300
assert 620*3400<F('6.2e-8')*(2**33*4000)
assert 10**40*12*(1+h)*6*70*4*up(h) < low(t)
assert 10**5*up(F('1.50')*h)<low(F('.64')*t)
print('failure bound',float(eps))
print('cost*H',float(cost))
print('OK')
