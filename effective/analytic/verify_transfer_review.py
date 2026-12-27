"""transfer_marks 独立有限计算，所有判定使用有理数。"""
from fractions import Fraction as F
from mode_check import ep, em, up

t, h=190,F("63.001")
assert ep(F(".69314")) < F("2.00001") < em(F(".69316"))
assert em(F(".07135")*t) > 4000*t
assert F(".07135")+79*F(".69316")/t < F(".36")
assert F("1.694")**80<em(F(".23")*t)
assert 3**80 + F("2.694")**80 < em(F(".48")*t)
assert F(".501")**80 > ep(-F(".3")*t)
assert F(".4")**80 > ep(-t)
assert 10**8*t+20*ep(F(".55")*t) < F(2,30000)*em(t-h)
assert F(".34")*t > h
assert 4 < em(2*t-F("5.6")*h)
assert 620*3400 < F("6.2e-8")*2**33*4000
assert F(16384)<em(2*((F(".32")-F(".2908"))*t-F(".69")))
assert F("5.63")-F(".46")-F(28,t)+F(".98")>F("6.002")
assert 16<em(F(".02")*t)
assert F(".694")**2*F(".603")*(1+F(".708"))**2 < F(".922")**2
assert F(".708")**2 > F(".501")
ww=[F(".2908")-(F(".07135")+F(".69316")*i/t)/2 for i in range(80)]
assert sum(F(".501")+F(".922")*up(ep(-F("3.5")*w))-1 for w in ww)<0
assert ep(F("3.5")*(F("5.63")+F(".256")))+F("1.423")**33*F(".922")/F(".499") < em(F("20.61"))
assert 2*8*10**4*25**2*2*200*5*1000**2*ep(F("20.61")+h-F(".641")*t)<6
assert 2*20**2*11*40*2*4 + 2*20**2*14*160*16 < 10**8
low=[1]+[0]*2814
for w in ww:
    k=(500*w).__floor__()
    for j in range(len(low)-1,k-1,-1):
        low[j]+=3*low[j-k]
failure=F(sum(low),4**80)+F(1,4**47)
assert (1+F(160,4000*t))**80<F("1.018")
assert F("1.018")*failure<F("1.17e-11")
assert F("2.01")*F("1.6")*h*F("1.5")*F("1.17e-11")*ep(h)<1200*682*10**13
assert 7*10**5*t < em(F(".1")*t)
assert F(".64")*t-F("1.5")*h>12
assert 10**40*12*(1+h)*6*70 < em(t-h)
assert 10**40*26*(1+h)**2*(3**80+F("2.694")**80) < em(5*63)
assert 100*24*F("1.694")**80 < em(F("1.23")*63)
assert 21*h<7*t
assert 70+7*120-1400 == -490
print("joint hit failure times 10^15, rounded up", (failure*F("1.018")*10**15).__ceil__())
print("transfer_marks numerical checks OK")

