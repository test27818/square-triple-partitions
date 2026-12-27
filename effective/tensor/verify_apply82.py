"""Rational constant checks for apply82.md, without recomputing the 82 certificate."""
from fractions import Fraction as F
from verify_line81 import upper, logbounds, exp_small, t


def lower(x):
    return logbounds(x)[0]


d = F(".0798")
e = F(".0802")
assert d > -lower(".924")
assert 3*d > -lower(".788")
assert 1-3*d/4+11*d*d/36 < F(".943")
assert 1-7*d/4+31*d*d/18 < F(".873")
assert 3*292*e < F(".71")*t
assert upper(2)+6*t*(upper(F(".71")/6)+1) < -6*t
assert exp_small(".08") < F("1.084")
assert upper(2*(6*t+3)*F("1.085"))<F(".085")*t
assert upper(1000*upper(6)) < F(".34")*t
assert 292*upper(F(".924")/F(".788")) < 47
assert 292*upper(F(".943")/F(".873")) < 47
assert t+292*lower(F(".788")) > 12*upper(10)
assert 292*lower(F(".924")) > -F(".24")*t
assert F(".575")*t-F("55.101") > upper(12)
assert F(".085")*t > upper(4)
assert upper(96)+47-F(".575")*t < 0
assert F(".854")**2 > F(".788")*F(".924")
assert F(".935")**2 > F(".873")
assert F(".863")**2 > F(".788")*F(".943")
assert F(".854")+e*(F(".935")+F(".863")) < 1
assert upper("4.2") < F(".015")*t
assert F(".32")-((upper(37/d)+F(".08"))/2+F(".50"))/t>F(".28404")
assert upper(F(385000**2)/(37*d))/2<F("12.32")
score=F("5.85")+F(".00364")*26-F(".02")-F(".14")-F("12.32")/t+F(".985")
assert score > F("6.646")
assert 292*upper(1+e) < 10*lower(10)
assert upper(2*210000*10**50) < 3*F("54.99")
cost=F("1.02")*F(".362")*210000*2*3*25*128*2*200*5*210**2
for exponent,budget in [("2.34",".02"),("2.36",".2")]:
    assert upper(cost/F(budget)) + F("55.101") + (F(exponent)-F("6.646")/2)*t < 0
print("Score lower",score)
print("292-band conditional substitution constants passed")

