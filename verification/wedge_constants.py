"""Check the decimal estimates in thin-wedge.tex with rational arithmetic."""
from fractions import Fraction as Q
from math import factorial

def q(x):
    return Q(str(x))

def exp_bound(x, n):
    return sum((-x)**j / factorial(j) for j in range(n+1))

def central(x, upper):
    x=q(x)
    n, A = (32,q(.7979)) if upper else (31,q(.79788))
    return A * sum((-1)**j*x**(2*j+1)/(2**j*factorial(j)*(2*j+1)) for j in range(n+1))

def phi(x, upper):
    x=q(x)
    n, A = (32,q(.7979)) if upper else (31,q(.79788))
    return A*exp_bound(x*x/2,n)/2

def check():
    assert q(.79788)**2*Q(355,113)<2<q(.7979)**2*Q(333,106)
    assert central(2.5,True)<q(.99)<central(2.58,False)
    assert central(2.71,True)<Q(149,150)<central(2.72,False)
    assert central(2.9,True)<Q(299,300)
    assert phi(2.67,False)>q(.01) and phi(2,True)<q(.055)
    assert phi(.5,False)-phi(1.5,True)>q(.2)
    assert q(2.7)**26>10**11
    assert q(.074)**2/2 < 1-Q(1)/q(1.004)
    assert q(.32)/q(.147)>q(2.17) and q(.147)**2>q(1.2)*q(.018)
    assert q(.41)+q(.75)*q(.147)+q(.0216)+q(.018)**2*(q(.41)+q(.75)*q(.147))<q(.55)
    assert q(.13)**2/(2*q(.018)**2)>26
    assert q(.13)-q(.047)>q(.13)*q(.018)/2
    assert q(.047)>q(2.58)*q(.018)
    assert q(2.58)+q(.06) - (q(2.58)+q(.06))*q(.018)**2/2-q(2.58)*q(.018)>q(2.58)
    assert q(.4)/(1+q(1.41)/q(2.5)**2)>q(.32)
    assert q(.69)/(1+q(2.1)/q(2.5)**2)>q(.32)
    assert 4*Q(1,10**11)<q(7.5)*Q(1,10**8)*q(.99)*q(.018)
    assert 4*q(1.004)*q(.055)/(q(.999)*5)<q(.05)
    print("All thin-wedge numerical bounds verified.")
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    check()
