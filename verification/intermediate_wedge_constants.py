"""Elementary rational checks in intermediate-wedge-endpoints.tex."""
from fractions import Fraction as Q
from math import factorial


def mass(x, upper):
    n = 32 if upper else 31
    coefficient = Q(7979, 10000) if upper else Q(79788, 100000)
    return coefficient*sum((-1)**j*x**(2*j+1)/(2**j*factorial(j)*(2*j+1)) for j in range(n+1))


def check():
    pi_lo, pi_hi = Q(333,106), Q(355,113)
    assert Q(79788,100000)**2*pi_hi < 2 < Q(7979,10000)**2*pi_lo
    assert 2*pi_hi*Q(39,100)**2 < 1
    assert Q(16,65)*Q(39,100)*Q(4,11)**32 > Q(1,2**52)
    assert pi_lo/90 - (pi_hi/90)**3/6 > Q(348,10000)
    assert sum(Q(11,10)**j/factorial(j) for j in range(6)) > 3
    assert 32*Q(348,10000)>Q(11,10)
    assert Q(127,100)*Q(79788,100000)*(1-(Q(127,100)/128)**2/2)>1
    assert Q(127,100)/128 < Q(1,100)
    assert mass(Q(43,100),True)<Q(1,3)
    assert mass(Q(9,10),True)<Q(2,3)
    assert mass(Q(83,100),False)>Q(59,100)
    assert mass(Q(42,100),False)>Q(325,1000)
    assert pi_lo/180-(pi_hi/180)**3/6>Q(1,58)
    assert 16 < 3*Q(232,100)**2
    assert Q(1505,1000)-2*Q(127,100)**2*(58+Q(232,100))/(128*pi_lo)>1
    print("All intermediate-wedge endpoint constants verified.")


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    check()
