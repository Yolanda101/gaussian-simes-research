"""Verify conditional coefficient enclosures in upper_end.cpp by rational arithmetic."""
from itertools import product
from fractions import Fraction as F

R=[(F(-1,100),F(1,100)),(F(7,9)-F(1,100),F(7,9)+F(1,100)),
   (F(4,9)-F(1,100),F(4,9)+F(1,100))]
rows=[(10,788,1000,426,463,405,480),(10,455,1000,763,793,404,480),
      (788,455,641,504,598,658,748)]
def abounds(row):
    lo,hi=row
    return (0 if lo<=0<=hi else min(abs(lo),abs(hi)),max(abs(lo),abs(hi)))
for (j,k,l), row in zip(((0,1,2),(0,2,1),(1,2,0)),rows):
    r,g,d=R[j],R[k],R[l]
    au,av=abounds(r)
    bu,bv=abounds(g)
    A,B,U,v,V,w,W=[F(t,1000) for t in row]
    assert av <= A and bv <= B and 1-au**2 <= U**2
    n=[z-x*y for z,x,y in product(d,r,g)]
    nu,nv=abounds((min(n),max(n)))
    assert v**2*(1-au**2) <= nu**2 and nv**2 <= V**2*(1-av**2)
    assert w**2 <= 1-bv**2-V**2 and 1-bu**2-v**2 <= W**2
assert F(8,100)*(1/F(999,1000)+1/F(615,1000)+1/F(89,100))/(F(314,100)*F(39,100)) < F(1,4)
print("Verified conditional scale bounds and overlap constant.")
