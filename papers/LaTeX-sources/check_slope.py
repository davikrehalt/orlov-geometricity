"""Finite arithmetic checks for (10.3), (10.4), and Lemma 10.3.
This tests examples in U + U + <-2q>. The proof is in the paper.
Run with Python 3, no additional packages.
"""
from fractions import Fraction as F
from math import gcd
from itertools import product

def bezout(a, b):
    """Return g,x,y with ax+by=g=gcd(a,b)."""
    a0,b0,a1,b1 = 1,0,0,1
    while b:
        c,a,b = a//b,b,a%b
        a0,b0,a1,b1 = a1,b1,a0-c*a1,b0-c*b1
    if a<0:
        return -a,-a0,-b0
    return a,a0,b0

def check(r, a, b, s, q, u, v, z):
    # d = (a,b,1), ell = (u,v,z+1/2) in the orthogonal complement.
    assert q == a*b-r*s > 0 and gcd(r,a,b,s)==1
    ell_z = F(2*z+1,2)
    dl = a*v + b*u - 2*q*ell_z
    ll = 2*u*v - 2*q*ell_z**2
    assert dl.denominator == 1
    g,x,y = bezout(a,b)
    gr,j,_ = bezout(g,r)
    assert dl % gr == 0
    # Choose t0 = (t1,t2,0) solving (d,t0) = -(d,ell) mod r.
    t1 = -y*j*int(dl/gr)
    t2 = -x*j*int(dl/gr)
    assert (a*t2 + b*t1 + dl) % r == 0
    for sign in [1,-1]:
        # Equation (10.3) after dualizing for the negative sign.
        x1 = F(a,r) - u
        x2 = F(b,r) - v
        x3 = F(1,r) - ell_z
        w_ell = (a-r*u)*v + (b-r*v)*u - 2*q*(1-r*ell_z)*ell_z
        eta = -w_ell/r - sign*F(q+2,2)
        assert (eta+dl/r).denominator == 1
        assert (eta-x1*t2-x2*t1).denominator == 1
        assert (x1-F(a,r)).denominator == (x2-F(b,r)).denominator == 1
        assert (x3-F(1,r)+F(1,2)).denominator == 1
        assert (ll+F(q,2)).denominator == 1

count = 0
exceptional = 0
for r, a, b, s in product([2,3,4,6,8,9,10,12,15,16,25,32,105],
                          range(7), range(-5,6), range(-3,4)):
    q = a*b-r*s
    if q<=0 or gcd(r,a,b,s)!=1:
        continue
    for u,v,z in [(0,0,0),(2,-3,1),(-2,5,-4)]:
        check(r,a,b,s,q,u,v,z)
    count += 1
    if gcd(a,b,r,2*q)>1:
        exceptional += 1
print("Checked", count, "primitive triples, including", exceptional,
      "with a common divisor of r, h and 2q. Both signs tested.")
