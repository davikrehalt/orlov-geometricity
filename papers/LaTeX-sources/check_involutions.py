"""Finite group calculations of Sections 2, 5, 6 and 9. Standard library only."""
from itertools import product
def act(i,x):
    a,b,u,v=x
    if i&1:a,b,u,v=a-u,-b,-u,v
    if i&2:a,b,u,v=-a+u+v,-b+u,u,v
    if i&4:a,b,u,v=-a,-b,-u,-v
    return a,b,u,v
def c(x,y):return (x[0]*y[2]+x[1]*y[3])%2
def m(i,x,y):return (c(act(i,x),act(i,y))-c(x,y))%2
def b(i,x):return ((act(i&3,x)[2]-x[2])//2)%2
def d(i,x):return m(i,x,x)
basis=[tuple(int(j==t) for j in range(4)) for t in range(4)]
def q(i,x):
    return sum(a*(a-1)//2*d(i,basis[j])+sum(a*x[t]*m(i,basis[j],basis[t]) for t in range(j)) for j,a in enumerate(x))%2
def change(i,j,x):return (q(i,x)+q(j,act(i,x))+q(i^j,x))%2
def dot(x,y):return sum(i*j for i,j in zip(x,y))%2
def affine(i,x):return (i>>2)*x[2]
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
vec=list(product(range(2),repeat=4))
for i,j,x in product(range(8),range(8),basis):
    assert act(i,act(j,x))==act(i^j,x)
    assert affine(i,x)+affine(j,act(i,x))-affine(i^j,x)==(-1)**(i>>2)*(j>>2)*(act(i&3,x)[2]-x[2])
for i,x,y in product(range(8),vec,vec):
    assert m(i,x,y)==m(i,y,x)
    assert (q(i,plus(x,y))-q(i,x)-q(i,y))%2==m(i,x,y)
    assert (d(i,x)-b(i,x))%2==(x[1]+act(i,x)[1])%2
for i,j,x in product(range(8),range(8),list(product(range(4),repeat=4))):
    assert (change(i,j,x)-change(i&3,j&3,x))%2==(i>>2)*d(j,act(i,x))
    assert change(i,j,x)==dot(x,[change(i,j,r) for r in basis])
for w in vec:
    assert any(dot(w,plus(act(i,x),x))!=d(i,x) for i,x in product(range(4),basis))
print("All 8 group elements, 64 products and 16 linear refinements checked.")
print("The defect formula agrees for each of 256 residue vectors mod 4 and every pair of group elements.")
