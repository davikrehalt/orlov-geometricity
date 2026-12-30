"""Integral lattice and obstruction calculations of Section 2. Standard library only."""
from itertools import product
H=list(product(range(4),repeat=2))
zero=H[0]
G=list(product(H,range(2)))
z=(zero,1)
def add(x,y):return tuple((a+b)%4 for a,b in zip(x,y))
def neg(x):return tuple((-a)%4 for a in x)
def mul(g,h):return add(g[0],h[0]),g[1]^h[1]
def inv(g):return neg(g[0]),g[1]
axes=[(i,0) for i in range(1,4)]+[(0,i) for i in range(1,4)]
# The last two basis vectors are the mixed differences at (1,1) and (3,1).
basis=[[(1,x)] for x in axes]+[[(1,(i,1)),(-1,(i,0)),(-1,(0,1))] for i in (1,3)]
L=list(range(8))
def col(x):
    a,b=x
    u,v=[(1,0),(0,1),(-1,0),(0,-1)][a]
    r,s=(u-1)*((-1)**b-1),v*((-1)**b-1)
    assert (r+s)%4==(r-s)%4==0
    return tuple(int(a==i) for i in range(1,4))+tuple(int(b==i) for i in range(1,4))+((r-s)//4,(r+s)//4)
def lin(terms):
    return tuple(sum(a*col(x)[i] for a,x in terms) for i in L)
unit=[tuple(int(i==j) for i in L) for j in L]
assert [lin(t) for t in basis]==unit
def actcol(g,t):
    h,k=g
    return lin([(a*(-1)**k,add(x,h)) for a,x in t]+[(-a*(-1)**k,h) for a,x in t])
act={g:[actcol(g,t) for t in basis] for g in G}
def dot(v,w):return sum(a*b for a,b in zip(v,w))
def pull(g,w):return tuple(dot(x,w) for x in act[inv(g)])
for g,h in product(G,repeat=2):
    for j in L:
        assert pull(h,pull(g,unit[j]))==pull(mul(h,g),unit[j])
def f(x):return (x[0]//2)*(x[1]%2)
def coeff(x,y):return x[0]*y[1]+f(add(y,neg(x)))-f(neg(x))-f(y)
M=[[sum(a*b*coeff(x,y) for a,x in t for b,y in u)%4 for u in basis] for t in basis]
def form(x,y):return dot(x,[dot(row,y) for row in M])%4
for x,y in product(H,repeat=2):assert form(col(x),col(y))==coeff(x,y)%4
for i,j in product(L,repeat=2):
    assert (M[i][j]-M[j][i])%2==0
    for g in G:assert form(act[g][i],act[g][j])==M[i][j]
def Q(x):
    return sum(M[i][i]*a*(a-1)//2 + sum(M[i][j]*a*x[j] for j in range(i)) for i,a in enumerate(x))%2
def q(x):return (Q(x)+(form(x,x)-sum((M[i][i]%2)*x[i] for i in L))//2)%2
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def pi(x,y):return ((form(x,y)-form(y,x))//2)%2
for x,y in product(unit,repeat=2):
    assert (Q(plus(x,y))-Q(x)-Q(y))%2==form(x,y)%2
    assert (q(plus(x,y))-q(x)-q(y))%2==pi(x,y)
a,b=(1,0),(0,1)
def obstruction(u,v):
    return pi(col(u),lin([(1,add(u,v)),(-1,u)]))
assert obstruction(a,b)!=obstruction(b,a)
D={g:tuple((Q(x)-Q(y))%2 for x,y in zip(act[inv(g)],unit)) for g in G}
def kappa(g,h):
    u=[a+b-c for a,b,c in zip(D[g],pull(g,D[h]),D[mul(g,h)])]
    assert all(a%2==0 for a in u)
    return tuple(a//2%2 for a in u)
K={(g,h):kappa(g,h) for g,h in product(G,repeat=2)}
for g,h,j in product(G,repeat=3):
    u=plus(pull(g,K[h,j]),K[g,mul(h,j)])
    v=plus(K[mul(g,h),j],K[g,h])
    assert all((a-b)%2==0 for a,b in zip(u,v))
for h in H:
    g=h,0
    c=plus(K[g,z],K[z,g])
    assert tuple(a%2 for a in c)==tuple((q(x)-q(y))%2 for x,y in zip(act[inv(g)],unit))
for w in product(range(2),repeat=8):
    def ref(x):return (q(x)+dot(x,w))%2
    assert any(ref(act[h,0][i])!=ref(unit[i]) for h in (a,b) for i in L)
print("Order-four form, 1024 products, 32768 cocycle identities and 256 refinements verified.")
