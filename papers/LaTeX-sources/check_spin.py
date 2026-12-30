from fractions import Fraction as Q
from collections import defaultdict
def nonzero(d):
    return {x:y for x,y in d.items() if y}
def add(*ps):
    out=defaultdict(int)
    for p in ps:
        for i,x in p.items():out[i]+=x
    return nonzero(out)
def scale(p,n):
    return nonzero({i:x*n for i,x in p.items()})
def wedge(p,q):
    out=defaultdict(int)
    for a,x in p.items():
        for b,y in q.items():
            if a&b:continue
            s=sum((a>>(j+1)).bit_count() for j in range(b.bit_length()) if b>>j&1)
            out[a|b]+=(-1)**s*x*y
    return nonzero(out)
def mon(i):return {1<<i:1}
def deriv(p,i):
    return {k^(1<<i):x*(-1)**((k%2**i).bit_count()) for k,x in p.items() if k>>i&1}
def lin(p,i,j):return wedge(mon(i),deriv(p,j))
def sub(k,n):
    p={0:1}
    for i in range(4):
        if k>>i&1:
            p=wedge(p,add(mon(i),scale(mon(4+i),Q(n,2))))
    return p
exp={0:1}
for i in range(4):
    exp=wedge(exp,add({0:1},scale(wedge(mon(i),mon(8+i)),-1)))
def calc(i,j):
    product=scale(wedge(wedge(sub(i,1),sub(j,-1)),exp),(-1)**(i.bit_count()//2))
    return {k>>4:x for k,x in product.items() if k%16==15}
S=[m for m in range(16) if m.bit_count()%2==0]
W={(i,j):calc(i,j) for i in S for j in S}
def bil(p,q):return add(*(scale(W[i,j],s*t) for i,s in p.items() for j,t in q.items()))
def check(X,r):
    for i in S:
        for j in S:
            a={i:1};b={j:1}
            assert add(X(W[i,j]),bil(r(a),b),bil(a,r(b)))=={},(i,j,r(a),X(W[i,j]))
for p in range(4):
    for q in range(4):
        check(lambda t:add(lin(t,q,p),scale(lin(t,4+p,4+q),-1)),lambda t:add(scale(t,Q(int(p==q),2)),scale(lin(t,q,p),-1)))
        if p>=q:continue
        check(lambda t:add(lin(t,p,4+q),scale(lin(t,q,4+p),-1)),lambda t:wedge(wedge(mon(p),mon(q)),t))
        check(lambda t:add(lin(t,4+p,q),scale(lin(t,4+q,p),-1)),lambda t:scale(deriv(deriv(t,p),q),-1))
print("Verified 28 generators on 64 pairs of basis vectors over the rationals.")

