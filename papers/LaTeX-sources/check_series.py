"""Compare the two generator counts in the proof by independent enumeration."""
from math import comb
from collections import defaultdict

def multiset(c,k):
    return int(k==0) if c==0 else comb(c+k-1,k)

def free_hodge(b,kmax):
    # use ordered bidegrees, with exactly the allowed number of generators
    by_bidegree = {(0,0):1}
    for a in range(kmax+1):
        for b1 in range(kmax-a+1):
            if not a+b1: continue
            c = (int(abs(a-b1)==2) if a!=b1 else b-int(a==1))
            if not c: continue
            by_bidegree_new = defaultdict(int)
            for (i,j),n in by_bidegree.items():
                for l in range(1+(kmax-i-j)//(a+b1)):
                    by_bidegree_new[i+l*a,j+l*b1]+=n*multiset(c,l)
            by_bidegree=by_bidegree_new
    return by_bidegree

def by_cycles(b,rmax):
    # partition a permutation by cycle lengths, then use symmetric multiplicities
    output={(0,0):1}
    for length in range(1,rmax+1):
        next_output=defaultdict(int)
        for (w,p),cnt in output.items():
            for n in range((rmax-w)//length+1):
                for i in range(n+1):
                    for j in range(n+1-i):
                        degree=2*length*n+2*(n-i-j)-2*i
                        next_output[w+length*n,p+degree]+=cnt*multiset(b,j)
        output=next_output
    return output

pairs=0
for b in (1,2,4,6,22,34):
    bound=12
    hh=by_cycles(b,bound)
    h=free_hodge(b,4*bound)
    for r in range(bound+1):
        for k in range(4*bound+1):
            relative=sum(h.get((p,k-p-2*j),0) for p in range(r+1) for j in range(r-p+1))
            inertia=sum(hh.get((r,k-2*j),0) for j in range(k//2+1))
            assert relative==inertia,(b,r,k,relative,inertia)
            pairs+=1
    assert sum(hh[2,i] for i in (0,2,4,6))==3+2*b+comb(b+2,2)
print(pairs,'Hilbert series coefficients agree.')
for n in range(2,61):
    m=2*n
    for j in range(n,m-1):
        s=j-n
        v=m-2-j
        def P(i,k):
            return sum(comb(m,k-2*a) for a in range(i+1) if 0<=k-2*a<=i-a)
        for k in range(2*j+1):
            assert P(j,k)==sum(comb(m,k-2*a) for a in range(s+1) if k>=2*a)+P(v,k-2*s-2)
print('Diagonal polynomial identity checked through dimension 120.')
