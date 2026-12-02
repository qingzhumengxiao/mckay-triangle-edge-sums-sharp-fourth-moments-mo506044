"""Exact verifier for the sharp triangle constants on 7 through 12 vertices.

Standard Python 3, assertions enabled. The only inputs are the six JSON
certificates. All polynomial, interval, and matrix tests use exact arithmetic.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations as C,combinations_with_replacement as CR,permutations
from math import comb
from pathlib import Path
import json,sys

BASE=Path(__file__).resolve().parent
S=2**72

def evaluate(p,x):
    y=F(0)
    for a in reversed(p):y=y*x+a
    return y

def interval_value(p,l,r):
    a=b=F(0)
    for c in reversed(p):
        u=(a*l,a*r,b*l,b*r)
        a,b=min(u)+c,max(u)+c
    return a,b

def isolate(poly,lr):
    lo,hi=lr
    assert lo<hi and evaluate(poly,lo)*evaluate(poly,hi)<0
    dl,dh=interval_value([i*poly[i] for i in range(1,len(poly))],lo,hi)
    assert dl*dh>0
    leftneg=evaluate(poly,lo)<0
    for _ in range(220):
        mid=(lo+hi)/2
        val=evaluate(poly,mid)
        if not val:return mid,mid
        if (val<0)==leftneg:lo=mid
        else:hi=mid
    return lo,hi

def similar(p,q):
    # Encodings store center, two leaves; or endpoints of the two edges;
    # or the endpoints of an edge appearing twice.
    return tuple(p.index(x) if x in p else len(p) for x in q)

def permutations_of(n):
    return tuple(x for x in permutations(range(n)) if
        n==2 or (n==3 and x[0]==0) or
        (n==4 and {x[0],x[1]} in ({0,1},{2,3})))
AUTO={n:permutations_of(n) for n in (2,3,4)}
@lru_cache(maxsize=None)
def normal(a,b,m):
    return min((a,b,*(u.index(m[j]) if m[j]<a else a for j in v))
        for u in AUTO[a] for v in AUTO[b])

def key(p,q):
    return min(normal(len(p),len(q),similar(p,q)),normal(len(q),len(p),similar(q,p)))

@lru_cache(maxsize=None)
def flag(e,f):
    if e==f:return e
    both=set(e)&set(f)
    if both:return (next(iter(both)),*sorted(set(e)^set(f)))
    return tuple(x for edge in sorted((e,f)) for x in edge)

def items(p):
    if len(p)==2:return p,p
    if len(p)==3:return tuple(sorted((p[0],p[1]))),tuple(sorted((p[0],p[2])))
    return tuple(sorted((p[0],p[1]))),tuple(sorted((p[2],p[3])))

def hkey(p,colors):
    return (len(p),min(tuple(colors[p[i]] for i in u) for u in AUTO[len(p)]))

def check_sylvester(a):
    assert all(a[i][j]==a[j][i] for i in range(len(a)) for j in range(i))
    prev=1;minsign=[]
    for k,row in enumerate(a):
        p=row[k]
        assert p>0,(k,p)
        minsign.append(p.bit_length())
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                num=a[i][j]*p-a[i][k]*a[k][j]
                val,rem=divmod(num,prev)
                assert not rem
                a[i][j]=a[j][i]=val
        prev=p
    return minsign

class Ring:
    def __init__(self,mod):
        self.mod=mod
        assert mod[-1]==1
        self.d=len(mod)-1
        self.zero=(F(0),)*self.d
        self.one=self.poly((1,))
    def poly(self,p):
        p=list(p)
        while len(p)>self.d:
            c=p.pop()
            if c:
                off=len(p)-self.d
                for j in range(self.d):p[off+j]-=c*self.mod[j]
        return tuple(p+[F(0)]*(self.d-len(p)))
    def lin(self,terms):
        out=list(self.zero)
        for c,p in terms:
            if c:
                for i in range(self.d):out[i]+=c*p[i]
        return tuple(out)
    def mul(self,p,q):
        out=[F(0)]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            if x:
                for j,y in enumerate(q):out[i+j]+=x*y
        return self.poly(out)

def grid(poly,I):
    a,b=interval_value(poly,*I)
    return (a*S).__floor__(),(b*S).__ceil__()
def product(ij,kl):
    v=[x*y for x in ij for y in kl]
    return min(v)//S,-((-max(v))//S)
def combination(terms):
    lo=hi=0
    for n,(a,b) in terms:
        assert n>=0
        lo+=n*a;hi+=n*b
    return lo,hi

def verify(v):
    source=json.loads((BASE/f'triple-small-{v}-certificate.json').read_text(encoding='utf-8'))
    assert source['v']==v and 7<=v<=12
    mod=tuple(map(F,source['modulus']))
    R=Ring(mod); I=isolate(mod,tuple(map(F,source['root_interval'])))
    def poly(k):return R.poly(list(map(F,source[k])))
    a,b,s=map(poly,('alpha','beta','inverse_constant'))
    g=grid(s,I)
    assert g[0]>0
    sharp_rows=json.loads((BASE/'triangle-constant-polynomials.json').read_text(encoding='utf-8'))
    record=next(row for row in sharp_rows if row['v']==v)
    assert record['coefficient_order']=='ascending'
    coeff=tuple(map(int,record['sharp_constant_polynomial']))
    identity=R.zero
    for u in coeff:identity=R.lin([(1,R.mul(identity,s)),(u,R.one)])
    assert identity==R.zero
    # At the lower endpoint of an enclosure for 1/s the first derivative
    # and every higher derivative are positive. The polynomial is strictly
    # increasing from there to infinity, so 1/s is its largest real root.
    cl=F(S,g[1])
    for j in range(1,len(coeff)):
        assert sum(comb(i,j)*coeff[i]*cl**(i-j) for i in range(j,len(coeff)))>0
    factor=[R.one,a,b]
    wprod=[R.mul(x,y) for i,x in enumerate(factor) for y in factor[i:]]
    choices={z:i for i,z in enumerate(CR(range(3),2))}
    def weight_index(p,T):
        e,f=items(p)
        return choices[tuple(sorted((2-len(T.intersection(e)),2-len(T.intersection(f)))))]
    scores=[R.lin([(3,b)]),R.lin([(2,a),(1,b)]),R.lin([(1,R.one),(2,a)]),R.lin([(3,R.one)])]
    mult=[comb(3,j)*comb(v-3,3-j) for j in range(4)]
    sq=[R.mul(z,z) for z in scores]
    Y=R.lin(zip(mult,sq)); Z=R.lin(zip(mult,[R.mul(z,z) for z in sq]))
    assert R.mul(Y,Y)==R.mul(s,Z)
    assert grid(Z,I)[0]>0
    # Transform the triple weighting into the complementary (v-3)-set
    # weighting. Normalize its internal edge value to one.
    k=v-3
    degree=R.lin([(2,R.one),(k,a)])
    total=R.lin([(3,R.one),(3*k,a),(comb(k,2),b)])
    inside=R.lin([(1,R.one),(-F(2,k-1),degree),(F(1,comb(k,2)),total)])
    outside_degree=R.lin([(3,a),(k-1,b)])
    outside=R.lin([(1,b),(-F(2,k-1),outside_degree),(F(1,comb(k,2)),total)])
    assert any(x*y>0 for x,y in [grid(inside,I),grid(outside,I)])
    gram={tuple(row['type']):R.poly(list(map(F,row['polynomial']))) for row in source['gram']}
    assert len(gram)==(39 if v==7 else 40)
    # Every quartic monomial uses at most eight vertices. Memoize each
    # coefficient calculation after counting all of the Gram contributions.
    cached=set(); tested=0
    for ms in CR(C(range(min(v,8)),2),4):
        orders=set(permutations(ms)); pairs=set()
        gramcoef=0
        for e,f,h,k in orders:
            def overlap(e,f):return v-2 if e==f else int(bool(set(e)&set(f)))
            gramcoef+=overlap(e,f)*overlap(h,k)
            pairs.add((flag(e,f),flag(h,k)))
        targetZ=len(orders)*{2:v-2,3:1}.get(len(set(x for e in ms for x in e)),0)
        hist=tuple(sorted(Counter(key(p,q) for p,q in pairs).items()))
        coefficient=(gramcoef,targetZ,hist)
        if coefficient not in cached:
            assert R.lin((n,gram[k]) for k,n in hist)==R.lin([(gramcoef,R.one),(-targetZ,s)])
            cached.add(coefficient)
        tested+=1
    flags=[flag(e,f) for e,f in CR(C(range(v),2),2)]
    # Q kills the lift for one triple. Invariance gives the assertion for all
    # permutations of this triple; the test considers each row orbit.
    T=frozenset(range(3)); colored=tuple(int(i in T) for i in range(v))
    reps={hkey(p,colored):p for p in flags}
    wids=[weight_index(q,T) for q in flags]
    for p in reps.values():
        hist=Counter((key(p,q),i) for q,i in zip(flags,wids))
        assert R.lin((n,R.mul(gram[k],wprod[i])) for (k,i),n in hist.items())==R.zero
    # Add the sum of outer products of these known kernel vectors. An
    # invariant positive-definite completion witnesses PSD of Q itself.
    colors=tuple(min(i,4) for i in range(v))
    orbits=defaultdict(list)
    for p in flags:orbits[hkey(p,colors)].append(p)
    H=[orbits[k] for k in sorted(orbits)]
    J=defaultdict(list)
    for tr in C(range(v),3):
        J[tuple(i for i in tr if i<4)].append(frozenset(tr))
    gweights=[grid(x,I) for x in wprod]
    columns=[]
    for triples in J.values():
        col=[]
        for orb in H:
            hist=Counter(weight_index(p,triples[0]) for p in orb)
            col.append(combination((n,gweights[i]) for i,n in hist.items()))
        columns.append((len(triples),col))
    gvals={k:grid(p,I) for k,p in gram.items()}
    D=len(H); A=[[0]*D for _ in H]; errs=[0]*D
    for i,orb in enumerate(H):
        for j in range(i,D):
            hist=Counter(key(orb[0],q) for q in H[j])
            low,high=combination((n*len(orb),gvals[k]) for k,n in hist.items())
            u,t=combination((m,product(col[i],col[j])) for m,col in columns)
            low+=u;high+=t
            center=(low+high)//2
            A[i][j]=A[j][i]=center
            error=max(center-low,high-center)
            errs[i]+=error
            if i!=j:errs[j]+=error
    for i in range(D):A[i][i]-=errs[i]
    bits=check_sylvester(A)
    return (v,R.d,tested,len(cached),len(reps),len(H),bits[-1],g)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with Python assertions enabled')
    for v in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(7,13)):
        n,d,nt,nc,nk,dim,bits,(l,h)=verify(v)
        print(f'v={n} algebraic degree={d} quartic coefficients={nt} types={nc} kernel row types={nk} positive minors={dim} final determinant bits={bits} inverse constant within [{l}, {h}] / {S}',flush=True)

