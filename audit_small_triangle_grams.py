"""Second verifier for the six algebraic Gram certificates. Python >=3.8 and SymPy.

It checks polarization in QQ[t]/p(t), then interval LDL pivots in place with
outward integer rounding. It uses neither the finite solver nor its checker.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
import json
import sys
from sympy import Poly, Rational, symbols
from audit_triangle_gram import wedge_or_matching, key_one, normal

t=symbols('t')
SCALE=2**420
ROOT=Path(__file__).resolve().parent


def minus(x,y): return x[0]-y[1],x[1]-y[0]


def times(x,y):
    prod=[a*b for a in x for b in y]
    return min(prod)//SCALE,-(-max(prod)//SCALE)


def scalar(c,x):
    y=(c*x[0],c*x[1]);return min(y),max(y)


def sum_intervals(xs):
    l=h=0
    for a,b in xs: l+=a;h+=b
    return l,h


def recip_pos(x):
    assert x[0]>0
    return SCALE**2//x[1],-(-SCALE**2//x[0])


def at_root(p,interval):
    # A real algebraic number is represented by a rational isolating interval.
    x=(int(interval[0]*SCALE//1),-int(-interval[1]*SCALE//1))
    out=(0,0)
    for c in p.all_coeffs():
        q=Fraction(int(c.p),int(c.q))*SCALE
        a,b=times(out,x)
        out=(a+q.numerator//q.denominator,b-(-q.numerator//q.denominator))
    return out


def prove_pd(A):
    smallest=None
    for k in range(len(A)):
        pivot=A[k][k]
        assert pivot[0]>0,(k,pivot)
        smallest=pivot[0] if smallest is None else min(smallest,pivot[0])
        inv=recip_pos(pivot)
        for i in range(k+1,len(A)):
            f=times(A[k][i],inv)
            for j in range(i,len(A)):
                A[i][j]=minus(A[i][j],times(f,A[k][j]))
    return Fraction(smallest,SCALE)


@lru_cache(None)
def flag(e,f): return e if e==f else wedge_or_matching(e,f)


def type_of(p,q):return min(key_one(p,q),key_one(q,p))


def check(n):
    cert=json.loads((ROOT/f'triple-small-{n}-certificate.json').read_bytes())
    assert cert['v']==n
    def polynomial(x):return Poly.from_list([Rational(a) for a in reversed(x)],t,domain='QQ')
    P=polynomial(cert['modulus']); one=polynomial(['1'])
    l,h=map(Rational,cert['root_interval'])
    assert l<h and P.count_roots(l,h)==1
    # Independent Sturm isolation, followed by rational bisection.
    ls=P.eval(l)>0
    assert (P.eval(h)>0)!=ls
    for _ in range(490):
        mid=(l+h)/2; value=P.eval(mid)
        if value==0: l=h=mid;break
        if (value>0)==ls: l=mid
        else: h=mid
    I=Fraction(int(l.p),int(l.q)),Fraction(int(h.p),int(h.q))
    def val(p):return at_root(p,I)
    a,b,s=[polynomial(cert[k]).rem(P) for k in ('alpha','beta','inverse_constant')]
    assert val(s)[0]>0
    factors=(b,a,one)
    weight_products={(i,j):(factors[i]*factors[j]).rem(P) for i in range(3) for j in range(3)}
    G={tuple(x['type']):polynomial(x['polynomial']).rem(P) for x in cert['gram']}
    G_enclosure={k:val(v) for k,v in G.items()}
    def incidence(e,f):return n-2 if e==f else len(set(e)&set(f))
    seen=set()
    # Average over the three pairings of four labelled slots. A distinct
    # pair can be oriented in two ways; a repeated pair in just one.
    for a1,b1,c1,d1 in combinations_with_replacement(combinations(range(min(8,n)),2),4):
        hist=Counter();left=0
        for e,f,g,h_ in [(a1,b1,c1,d1),(a1,c1,b1,d1),(a1,d1,b1,c1)]:
            left+=4*incidence(e,f)*incidence(g,h_)
            hist[type_of(flag(e,f),flag(g,h_))]+= (1+int(e==f))*(1+int(g==h_))
        m=len(set((*a1,*b1,*c1,*d1)))
        z=12*((n-2) if m==2 else int(m==3))
        eq=left,z,tuple(sorted(hist.items()))
        if eq not in seen:
            assert sum((k*G[label] for label,k in hist.items()),one*0)==left*one-z*s
            seen.add(eq)
    edges=list(combinations(range(n),2))
    flags={flag(e,f):(e,f) for e,f in combinations_with_replacement(edges,2)}
    assert len(flags)==len(edges)*(len(edges)+1)//2
    def exponent(p,A):
        e,f=flags[p]
        return tuple(sorted((len(set(e)&A),len(set(f)&A))))
    # The orbit of the witness lies in the algebraic kernel. Check each row
    # for its fixed representative by exact grouped multiplication in QQ[t]/p.
    A=frozenset(range(3))
    color=lambda p: normal(tuple(int(i in A) for i in p))
    for p in {color(p):p for p in flags}.values():
        hist=Counter((type_of(p,q),exponent(q,A)) for q in flags)
        zero=sum((num*G[label]*weight_products[index] for (label,index),num in hist.items()),one*0)
        assert zero.rem(P).is_zero
    moment=[3*b,2*a+b,one+2*a,3*one]
    freq=[comb(3,k)*comb(n-3,3-k) for k in range(4)]
    second=sum((cnt*f**2 for f,cnt in zip(moment,freq)),one*0).rem(P)
    fourth=sum((cnt*f**4 for f,cnt in zip(moment,freq)),one*0).rem(P)
    assert (second**2-s*fourth).rem(P).is_zero and val(fourth)[0]>0

    H=defaultdict(list)
    for p in flags: H[normal(tuple(min(4,i) for i in p))].append(p)
    classes=list(H.values()); D=len(classes)
    lifts=defaultdict(list)
    for A in combinations(range(n),3):lifts[tuple(i for i in A if i<4)].append(frozenset(A))
    interval_weights={idx:val(p) for idx,p in weight_products.items()}
    corrections=[]
    for q in lifts.values():
        col=[sum_intervals(scalar(cnt,interval_weights[x]) for x,cnt in Counter(exponent(p,q[0]) for p in group).items()) for group in classes]
        corrections.append((len(q),col))
    block=[[None]*D for _ in classes]
    for i,grp in enumerate(classes):
        for j in range(i,D):
            hist=Counter(type_of(grp[0],q) for q in classes[j])
            part=sum_intervals(scalar(num*len(grp),G_enclosure[label]) for label,num in hist.items())
            extra=[scalar(mult,times(vec[i],vec[j])) for mult,vec in corrections]
            block[i][j]=sum_intervals([part]+extra)
    minpivot=prove_pd(block)
    print(f'v={n}: {len(seen)} exact polarized identities, witness and kernel identities, {D} positive interval LDL pivots; minimum pivot > {int(minpivot*1000)/1000-0.001:.3f}',flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    for n in (map(int,sys.argv[1:]) if len(sys.argv)>1 else range(7,13)):check(n)
