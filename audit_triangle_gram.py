"""Independent integer checks of the v=13 Gram certificate and the v=12 witness.

Use polarization on four edge slots, and the characteristic polynomial of the
unweighted orbit quotient. Neither test imports the optimizer or its verifier.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from sympy import Matrix


def wedge_or_matching(e,f):
    common=set(e).intersection(f)
    if common:
        center,=common
        return (center,*sorted(set(e).union(f)-common))
    return tuple(v for edge in sorted([e,f]) for v in edge)


def normal(t):
    if len(t)==2: return tuple(sorted(t))
    if len(t)==3:
        return (t[0],*sorted(t[1:]))
    a,b=sorted((tuple(sorted(t[:2])),tuple(sorted(t[2:]))))
    return (*a,*b)


def orderings(t):
    if len(t)==2: return [t,t[::-1]]
    if len(t)==3:
        return [t,(t[0],t[2],t[1])]
    return [(*x,*y) for a,b in ((t[:2],t[2:]),(t[2:],t[:2]))
            for x in (a,a[::-1]) for y in (b,b[::-1])]


@lru_cache(None)
def anchored(n,indices):
    # indices names target vertices in an arbitrary initial ordering of the anchor.
    return min((n,len(indices),*normal(tuple(pi.index(i) if i<n else n for i in indices)))
               for pi in orderings(tuple(range(n))))


def key_one(t,s):
    n=len(t)
    return anchored(n,tuple(t.index(v) if v in t else n for v in s))


def audit():
    cert=json.loads(Path(__file__).with_name('triple-13-certificate.json').read_bytes())
    assert cert['denominator']==1
    coeff={tuple(row['type']):row['numerator'] for row in cert['gram']}
    assert len(coeff)==len(cert['gram'])==28
    def Q(t,s): return coeff[min(key_one(t,s),key_one(s,t))]
    def G(e,f): return 11 if e==f else len(set(e)&set(f))
    def contribution(a,b,c,d):
        gram=0 if a==b or c==d else Q(wedge_or_matching(a,b),wedge_or_matching(c,d))
        return 4*G(a,b)*G(c,d)-gram
    tested=0
    for a,b,c,d in combinations_with_replacement(combinations(range(8),2),4):
        order=len(set((*a,*b,*c,*d)))
        common_triangles=11 if order==2 else int(order==3)
        polarized=contribution(a,b,c,d)+contribution(a,c,b,d)+contribution(a,d,b,c)
        assert polarized==132*common_triangles
        tested+=1

    orbits=defaultdict(list)
    for e,f in combinations(combinations(range(13),2),2):
        t=wedge_or_matching(e,f)
        orbits[normal(tuple(min(4,j) for j in t))].append(t)
    classes=list(orbits.values())
    assert sum(map(len,classes))==3003 and len(classes)==71
    # R is the operator on the stabilizer-fixed space in orbit-indicator basis.
    # It is self-adjoint for the positive diagonal inner product of orbit sizes.
    # det(xI+R)>0 on x>=0 excludes every nonpositive real eigenvalue.
    quotient=Matrix([[sum(Q(row[0],q) for q in col) for col in classes] for row in classes])
    plus=(-quotient).charpoly().all_coeffs()
    assert len(plus)==72 and all(a>0 for a in plus)

    def weight(e):
        count=sum(j<3 for j in e)
        return (1,-3,26)[count]
    values=[sum(map(weight,combinations(s,2))) for s in combinations(range(12),3)]
    second=sum(y*y for y in values); fourth=sum(y**4 for y in values)
    assert 10*fourth>second**2
    print('Polarization checks:',tested)
    print('All 72 coefficients of det(xI+R) strictly positive. Constant coefficient:',plus[-1])
    print('12-vertex test second and fourth moments:',second,fourth)


if __name__=='__main__':
    audit()
