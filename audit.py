"""Exact second proof of the 21-round classification, plus stress tests.
Uses no optimizer and no frontier data. Run with Python 3.10+ and assertions on.
"""
from fractions import Fraction as F
from itertools import combinations as choose, permutations
from collections import Counter
import csv

V=frozenset(range(1,7))
def sets(S,k):
    return [frozenset(g) for g in choose(sorted(S),k)]
pairs=sets(V,2)
triples=sets(V,3)
quads=sets(V,4)
allGroups=sum((sets(V,k) for k in range(4)),[])
def label(g):
    return ''.join(map(str,sorted(g))) or '-'
def permute(g,p):
    return frozenset(p[i-1] for i in g)
def violations(row,y=None):
    if y is None:y=[1]*6
    d,*v=row
    assert len(v)==15 and d>0
    failed=set()
    for g in allGroups:
        sums=[0]*6
        for e,x in zip(pairs,v):
            i,j=sorted(e)
            sums[i-1]+=x*(1+(j in g))
            sums[j-1]+=x*(1+(i in g))
        if any(abs(sums[i-1])>d*y[i-1]*(1+(i in g)) for i in V):
            failed.add(g)
    return failed

# Integer witnesses in lexicographic upper-triangle order, denominator first.
cases=[
 ([3,4,-1,-1,-1,-1,-1,-1,-1,-1,0,1,0,0,1,0], '1 2'),
 ([6,7,-3,-3,-2,0,-3,-3,0,-2,6,0,0,0,0,0], '34 345 346'),
 ([12,14,-6,-4,-3,-3,-6,-4,-4,-2,10,2,0,0,0,0], '345 346 356'),
 ([60,6,6,6,10,10,27,27,-30,-30,27,-30,-30,-30,-30,70], '15 16 23 24 34 234 256 356 456'),
 ([20,-3,16,-3,6,-15,-3,-15,-3,25,-3,6,-15,7,15,-15], '6 13 15 16 24 35 36 56 135')]
def nontrivial():
    for row,text in cases:
        assert F(max(map(abs,row[1:])),row[0])>=F(7,6)
        assert sorted(map(label,violations(row)))==sorted(text.split())
    # Every missing triple belongs to three four-sets.
    counts=Counter()
    def visit(i,M):
        counts[len(M)]+=1
        R=frozenset(p for p in pairs if sum(p<=t for t in M)>=2)
        if len(M)>=4+len(R):
            yield M,R
        for j in range(i,20):
            t=triples[j]
            if all(sum(u<=q for u in M)<2 for q in quads if t<=q):
                yield from visit(j+1,M|{t})
    survivors=list(visit(0,frozenset()))
    print('Admissible missing-triple families by size:',sorted(counts.items()))
    assert Counter((len(m),len(r)) for m,r in survivors)=={(4,0):30,(5,1):60,(6,2):90}
    assert all(len(m)==4+len(r) for m,r in survivors)
    # The following records specify one representative of each structural type.
    for i,pattern in enumerate(['124 135 236 456','156 234 256 356 456','134 156 234 256 356 456']):
        M=[frozenset(map(int,t)) for t in pattern.split()]
        orbit={frozenset(permute(g,p) for g in M) for p in permutations(V)}
        assert orbit=={m for m,r in survivors if len(r)==i}
    return survivors

def classify():
    out=[]
    for M,P in nontrivial():
        for j in sorted(V):
            S=P|(set(triples)-M)|set(sets(V-{j},1))
            assert len(S)==21
            if len(P)<2:
                # The last two witnesses cover these cases, independently of the branch search.
                lost=violations(cases[3 if P else 4][0])
                assert any(all(permute(g,p) not in S for g in lost) for p in permutations(V))
                continue
            A,B=sorted(P,key=lambda e:-sum(e<=t for t in M))
            C=V-A-B
            assert len(C)==2
            assert M=={A|{u} for u in V-A}|{B|{u} for u in C}
            # For each four-set use four triples, or a pair with two triples.
            for U in quads:
                if all(t in S for t in sets(U,3)):continue
                assert any(e<=U and all((U-{a}) in S for a in e) for e in P)
            assert any(j not in t and any(frozenset({j,u}) not in S for u in V-t-{j}) for t in M)
            out.append([label(A),label(B),label(C),j,'ABC'[next(i for i,e in enumerate([A,B,C]) if j in e)],'/'.join(map(label,sorted(S,key=lambda g:(len(g),label(g)))))])
    assert len(set(row[-1] for row in out))==540
    assert Counter(r[4] for r in out)=={'A':180,'B':180,'C':180}
    with open('optimal21.csv','w',encoding='utf8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['A','B','C','omitted_singleton','omitted_position','rounds'])
        writer.writerows(sorted(out))
    print('540 winning schedules, 180 in each of the three classes.')

def perturb():
    # Scaling the second row and column by y is affine in y, as are all bounds.
    # Endpoint validity therefore proves the full closed segment.
    tests=[
        ([7,8,-3,-3,-3,0,-3,-3,-3,0,3,3,0,3,0,0], F(49,48),{'345','2','26'}),
        ([10,11,-3,-3,-3,-3,-3,-3,-3,-3,2,2,2,2,2,2], F(80,77),{'2'})]
    for row,R,exceptions in tests:
        for y in (F(1),R**2):
            scaled=[row[0]]+[x*y if 2 in p else x for x,p in zip(row[1:],pairs)]
            failures=set(map(label,violations(scaled,[1,y,1,1,1,1])))
            assert failures<=exceptions
            assert F(scaled[1],scaled[0])==F(row[1],row[0])*y
        print('Endpoint inequalities verified through ratio',R)
    from check_table import sin_interval
    l,u=sin_interval(634)
    eps=F(1,1000)
    mu=F(11,10)*eps
    assert mu/(1-4*mu)<l<u<mu*F(101,100)
    assert mu*F(1001,1000)/(1-4*mu*F(1001,1000))<l
    print('Finite target checked for ratios up to 1.001 and from 1.01 onward.')

def geometric_audit():
    # Project actual vertices onto the base plane. Use squared cross products
    # to avoid square roots and do not call the inverse-Gram formula.
    from itertools import product
    def diff(a,b):
        return [v-w for v,w in zip(a,b)]
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    def cross(a,b):
        return [a[i-2]*b[i-1]-b[i-2]*a[i-1] for i in range(3)]
    def area_squared(a,b,c):
        n=cross(diff(b,a),diff(c,a))
        return F(dot(n,n),4)
    O=[0,0,0]
    A,B,C=[1,0,0],[0,1,0],[1,1,1]
    normal=cross(diff(B,A),diff(C,A))
    foot=[F(dot(A,normal)*x,dot(normal,normal)) for x in normal]
    assert foot==[F(1,3),F(1,3),F(-1,3)] and dot(A,C)!=0
    base=area_squared(A,B,C)
    for u,v in choose([A,B,C],2):
        assert base*area_squared(foot,u,v)==area_squared(O,u,v)**2
    checks=0
    for first in product(range(-4,6),repeat=4):
        L=first+(7-sum(first),)
        P=list(map(abs,L))
        assert (sum(P)-7<2*min(P))==(min(L)>0)
        checks+=1
    print('Exterior-foot example verified directly and',checks,'signed partitions tested.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    classify()
    perturb()
    geometric_audit()
