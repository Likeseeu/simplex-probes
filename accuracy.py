"""Exact checks for Section 10. Run with Python 3.10+ and assertions on."""
from fractions import Fraction as F
from itertools import combinations as choose
from collections import Counter
import csv
from math import comb

def all_groups(n,k):
    return [frozenset(g) for t in range(k+1) for g in choose(range(n),t)]

def cyclic(n,k):
    return {frozenset([i]+[(i+j)%n for j in g])
            for i in range(n) for g in choose(range(1,k+2),k-1)}

def witness(n,a,z,w):
    def entry(i,j):
        if i==j: return F(0)
        if max(i,j)<2: return a
        if min(i,j)<2: return z[max(i,j)-2]
        return w
    return [[entry(i,j) for j in range(n)] for i in range(n)]

def value(X,S,s,i):
    # Residual without any geometric simplification.
    return sum(x*(s if j in S else 1) for j,x in enumerate(X[i]))/(s if i in S else 1)

def check_general():
    num=rows=0
    for n in range(4,11):
        m=n-2
        for k in range(1,m+1):
            family=cyclic(n,k)
            assert len(family)<=n*comb(k+1,2)
            for pair in choose(range(n),2):
                U=[i for i in range(n) if i not in pair]
                count=Counter()
                for i in range(m):
                    group=frozenset((U+U)[i:i+k])
                    assert group in family
                    count.update(group)
                assert count==Counter({i:k for i in U})
            groups=all_groups(n,k)
            for s in (F(5,4),F(2),F(7,2)):
                if m+s*k<=2*(s+1): continue
                c=s-1
                a=(2*m+c*k)/(c*(m+s*k))
                b=(s+1)/(c*(m+s*k))
                X=witness(n,a,[-b]*m,2*b/(m-1))
                # Positive elimination weights give the matching dual bound.
                r=1+c*k/m
                assert (r+1)/(r*s-1)==a
                for S in groups:
                    for i in range(n):
                        v=value(X,S,s,i)
                        assert abs(v)<=1
                        assert (v==1)==(i<2 and S=={1-i})
                        assert (v==-1)==(i<2 and len(S)==k and S.isdisjoint([0,1]))
                        rows+=1
                num+=1
    print(num,'admissible (n,k,s) examples,',rows,'exact residual rows, cyclic weights checked.')

def finite():
    groups=all_groups(6,3)
    eps=F(1,1000)
    upper=F(11,10)*eps/(1-4*F(11,10)*eps)
    low=F(111,100)*eps
    xlo=F(634,10000)*F(314159,100000)/180
    xhi=F(634,10000)*F(314160,100000)/180
    assert upper<xlo-xlo**3/6<xhi<low
    # pi bounds verified independently using the Machin enclosure in check_table.
    from check_table import pi_low,pi_high
    assert F(314159,100000)<pi_low<pi_high<F(314160,100000)
    ntests=0
    for z,missing in [([-30]*4, [{0},{1}]), ([-33,-33,-33,-23],[{2,3,4}])]:
        X=witness(6,F(111,100),[F(v,100) for v in z],F(1,5))
        assert X[0][2:]==X[1][2:]
        assert all(eps*sum(map(abs,row))<1 for row in X)
        # Exact Schur complement for I-eps*X with a compound-symmetric outside block.
        r=eps*F(1,5)
        u=X[0][2:]
        delta=eps**2*(sum(v*v for v in u)+r*sum(u)**2/(1-3*r))/(1+r)
        assert 0<delta<1 and (low+delta)/(1-delta)>low
        for S in groups:
            worst=max(abs(value(X,S,F(2),i)) for i in range(6))
            assert (worst>1)==(S in missing)
            ntests+=1
    print(ntests,'six-edge witness rounds checked. Strict threshold certified at 0.0634 degrees.')
    schedule=[(j,) for j in range(5)]+list(choose(range(6),3))
    assert len(set(schedule))==25
    with open('schedule.csv','w',newline='',encoding='utf8') as f:
        out=csv.writer(f)
        out.writerow(['round']+['edge_'+str(i+1)+'_length_factor' for i in range(6)])
        for i,S in enumerate(schedule,1):
            out.writerow([i]+['0.5' if j in S else '1' for j in range(6)])

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    check_general()
    finite()
