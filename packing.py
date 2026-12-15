"""Exact finite checks of the packing construction and the endpoint witnesses.
No external packages. The proof for all dimensions is in Section 15.
"""
from fractions import Fraction as F
from itertools import combinations as choose
from collections import Counter
import csv

def family(n,blocks):
    V=frozenset(range(n))
    k=n-3
    assert blocks and all(len(b)==4 and b<=V for b in blocks)
    assert all(len(a&b)<=1 for a,b in choose(blocks,2))
    cores=[V-b for b in blocks]
    large={frozenset(s) for s in choose(V,k)}
    for core in cores:
        removed={core|{x} for x in V-core}
        assert len(removed)==4 and removed<=large
        large-=removed
    return large|set(cores)|{frozenset([j]) for j in V}

def design_test(n,blocks):
    V=frozenset(range(n))
    k=n-3
    S=family(n,blocks)
    N=n+n*(n-1)*(n-2)//6
    assert len(S)==N-3*len(blocks)
    for i,j in choose(V,2):
        U=V-{i,j}
        small=[g for g in S if len(g)==k-1 and g<=U]
        assert len(small)<=1
        if not small:
            choices=[U-{i} for i in U]
            expected=k
        else:
            c=small[0]
            choices=[c]+[U-{i} for i in c]
            expected=k-1
        assert set(choices)<=S
        hits=Counter(i for g in choices for i in g)
        assert all(hits[i]==expected for i in U)
        p=F(expected,len(choices))
        assert (2+p)/(1+2*p)<=F(3*k-1,3*k-2)
    return len(S)

def witness_test(n):
    k=n-3
    V=frozenset(range(n))
    a,b=F(3*k+2,3*k+1),F(3*k-1,3*k-2)
    c,e=F(3,3*k+1),F(3,3*k-2)
    ratio=b/a
    assert 2*a*(ratio**2-1)<c and 2*c*ratio**2<1 and 2*e<1
    count=0
    # A missing k-set, two missing singletons, and both endpoints of
    # the affine scaled witness for one missing singleton.
    for case in range(4):
        support=V-{0,1,2} if case==0 else V-{0,1}
        link=e if case==0 else c
        y=ratio**2 if case==3 else F(1)
        x=b if case in (0,1) else a
        X=[[F(0)]*n for _ in range(n)]
        X[0][1]=X[1][0]=x
        for u in support:
            for i in (0,1):X[i][u]=X[u][i]=-link
        for u,v in choose(support,2):X[u][v]=X[v][u]=2*link/(len(support)-1)
        for u in V-{1}:X[u][1]=X[1][u]=y*X[1][u]
        failures=set()
        # Clear denominators before testing all round rows.
        from math import lcm
        d=lcm(*(x.denominator for row in X for x in row),y.denominator)
        Q=[[int(d*x) for x in row] for row in X]
        budgets=[int(y*d) if i==1 else d for i in V]
        for size in range(k+1):
            for g in choose(V,size):
                t=[1+(i in g) for i in V]
                count+=n
                if any([abs(sum(v*w for v,w in zip(row,t)))>budgets[i]*t[i] for i,row in enumerate(Q)]):
                    failures.add(frozenset(g))
        expected=[{support},{frozenset([0]),frozenset([1])},set(),{frozenset([1])}]
        assert failures==expected[case], (n,case,failures)
    return count

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    rows=[];total=0
    for n in range(6,13):
        k=n-3
        blocks=[]
        for B in choose(range(n),4):
            B=frozenset(B)
            if all(len(B&A)<=1 for A in blocks):blocks.append(B)
        if n==10:
            edges=list(choose(range(5),2))
            blocks=[frozenset(i for i,e in enumerate(edges) if v in e) for v in range(5)]
        r=design_test(n,blocks)
        total+=witness_test(n)
        N=n+n*(n-1)*(n-2)//6
        a,b=F(3*k+2,3*k+1),F(3*k-1,3*k-2)
        rows.append([n,k,N,len(blocks),r,N-2,str(a),str(b),str(b/a),
                     ' / '.join(' '.join(str(i+1) for i in sorted(g)) for g in blocks)])
        print('n',n,'k',k,'blocks',len(blocks),'certified interval',r,N-2,'value',b)
    with open('packing.csv','w',encoding='utf8',newline='') as f:
        out=csv.writer(f)
        out.writerow(['dimension','edge_budget','N','blocks','first_budget_shown','last_budget','alpha','beta','switch','four_sets'])
        out.writerows(rows)
    print(total,'row constraints in four witness tests per dimension.')
if __name__=='__main__':main()
