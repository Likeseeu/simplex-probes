"""Exact lower and upper certificates for six edges. Python 3.10+, standard library."""
from itertools import combinations, permutations
from fractions import Fraction as F
import json, csv
from check_table import sin_interval
from pathlib import Path
from math import degrees, asin

V=range(6)
E=list(combinations(V,2))
G=[sum(1<<j for j in c) for k in range(4) for c in combinations(V,k)]
LABEL=[''.join(str(i+1) for i in V if g>>i&1) or '-' for g in G]
PERM=[[G.index(sum(1<<p[j] for j in V if g>>j&1)) for g in G] for p in permutations(V)]
def bits(x):
    while x:
        a=x&-x
        yield a.bit_length()-1
        x^=a
def t(g,i):return 1+((g>>i)&1)
def mask(row,a):
    d,*v=row
    assert len(v)==15 and d>0 and max(map(abs,v))>=a*d
    bad=[]
    for k,g in enumerate(G):
        totals=[0]*6
        for (i,j),x in zip(E,v):
            totals[i]+=x*t(g,j)
            totals[j]+=x*t(g,i)
        if any(abs(totals[i])>d*t(g,i) for i in V):bad.append(k)
    return {sum(1<<p[k] for k in bad) for p in PERM}

def exclude(rows,a,cap):
    clauses=sorted(set.union(*(mask(row,a) for row in rows)),key=lambda c:(c.bit_count(),c))
    kills=[0]*42
    for i,c in enumerate(clauses):
        for j in bits(c):kills[j]|=1<<i
    calls=0
    def search(active,allowed,left):
        # Each active clause lists the rounds that can still exclude its witness.
        # Branch on the first such round used, permanently omitting earlier choices.
        nonlocal calls
        calls+=1
        if not active:raise AssertionError('uncovered family')
        if not left:return
        options=clauses[(active&-active).bit_length()-1]&allowed
        for i in bits(options):
            allowed^=1<<i
            search(active&~kills[i],allowed,left-1)
    # A permutation takes the singleton rounds to an initial segment.
    # Enumerate pair graphs up to permutations preserving that segment.
    active0=(1<<len(clauses))-1
    triples=((1<<20)-1)<<22

    needtrips=0
    for j,c in enumerate(clauses):
        if not (c&triples):needtrips|=1<<j
    for n in range(min(6,cap)+1):
        single=(1<<(n+1))-2
        act=active0
        for j in bits(single):act &= ~kills[j]
        if any(not (clauses[j]&~126) for j in bits(act)):continue
        P=[p for p in PERM if all(p[i]<=n for i in range(1,n+1))]
        seen=set()
        for k in range(min(15,cap-n)+1):
            for pairs in combinations(range(7,22),k):
                q=sum(1<<i for i in pairs)
                if q in seen:continue
                seen.update(sum(1<<p[i] for i in pairs) for p in P)
                left=cap-n-k
                alive=act
                for j in pairs:alive &= ~kills[j]
                for base in range(min(left,1)+1):
                    pending=alive&~kills[0] if base else alive
                    if pending&needtrips:continue
                    search(pending,triples,left-base)
    return len(clauses),calls

def upper(block,a):
    S=[G[LABEL.index(g)] for g in block["rounds"]]
    assert len(set(S))==len(S)==block["start"]
    assert len(block["duals"])==15
    for e,proof in enumerate(block["duals"]):
        z={int(k):F(y) for k,y in proof.items()}
        assert all(0<=k<6*len(S) for k in z)
        assert sum(map(abs,z.values()))<=a
        for f,(i,j) in enumerate(E):
            val=sum(z.get(6*k+i,0)*F(t(g,j),t(g,i))+z.get(6*k+j,0)*F(t(g,i),t(g,j)) for k,g in enumerate(S))
            assert val==int(f==e)

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    blocks=json.loads(Path('frontier.json').read_text())
    out=[];prev=F(100)
    # Outward endpoints and an attainable target, in 0.0001 degrees.
    tab={4:(1432,1447,1450),5:(935,942,950),6:(859,865,870),
         9:(802,807,810),11:(716,720,720),14:(709,713,714),
         15:(692,696,700),19:(668,672,680),21:(654,658,660)}
    previous=F(148,10000) # weaker than the lower bound for three rounds in Section 9
    for b in blocks:
        a=F(b['value']);assert a<prev and b['start']==4+len(out) and b['stop']>=b['start']
        upper(b,a)
        n,c=exclude(b['witnesses'],a,b['stop'])
        print(b['start'],b['stop'],a,len(b['witnesses']),'seeds',n,'clauses',c,'nodes',flush=True)
        mu=a/1000
        assert mu*5<1
        lo=mu-12*mu**3/(1-9*mu**2)
        hi=mu/(1-4*mu)
        assert hi<prev/1000-12*(prev/1000)**3/(1-9*(prev/1000)**2)
        l,u,target=tab[b['start']]
        assert sin_interval(l)[1] < lo <= hi < sin_interval(u)[0]
        assert hi < sin_interval(target)[0] < sin_interval(target)[1] < previous
        previous=lo
        for k in range(b['start'],b['stop']+1):
            groups=b['rounds']+[g for g in LABEL if g not in b['rounds']][:k-b['start']]
            out.append([k,str(a),str(lo),str(hi),degrees(asin(lo)),degrees(asin(hi)),'/'.join(groups)])
        prev=a
    assert len(out)==21
    with open('frontier.csv','w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['rounds','exact_first_order','cos_lower','cos_upper','approx_lower_deg','approx_upper_deg','groups_dash_is_baseline'])
        w.writerows(out)
    print('All budgets 4 through 24 certified.')
if __name__=='__main__':main()
