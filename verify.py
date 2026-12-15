"""Standard-library-only verification. Run with Python 3.10+ and assertions on."""
import csv, json
from itertools import combinations, combinations_with_replacement, permutations
from fractions import Fraction as F
from math import degrees, asin
from pathlib import Path
from functools import lru_cache

profiles = ['111111','111112','222221','111122','111222']
E = list(combinations(range(6),2))
P = list(permutations(range(3)))
eps = F(1,1000)

@lru_cache(None)
def valid_designs():
    options = [x for k in range(4) for x in combinations(range(6),k)]
    good=[]
    total=0
    for groups in combinations_with_replacement(options,3):
        total += 1
        T = tuple(tuple(1+int(i in group) for group in groups) for i in range(6))
        if len(set(T))<6 or ((1,1,1) in T and (2,2,2) in T):
            continue
        good.append(T)
    assert total==13244 and len(good)==840
    return good

def key_of(T,d):
    return min('/'.join(sorted(d[i]+''.join(str(v[j]-1) for j in p)
                               for i,v in enumerate(T))) for p in P)

def label(T):
    return '/'.join(''.join(str(i+1) for i,v in enumerate(T) if v[j]==2)
                    for j in range(3))

def orbits(d):
    return {key_of(T,d):T for T in reversed(valid_designs())}

def matrix(T,d):
    t = [[int(a)*x for x in w] for a,w in zip(d,T)]
    return [[F(t[j][l],t[i][l]) if i==k else F(t[k][l],t[i][l]) if i==j else F(0)
            for k,j in E] for i in range(6) for l in range(3)]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b) if x and y)

def check_lp(M,proof):
    assert len(proof)==15
    values=[]
    for k,(x,z) in enumerate(proof):
        x,z=list(map(F,x)),list(map(F,z))
        assert len(x)==15 and len(z)==18
        assert all(abs(dot(row,x))<=1 for row in M)
        assert [dot(col,z) for col in zip(*M)]==[int(k==j) for j in range(15)]
        assert x[k]==sum(map(abs,z)) and x[k]>0
        values.append(x[k])
    return values

def inverse(B):
    n=len(B)
    A=[[F(i==j)-B[i][j] for j in range(n)]+[F(i==j) for j in range(n)] for i in range(n)]
    for j in range(n):
        pivot=A[j][j]
        assert pivot>0
        A[j]=[x/pivot for x in A[j]]
        for i in range(n):
            if i!=j:
                A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[j])]
    return [row[n:] for row in A]

def check_bounds(b):
    B=[[F(0)]*6 for _ in range(6)]
    for (i,j),v in zip(E,b): B[i][j]=B[j][i]=eps*v
    radius=max(map(sum,B))
    assert radius<1
    W=inverse(B)
    lo=max(2*(2*B[i][j]-W[i][j])/(W[i][i]+W[j][j]) for i,j in E)
    hi=max(W[i][j] for i,j in E)
    assert 0<lo<=hi<1
    return lo,hi,radius

def main():
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    cert=json.loads(Path('certificates.json').read_text())
    seen=set()
    with open('bounds.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['profile','groups','design_count','linear_constant','cos_lower','cos_upper',
                      'lower_deg_approx','upper_deg_approx','row_sum_bound','certified_winner'])
        for d in profiles:
            designs=orbits(d)
            counts={key:0 for key in designs}
            for T in valid_designs(): counts[key_of(T,d)]+=1
            results=[]
            for key,T in designs.items():
                seen.add(key)
                b=check_lp(matrix(T,d),cert[key])
                lo,hi,radius=check_bounds(b)
                results.append((hi,lo,max(b),label(T),counts[key],radius))
            results.sort()
            hi,lo,L,name,count,_=results[0]
            other=min(v[1] for v in results[1:])
            assert hi<other and hi<F(1,40)
            print(d,len(designs),name,count,L,'cosine',float(lo),float(hi),'competitor >=',float(other),
                  'degrees',*[round(degrees(asin(v)),7) for v in (lo,hi,other)])
            for j,(u,l,c,g,k,r) in enumerate(results):
                out.writerow([d,g,k,c,l,u,degrees(asin(l)),degrees(asin(u)),r,j==0])
    assert seen==set(cert)
    print(len(seen),'orbits and',15*len(seen),'primal/dual equalities verified over the rationals.')
if __name__=='__main__': main()
